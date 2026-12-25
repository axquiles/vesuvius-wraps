"""Wrap numbers in the formats of the spiral fit and of VC3D.

* ``crossings``: a ``winding_inference_crossings`` store, what ``spiral-fitting`` reads with ``--winding-inference`` /
  ``dense_spacing_mode: winding_model``. Straight rays through the papyrus with, for each sheet they cross, where and how many wraps
  further out. The original exporter gets it from a neural winding model on top of an earlier fit; here it comes from the numbers.
* ``point_collections``: the same rays as relative-winding point collections (``relative_windings.json``), to look at in VC3D."""
from __future__ import annotations

import hashlib
import json
import shutil
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit

from . import region
from .patches import BLOCK, CELL, key

_worker: dict = {}


@njit(cache=True)
def _march(label, start, step, half):
    """Line voxels met by straight rays inside one block: ray, t, cell of the block (packed), label."""
    n = label.shape[0]
    out = np.zeros((len(start) * (2 * half + 1), 4), np.int32)
    m = 0
    for i in range(len(start)):
        for t in range(-half, half + 1):
            z, y, x = int(np.floor(start[i, 0] + t * step[i, 0] + 0.5)), int(np.floor(start[i, 1] + t * step[i, 1] + 0.5)), int(np.floor(start[i, 2] + t * step[i, 2] + 0.5))
            if 0 <= z < n and 0 <= y < n and 0 <= x < n and label[z, y, x]:
                out[m, 0], out[m, 1], out[m, 2], out[m, 3] = i, t, ((z // CELL) * 8 + y // CELL) * 8 + x // CELL, label[z, y, x]
                m += 1
    return out[:m]


def _start(path, threshold):
    _worker.update(volume=region.open_volume(path), threshold=threshold)


def _one_block(job):
    origin, ids, c, d, half = job
    o = np.array(origin) // CELL
    q = _march(region.labels(_worker["volume"], origin, _worker["threshold"]), c - np.array(origin, float), d, half)
    k = q[:, 2]
    return ids[q[:, 0]], q[:, 1], key(o[0] + (k >> 6), o[1] + (k >> 3 & 7), o[2] + (k & 7), q[:, 3])


@njit(cache=True)
def _increasing(ray, t, level):
    """Going away from the seed (t = 0) on both sides, keep the crossings that are further out (in) than the last one kept, by at most
    4 wraps; the crossing at the seed itself has level 0."""
    keep = np.zeros(len(ray), np.bool_)
    a = 0
    while a < len(ray):
        b = a
        while b < len(ray) and ray[b] == ray[a]:
            b += 1
        seed, best = -1, 2.5
        for k in range(a, b):
            if level[k] == 0 and abs(t[k]) < best:
                seed, best = k, abs(t[k])
        if seed >= 0:
            keep[seed] = True
            last = 0
            for k in range(seed + 1, b):
                if 1 <= level[k] - last <= 4:
                    keep[k], last = True, level[k]
            last = 0
            for k in range(seed - 1, a - 1, -1):
                if 1 <= last - level[k] <= 4:
                    keep[k], last = True, level[k]
        a = b
    return keep


def rays(wraps, per_block=60, half=128, least_confidence=0.8, seed=0, processes=6, log=print):
    """Straight rays along the sheet normals, ``half`` voxels to each side of random points of the papyrus, and the sheets they cross:
    list of (origin, step, t, level, number at the seed); ``level`` counts wraps away from the axis."""
    w, rng, t0 = wraps, np.random.default_rng(seed), time.time()
    good = np.flatnonzero(w.main & (w.confidence >= least_confidence) & (w.size >= 100))
    b = (w.centre[good] // BLOCK).astype(np.int64)
    k = (b[:, 0] * 4096 + b[:, 1]) * 4096 + b[:, 2]
    r = rng.permutation(len(good))
    r = r[np.argsort(k[r], kind="stable")]  # random order inside every block; its first per_block patches are the seeds
    first = np.r_[0, np.flatnonzero(np.diff(k[r])) + 1]
    place = np.arange(len(r)) - np.repeat(first, np.diff(np.r_[first, len(r)]))
    s = good[r[place < per_block]]
    c, d = w.centre[s].astype(np.float64), w.normal[s].astype(np.float64)  # the normals point outwards
    # which blocks does every ray visit
    t = np.arange(-half, half + 1, 4)
    q = np.floor((c[:, None] + t[None, :, None] * d[:, None]) / BLOCK).astype(np.int64)
    k = ((q[..., 0] + 1) * 4096 + q[..., 1] + 1) * 4096 + q[..., 2] + 1
    pairs = np.unique(np.stack([k.ravel(), np.repeat(np.arange(len(s)), len(t))], 1), axis=0)
    have = np.unique((w.centre // BLOCK).astype(np.int64) + 1, axis=0)
    pairs = pairs[np.isin(pairs[:, 0], (have[:, 0] * 4096 + have[:, 1]) * 4096 + have[:, 2])]
    jobs = []
    for g in np.split(pairs, np.flatnonzero(np.diff(pairs[:, 0])) + 1):
        v, i = int(g[0, 0]), g[:, 1]
        jobs.append((tuple(int(n - 1) * BLOCK for n in (v >> 24, v >> 12 & 4095, v & 4095)), i, c[i], d[i], half))
    if processes <= 1 or not w.path:
        _worker.update(volume=w.volume, threshold=w.threshold)
        res = [_one_block(j) for j in jobs]
    else:
        with ProcessPoolExecutor(processes, initializer=_start, initargs=(w.path, w.threshold)) as ex:
            res = list(ex.map(_one_block, jobs, chunksize=4))
    ray, t, keys = (np.concatenate([x[k] for x in res]) for k in range(3))
    o = np.lexsort((t, ray))
    ray, t, keys = ray[o], t[o], keys[o]
    # consecutive voxels = one crossing; longer than 14 voxels: the ray runs along the sheet, or several sheets are glued together
    new = np.r_[True, (np.diff(ray) != 0) | (np.diff(t) > 1)]
    a = np.flatnonzero(new)
    n = np.diff(np.r_[a, len(ray)])
    j = w.lookup(keys[a + n // 2], least_confidence)
    f = (n <= 14) & (j >= 0)
    ray, t, j = ray[a][f], (t[a] + (n - 1) / 2)[f], j[f]
    # wraps between the seed and the crossing; the numbers jump by ``sense`` at the +-180 degree line
    an = region.angle_of(w.centre.astype(np.float64)[np.concatenate([j, s])], w.axis)
    da = an[:len(j)] - an[len(j):][ray]
    jump = np.where(da < -np.pi, 1, np.where(da > np.pi, -1, 0))
    level = w.wrap[j].astype(np.int64) - w.wrap[s][ray].astype(np.int64) - jump * w.sense
    f = _increasing(ray, t, level)
    ray, t, level = ray[f], t[f], level[f]
    out = []
    for g in np.split(np.arange(len(ray)), np.flatnonzero(np.diff(ray)) + 1):
        if len(g) >= 2:
            i = ray[g[0]]
            out.append((c[i], d[i], t[g], level[g], int(w.wrap[s[i]])))
    if not out:
        raise SystemExit("no ray crosses two numbered sheets here")
    log(f"  {len(out)} rays, {sum(len(r[2]) for r in out)} crossings, {np.mean([r[3][-1] - r[3][0] for r in out]):.1f} wraps per ray, {time.time() - t0:.0f} s")
    return out


def crossings(rays, out, source="vesuvius-wraps"):
    """Write the rays as a ``winding_inference_crossings`` store, version 1."""
    out = Path(out)
    tmp = out.with_name(out.name + ".partial")
    shutil.rmtree(tmp, ignore_errors=True)
    (tmp / "part_0000").mkdir(parents=True)
    n = [len(r[2]) for r in rays]
    arrays = dict(ray_origin_zyx=np.array([r[0] for r in rays], "<f4").reshape(-1, 3), ray_step_zyx=np.array([r[1] for r in rays], "<f4").reshape(-1, 3),
                  crossing_t=np.concatenate([r[2] for r in rays]).astype("<f4"), crossing_level=np.concatenate([r[3] for r in rays]).astype("<i2"),
                  seed_winding=np.array([r[4] for r in rays], "<i2"), crossing_offsets=np.concatenate([[0], np.cumsum(n)]).astype("<i8"))
    d = {}
    for name, a in arrays.items():
        f = tmp / "part_0000" / f"{name}.npy"
        np.save(f, a)
        d[name] = dict(file=f.name, sha256=hashlib.sha256(f.read_bytes()).hexdigest(), shape=list(a.shape), dtype=a.dtype.str)
    part = dict(name="part_0000", num_source_rays=len(rays), num_available_rays=len(rays), num_retained_rays=len(rays), num_crossings=int(sum(n)),
                crossings_per_ray=dict(min=int(min(n)), median=float(np.median(n)), max=int(max(n))), arrays=d)
    m = dict(artifact_type="winding_inference_crossings", format_version=1, coordinate_order="zyx", coordinate_space="reference zarr scale-0 voxels",
             num_rays=len(rays), num_crossings=int(sum(n)), source=source, shards=[part])
    m["fingerprint"] = hashlib.sha256(json.dumps(m, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    (tmp / "manifest.json").write_text(json.dumps(m, indent=2, sort_keys=True) + "\n")
    if out.exists():
        shutil.rmtree(out)
    tmp.rename(out)
    return m


def point_collections(rays, file, most=2000, seed=0):
    """Some of the rays as VC3D point collections with relative winding annotations."""
    r = [rays[i] for i in np.sort(np.random.default_rng(seed).permutation(len(rays))[:most])]
    c, p = {}, 0
    for k, (o, d, t, level, _) in enumerate(r, 1):
        q = {}
        for a, l in zip(t, level):
            z, y, x = o + a * d
            p += 1
            q[str(p)] = dict(p=[round(float(x), 2), round(float(y), 2), round(float(z), 2)], wind_a=int(l - level[0]) + 1, creation_time=0)
        c[str(k)] = dict(name=f"ray{k:05d}", points=q, metadata=dict(winding_is_absolute=False), color=[0.16, 0.47, 0.84])
    Path(file).write_text(json.dumps({"vc_pointcollections_json_version": "1", "collections": c}))
