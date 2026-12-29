"""Number a whole region of a scroll and keep the result in one self-contained file."""
from __future__ import annotations

import hashlib
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit

from . import patches, solve
from .axis import Axis, Depth, bends, beside, depth_map, locate, slice_of
from .volume import CACHE, ArrayVolume, open_volume

BLOCK, CELL = patches.BLOCK, patches.CELL
FIELDS = ("K", "centre", "size", "normal", "ca", "cb", "cn", "na", "nb", "side", "rays", "dist")
_worker: dict = {}


def _start(path, threshold, folder):
    _worker.update(volume=open_volume(path), threshold=threshold, folder=folder)


def _block(origin):
    """One block, from the cache when it was done before."""
    f = None if _worker["folder"] is None else Path(_worker["folder"]) / "{}_{}_{}.npz".format(*origin)
    if f is not None and f.exists():
        with np.load(f) as z:
            return {k: z[k] for k in FIELDS} if "K" in z.files else None
    r = patches.block(_worker["volume"], origin, _worker["threshold"])
    if f is not None:
        f.parent.mkdir(parents=True, exist_ok=True)
        t = f.with_name(f"{f.stem}.{os.getpid()}.npz")
        np.savez(t, **(r if r is not None else {"empty": 0}))
        t.replace(f)
    return r


def _depth(z):
    return depth_map(slice_of(_worker["volume"], z, _worker["threshold"]))


def angle_of(p, axis):
    """Angle of points (z, y, x) around the axis: 0 = up (towards smaller y) in an xy slice, +-180 degrees = straight down."""
    x, y = axis(p[:, 0])
    return np.arctan2(p[:, 2] - x, -(p[:, 1] - y))


def relations(volume, z, y, x, processes=6, threshold=0, cache=CACHE, slices=True, log=print) -> tuple[dict, Depth | None]:
    """Patches and relations of every block between the given (z0, z1), (y0, y1), (x0, x1), and the depth maps of the region."""
    t0 = time.time()
    B = BLOCK
    blocks = [(a, b, c) for a in range(z[0] // B * B, z[1], B) for b in range(y[0] // B * B, y[1], B) for c in range(x[0] // B * B, x[1], B)]
    source = volume if isinstance(volume, (str, os.PathLike)) else getattr(volume, "path", volume)
    folder = None
    if cache is not None and isinstance(source, (str, os.PathLike)):
        folder = str(Path(cache) / "blocks" / hashlib.sha256(repr((str(source), threshold, 2)).encode()).hexdigest()[:16])
    heights = Depth.heights(blocks[0][0], blocks[-1][0] + B) if slices else []
    res = []

    def collect(it):
        for k, q in enumerate(it):
            if q is not None:
                res.append(q)
            if k % 100 == 99:
                log(f"  {k + 1}/{len(blocks)} blocks, {sum(len(q['K']) for q in res)} patches, {time.time() - t0:.0f} s")
    log(f"{len(blocks)} blocks of {B} voxels")
    if isinstance(source, (np.ndarray, ArrayVolume)) or processes <= 1:
        _start(source, threshold, folder)
        collect(map(_block, blocks))
        maps = list(map(_depth, heights))
    else:
        with ProcessPoolExecutor(processes, initializer=_start, initargs=(source, threshold, folder)) as ex:
            collect(ex.map(_block, blocks, chunksize=2))
            maps = list(ex.map(_depth, heights))
    if not res:
        raise SystemExit("the region is empty: check the box and the threshold")
    d = {k: np.concatenate([q[k] for q in res]) for k in FIELDS}
    o = np.argsort(d["K"])
    o = o[~patches.in_solid(patches.cell_of(d["K"][o]), d["size"][o])]
    for k in ("K", "centre", "size", "normal"):
        d[k] = d[k][o]
    K = d["K"]

    def index(k):
        i = np.minimum(np.searchsorted(K, k), len(K) - 1)
        return np.where(K[i] == k, i, -1)
    ca, cb = index(d["ca"]), index(d["cb"])
    s = (ca >= 0) & (cb >= 0)
    d.update(ca=ca[s], cb=cb[s], cn=d["cn"][s])
    na, nb = index(d["na"]), index(d["nb"])
    s = (na >= 0) & (nb >= 0) & (na != nb) & (d["rays"] >= 2)
    s[s] = np.abs((d["normal"][na[s]] * d["normal"][nb[s]]).sum(1)) > 0.6
    d.update(na=na[s], nb=nb[s], side=d["side"][s], rays=d["rays"][s], dist=d["dist"][s])
    log(f"  {len(K)} patches, {len(d['ca'])} contacts, {len(d['na'])} next-line relations, {time.time() - t0:.0f} s")
    return d, Depth(heights, maps) if slices else None


def orient(d: dict, axis: Axis, depth: Depth | None = None, log=print) -> dict:
    """Turn every normal outwards, and with it the next-line relations (``side`` becomes +1 = the other line is further out). Relations
    between sheets that face each other (across the core, or in a closed fold) say nothing about who is outside and are dropped."""
    N, c = d["normal"], d["centre"]
    x, y = axis(c[:, 0])
    away = np.stack([c[:, 1] - y, c[:, 2] - x], 1)
    away = (N[:, 1:] * away).sum(1) / (np.linalg.norm(away, axis=1) + 1e-6)
    vote = away
    if depth is not None:
        # outwards is where it gets less deep, except in what looks deeper than the axis itself: there the bends of the sheets decide
        core = depth.at(c) > depth.at(np.stack([c[:, 0], y, x], 1)) - 2
        vote = np.where(core, d["bend"] + 0.3 * away, (N[:, 1:] * depth.outwards(c)).sum(1))
    v = solve.along_sheets(d, vote.astype(np.float32))
    turn = np.where(v < 0, -1, 1).astype(np.int8)
    a, b = d["na"], d["nb"]
    same = (N[a] * N[b]).sum(1) * v[a] * v[b] > 0
    s = same & (np.minimum(np.abs(v[a]), np.abs(v[b])) > 0.02)
    log(f"  which way is out: clear for {np.mean(np.abs(v) > 0.2):.1%} of the patches; {1 - s.mean():.1%} of the next-line relations dropped")
    d = {**d, "normal": N * turn[:, None], "na": a[s], "nb": b[s], "side": (d["side"] * turn[a])[s], "rays": d["rays"][s], "dist": d["dist"][s]}
    d["angle"] = angle_of(d["centre"], axis).astype(np.float32)
    return d


@njit(cache=True)
def _nearest(label, P, r):
    """Nearest line voxel within r voxels of every point: cell (packed), label, distance."""
    out = np.full((len(P), 2), -1, np.int64)
    dist = np.full(len(P), 99.0, np.float32)
    n = label.shape[0]
    for i in range(len(P)):
        z, y, x = P[i]
        best = r * r + 1e-6
        for a in range(max(0, int(z) - r), min(n, int(z) + r + 2)):
            for b in range(max(0, int(y) - r), min(n, int(y) + r + 2)):
                for c in range(max(0, int(x) - r), min(n, int(x) + r + 2)):
                    if label[a, b, c]:
                        d = (a - z) ** 2 + (b - y) ** 2 + (c - x) ** 2
                        if d < best:
                            best = d
                            out[i, 0], out[i, 1] = ((a // CELL) * 8 + b // CELL) * 8 + c // CELL, label[a, b, c]
        if out[i, 0] >= 0:
            dist[i] = np.sqrt(best)
    return out, dist


def labels(volume, origin, threshold=0, shape=(BLOCK, BLOCK, BLOCK)):
    """The labelled patches of one block (or of any box made of whole cells), exactly as they were numbered: every cell is labelled on
    its own, so the labels are reproducible."""
    m = (volume.box(origin, np.array(origin) + shape) > threshold).astype(np.uint8)
    l = np.zeros(m.shape, np.uint8)
    if m.any():
        patches.split(m, l)
    return l


def _nearest_block(job):
    origin, i, P, r = job
    q, d = _nearest(labels(_worker["volume"], origin, _worker["threshold"]), P - np.array(origin, float), r)
    s = q[:, 0] >= 0
    c = q[s, 0]
    return i[s], d[s], patches.key(origin[0] // CELL + (c >> 6), origin[1] // CELL + (c >> 3 & 7), origin[2] // CELL + (c & 7), q[s, 1])


class Wraps:
    """The numbered region: which wrap every line of the surface prediction belongs to.

    ``K`` patch keys (sorted), ``wrap`` numbers (relative: the origin is arbitrary), ``confidence`` 0-1, ``main`` (patches connected to
    the main piece), ``centre``, ``size``, ``normal`` (outwards), ``sense`` (how the number changes across the +-180 degree line), ``axis``,
    ``path`` and ``threshold`` of the surface prediction."""

    def __init__(self, **k):
        self.__dict__.update(k)

    @classmethod
    def compute(cls, volume, axis=None, z=None, y=None, x=None, sense=None, flat=False, processes=6, threshold=0, cache=CACHE, log=print) -> "Wraps":
        """Number the region (z0, z1), (y0, y1), (x0, x1); default: everything. Without an ``axis`` it is found. ``flat``: the piece is a
        stack of layers that never goes round."""
        shape = open_volume(volume).shape
        z, y, x = (q or (0, n) for q, n in zip((z, y, x), shape))
        d, depth = relations(volume, z, y, x, processes, threshold, cache, not flat, log)
        d["bend"] = None if flat else bends(d)
        if axis is None:
            axis = beside(d, log=log) if flat else locate(d, depth, log)
        return cls.solved(orient(d, axis, depth, log), axis, sense, volume, threshold, log)

    @classmethod
    def solved(cls, d, axis, sense, volume, threshold=0, log=print, more=None) -> "Wraps":
        """The numbers of a region whose patches and relations are ready. ``more``: see ``solve.number``."""
        wrap, confidence, main, sense = solve.number(d, sense, log, more)
        path = str(volume) if isinstance(volume, (str, os.PathLike)) else getattr(volume, "path", "")
        w = cls(K=d["K"], wrap=wrap.astype(np.int16), confidence=confidence, main=main, centre=d["centre"], size=d["size"], normal=d["normal"],
                sense=int(sense), axis=axis, path=path, threshold=threshold)
        if not path:
            w._volume = open_volume(volume)
        return w

    def save(self, file):
        a = self.axis
        np.savez(file, K=self.K, wrap=self.wrap, confidence=self.confidence, main=self.main, centre=self.centre, size=self.size, normal=self.normal,
                 sense=self.sense, axis=np.stack([a.z, a.x, a.y], 1), path=self.path, threshold=self.threshold)

    @classmethod
    def load(cls, file) -> "Wraps":
        with np.load(file) as z:
            d = {k: z[k] for k in z.files}
        return cls(**{**d, "axis": Axis(d["axis"]), "sense": int(d["sense"]), "path": str(d["path"]), "threshold": int(d["threshold"])})

    @property
    def volume(self):
        if not hasattr(self, "_volume"):
            self._volume = open_volume(self.path)
        return self._volume

    @property
    def box(self):
        c = patches.cell_of(self.K)
        return c.min(0) * CELL, (c.max(0) + 1) * CELL

    def lookup(self, keys, least=0.0):
        """Index of each patch key, -1 where it is unknown, off the main piece or less certain than ``least``."""
        i = np.minimum(np.searchsorted(self.K, keys), len(self.K) - 1)
        return np.where((self.K[i] == keys) & self.main[i] & (self.confidence[i] >= least), i, -1)

    def at(self, points, reach=5, processes=1, least=0.0):
        """Wrap number at arbitrary points (n x 3, z y x): the number of the nearest line within ``reach`` voxels.
        Returns (number or -9999, distance, patch index or -1)."""
        P = np.asarray(points, np.float64)
        lo, hi = self.box
        num, dist, which = np.full(len(P), -9999), np.full(len(P), 99.0, np.float32), np.full(len(P), -1)
        inside = np.flatnonzero(np.isfinite(P).all(1) & ((P >= lo) & (P < hi)).all(1))
        if not len(inside):
            return num, dist, which
        o = (P[inside] // BLOCK).astype(np.int64)
        k = (o[:, 0] * 4096 + o[:, 1]) * 4096 + o[:, 2]
        r = np.argsort(k, kind="stable")
        jobs = [(tuple(int(v) * BLOCK for v in o[g[0]]), inside[g], P[inside[g]], reach + 1) for g in np.split(r, np.flatnonzero(np.diff(k[r])) + 1)]

        def put(res):
            for i, d, keys in res:
                j = self.lookup(keys, least)
                dist[i], which[i] = d, j
                s = (j >= 0) & (d <= reach)
                num[i[s]] = self.wrap[j[s]]
        if processes <= 1 or not self.path:
            _worker.update(volume=self.volume, threshold=self.threshold)
            put(map(_nearest_block, jobs))
        else:
            with ProcessPoolExecutor(processes, initializer=_start, initargs=(self.path, self.threshold, None)) as ex:
                put(ex.map(_nearest_block, jobs, chunksize=4))
        return num, dist, which

    def slice(self, z, y0, y1, x0, x1):
        """An xy slice: the wrap number of every line voxel (-9999 elsewhere) and the mask of the surface prediction."""
        from concurrent.futures import ThreadPoolExecutor
        Z = z // CELL * CELL
        out, mask = np.full((y1 - y0, x1 - x0), -9999), np.zeros((y1 - y0, x1 - x0), bool)
        volume = self.volume

        def tile(o):
            b, c = o
            l = labels(volume, (Z, b, c), self.threshold, (CELL, BLOCK, BLOCK))[z - Z].astype(np.int64)
            yy, xx = np.nonzero(l)
            j = self.lookup(patches.key(np.full(len(yy), z // CELL), (b + yy) // CELL, (c + xx) // CELL, l[yy, xx]))
            s = (b + yy >= y0) & (b + yy < y1) & (c + xx >= x0) & (c + xx < x1)
            return yy[s] + b - y0, xx[s] + c - x0, j[s]
        with ThreadPoolExecutor(4) as ex:
            for yy, xx, j in ex.map(tile, [(b, c) for b in range(y0 // BLOCK * BLOCK, y1, BLOCK) for c in range(x0 // BLOCK * BLOCK, x1, BLOCK)]):
                mask[yy, xx] = True
                out[yy, xx] = np.where(j >= 0, self.wrap[j], -9999)
        return out, mask
