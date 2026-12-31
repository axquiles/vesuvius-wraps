"""Read another count of the same scroll, and find how its numbers correspond to ours.

Every program starts at its own number, counts inwards or outwards and has its own line where a turn ends. The other count can be

* a ``winding_inference_crossings`` store: what the team's neural winding model, sheetwalk, scrollturns or ``axwraps export`` write;
* a folder of tifxyz surfaces, one per turn, as voluta, sheetwalk, scrollturns or the spiral fit leave them;
* the ``constraints.npz`` of turncount: chains of points with the number of their turn;
* another ``wraps.npz``, for instance made from another surface prediction of the same scan.

``PATH*0.25`` when its coordinates have to be multiplied to be the ones of the surface prediction."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from . import tifxyz
from .region import Wraps, angle_of

BINS, MOST = 720, 60  # directions around the axis; number differences looked at to each side of the most common one
EVERY, NEXT = 40.0, 64.0  # surfaces: one point every so many voxels, and how far away the next turn is looked for


def store_of(path):
    path = Path(path)
    return next((q for q in (path, path / "winding_inference") if (q / "manifest.json").exists()), None)


def place(other, scale=1.0):
    """``PATH`` or ``PATH*0.25`` -> the path, and what its coordinates are multiplied by."""
    path, times, by = str(other).rpartition("*")
    return (Path(path), scale * float(by)) if times else (Path(other), scale)


def is_wraps(path):
    if not Path(path).is_file():
        return False
    with np.load(path) as z:
        return "wrap" in z.files


def turn(a, b, sense):
    """What the number of a sheet changes by when the direction around the axis goes from ``a`` to ``b`` (radians) and passes the +-180 degree line."""
    d = b - a
    return np.where(d < -np.pi, 1, np.where(d > np.pi, -1, 0)) * sense


def crossings(path, lo=(-np.inf,) * 3, hi=(np.inf,) * 3, scale=1.0) -> dict:
    """The sheets that another count found between ``lo`` and ``hi``: ``p`` (z, y, x), ``n`` the whole number it gives them, ``at`` the point whose
    direction that number is for, ``pairs`` (first, second) of these points that it ties to each other, and ``sure``, from 0 to 1."""
    path, inside = Path(path), lambda p: ((p >= lo) & (p < hi)).all(1)
    if (store := store_of(path)) is not None:
        parts, rays = [], 0
        for shard in json.loads((store / "manifest.json").read_text())["shards"]:
            f = store / shard["name"]
            o, d, first, t = (np.load(f / f"{q}.npy") for q in ("ray_origin_zyx", "ray_step_zyx", "crossing_offsets", "crossing_t"))
            r = np.repeat(np.arange(len(o)), np.diff(first))
            p = at = tifxyz.scaled(o[r] + t[:, None] * d[r], scale)
            if (f / "crossing_winding.npy").exists():  # one global number per crossing
                n = np.load(f / "crossing_winding.npy")
                s = n != np.iinfo(n.dtype).min
            else:  # wraps further out than the start of the ray, which has its own number
                n, at = np.load(f / "crossing_level.npy").astype(np.int32) + np.load(f / "seed_winding.npy")[r], tifxyz.scaled(o[r], scale)
                s = np.ones(len(n), bool)
            sure = np.load(f / "crossing_firmness.npy") / 100 if (f / "crossing_firmness.npy").exists() else np.ones(len(n))
            s &= inside(p)
            parts.append((p[s].astype(np.float32), n[s].astype(np.int32), at[s].astype(np.float32), rays + r[s], sure[s].astype(np.float32)))
            rays += len(o)
        p, n, at, ray, sure = (np.concatenate(q) for q in zip(*parts))
    elif path.is_dir():
        return surfaces(path, lo, hi, scale)
    else:
        with np.load(path) as z:
            if not {"position", "turn", "constraint"} <= set(z.files):
                raise SystemExit(f"{path}: not a count that I know (wraps.npz, constraints.npz of turncount, a winding_inference store or a folder of tifxyz surfaces)")
            p = tifxyz.scaled(z["position"], scale)
            s = inside(p)
            p, n, ray, sure = p[s].astype(np.float32), z["turn"][s].astype(np.int32), z["constraint"][s], z["agree"][s].astype(np.float32) if "agree" in z.files else np.ones(s.sum(), np.float32)
            at = p
    a = np.flatnonzero(ray[1:] == ray[:-1])
    return dict(p=p, n=n, at=at, pairs=(a, a + 1), sure=sure)


def surfaces(folder, lo, hi, scale=1.0) -> dict:
    """``crossings`` of a folder of tifxyz surfaces, one or more per turn. The number of the turn is in ``meta.json`` (``turn``) or at the end of the name of the surface. A
    ``mark.tif`` with something other than 1 (voluta: over a hole, stretched, in doubt) leaves a point out, and so does a ``turn.tif`` of another turn (scrollturns: its surfaces
    go on a little at both ends); a ``confidence.tif`` (sheetwalk: per cent) or ``sure.tif`` (scrollturns: up to 255) says how sure it is."""
    import tifffile
    P, N, S = [], [], []
    for f in sorted(Path(folder).rglob("x.tif")):
        m, name = json.loads((f.parent / "meta.json").read_text()) if (f.parent / "meta.json").exists() else {}, re.search(r"-?\d+$", f.parent.name)
        if "turn" not in m and not name:
            continue
        g, step = tifxyz.read(f.parent)
        k = max(1, round(EVERY / step / scale))  # nodes to move on
        g = g[k // 2::k, k // 2::k, ::-1]
        s = np.isfinite(g).all(-1)
        if (f.parent / "mark.tif").exists():
            s &= tifffile.imread(f.parent / "mark.tif")[k // 2::k, k // 2::k] == 1
        if (f.parent / "turn.tif").exists() and "winding" in m:
            s &= np.floor(tifffile.imread(f.parent / "turn.tif")[k // 2::k, k // 2::k]) == m["winding"]
        c = np.ones(s.shape, np.float32)
        for sure, most in (("confidence.tif", 100), ("sure.tif", 255)):
            if (f.parent / sure).exists():
                c = np.clip(tifffile.imread(f.parent / sure)[k // 2::k, k // 2::k] / np.float32(most), 0, 1)
        p = tifxyz.scaled(g[s], scale)
        b = ((p >= lo) & (p < hi)).all(1)
        P.append(p[b]), S.append(c[s][b]), N.append(np.full(b.sum(), int(m.get("turn", name and name.group())), np.int32))
    if not P or not sum(map(len, P)):
        return dict(p=np.zeros((0, 3), np.float32), n=np.zeros(0, np.int32), at=np.zeros((0, 3), np.float32), pairs=(np.zeros(0, int),) * 2, sure=np.zeros(0, np.float32))
    p, n, sure = np.concatenate(P).astype(np.float32), np.concatenate(N), np.concatenate(S).astype(np.float32)
    which, I, J = {t: np.flatnonzero(n == t) for t in np.unique(n)}, [], []
    trees = {t: cKDTree(p[b]) for t, b in which.items()}
    for t, a in which.items():
        for u in (t + 1, t + 2, t + 3):  # the next turn, or the first one after it that is there
            if u in which and len(a):
                far, k = trees[u].query(p[a], distance_upper_bound=NEXT, workers=-1)
                s = np.isfinite(far)
                I.append(a[s]), J.append(which[u][k[s]])
                a = a[~s]
    return dict(p=p, n=n, at=p, pairs=(np.concatenate(I), np.concatenate(J)) if I else (np.zeros(0, int),) * 2, sure=sure)


def correspond(ours, theirs, angle):
    """How the numbers of two counts correspond at the same points: ``ours = way * theirs + start``, plus ``jump`` (-1, 0 or 1) in the
    directions past ``cut``, where the turn of the other one ends. Returns (way, start, jump, cut in radians, how many points say so)."""
    best = None
    b = np.clip(((angle + np.pi) / (2 * np.pi) * BINS).astype(int), 0, BINS - 1)
    for way in (1, -1):
        d = ours - way * theirs
        v, m = np.unique(d, return_counts=True)
        low = v[m.argmax()] - MOST
        s = (d >= low) & (d <= low + 2 * MOST)
        count = np.zeros((BINS, 2 * MOST + 3), np.int64)
        np.add.at(count, (b[s], d[s] - low + 1), 1)
        before = np.vstack([np.zeros(count.shape[1], np.int64), np.cumsum(count, 0)])
        after = before[-1] - before
        for jump in (0, 1, -1):
            q = before[:, 1:-1] + after[:, 1 + jump:after.shape[1] - 1 + jump]
            i, k = np.unravel_index(q.argmax(), q.shape)
            if best is None or q[i, k] > best[4]:
                best = way, int(low + k), jump, i / BINS * 2 * np.pi - np.pi, int(q[i, k])
    return best

