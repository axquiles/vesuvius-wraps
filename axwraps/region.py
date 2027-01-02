"""Number a whole region of a scroll and keep the result in one self-contained file."""
from __future__ import annotations

import hashlib
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit

from . import grain, patches, solve
from .axis import Axis, Depth, bends, beside, depth_map, locate, slice_of
from .volume import CACHE, ArrayVolume, in_place, level_of, made_of, open_volume

BLOCK, CELL = patches.BLOCK, patches.CELL
FEWER = 0.8  # with fewer of its sheets marked than this, a region gets a note
FIELDS = ("K", "centre", "size", "normal", "ca", "cb", "cn", "na", "nb", "side", "rays", "dist")
_worker: dict = {}


def _start(path, threshold, folder):
    _worker.update(volume=open_volume(path), threshold=threshold, folder=folder)


def _block(origin):
    """One block, from the cache when it was done before."""
    f = None if _worker["folder"] is None else Path(_worker["folder"]) / "{}_{}_{}.npz".format(*origin)
    if f is not None:
        try:
            with np.load(f) as z:
                return {k: z[k] for k in FIELDS} if "K" in z.files else None
        except (FileNotFoundError, PermissionError):  # the second: Windows, while another process is putting it there
            pass
    r = patches.block(_worker["volume"], origin, _worker["threshold"])
    if f is not None:
        f.parent.mkdir(parents=True, exist_ok=True)
        t = f.with_name(f"{f.stem}.{os.getpid()}.npz")
        np.savez(t, **(r if r is not None else {"empty": 0}))
        in_place(t, f)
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
    if max(y[1], x[1]) > 1024 * CELL:
        raise SystemExit(f"more than {1024 * CELL} voxels across: take a coarser level of the scan")
    blocks = [(a, b, c) for a in range(z[0] // B * B, z[1], B) for b in range(y[0] // B * B, y[1], B) for c in range(x[0] // B * B, x[1], B)]
    source = volume if isinstance(volume, (str, os.PathLike)) else getattr(volume, "path", volume)
    folder = None
    if cache is not None and isinstance(source, (str, os.PathLike)):
        done = Path(source) / "done.txt"  # ``surface.py`` can be stopped and called again: what was kept from before it went on is of no use
        grown = (done.stat().st_mtime_ns,) if done.exists() else ()
        folder = str(Path(cache) / "blocks" / hashlib.sha256(repr((str(source), threshold, 2, *grown)).encode()).hexdigest()[:16])
    heights = Depth.heights(blocks[0][0], blocks[-1][0] + B) if slices else []
    res = []

    def collect(it):
        for k, q in enumerate(it):
            if q is not None:
                res.append(q)
            if k % 100 == 99:
                log(f"  {k + 1}/{len(blocks)} blocks, {sum(len(q['K']) for q in res)} patches, {time.time() - t0:.0f} s")
    log(f"{len(blocks)} blocks of {B} voxels, slices {blocks[0][0]} to {blocks[-1][0] + B}")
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
    log(f"  which way is out: clear for {np.mean(np.abs(v) > 0.2):.1%} of the patches; {np.sum(~s) / max(len(s), 1):.1%} of the next-line relations dropped")
    d = {**d, "normal": N * turn[:, None], "na": a[s], "nb": b[s], "side": (d["side"] * turn[a])[s], "rays": d["rays"][s], "dist": d["dist"][s]}
    d["angle"] = angle_of(d["centre"], axis).astype(np.float32)
    return d


@njit(cache=True)
def _nearest(label, P, r):
    """Nearest line voxel within r voxels of every point: cell (packed), label, distance."""
    out = np.full((len(P), 2), -1, np.int64)
    dist = np.full(len(P), 99.0, np.float32)
    A, B, C = label.shape
    for i in range(len(P)):
        z, y, x = P[i]
        best = r * r + 1e-6
        for a in range(max(0, int(z) - r), min(A, int(z) + r + 2)):
            for b in range(max(0, int(y) - r), min(B, int(y) + r + 2)):
                for c in range(max(0, int(x) - r), min(C, int(x) + r + 2)):
                    if label[a, b, c]:
                        d = (a - z) ** 2 + (b - y) ** 2 + (c - x) ** 2
                        if d < best:
                            best = d
                            out[i, 0], out[i, 1] = ((a // CELL) * 16 + b // CELL) * 16 + c // CELL, label[a, b, c]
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
    """The points of one block. The line nearest to one of them can lie on the other side of a face: all the cells within reach are read."""
    i, P, r = job
    lo, hi = np.maximum(np.floor((P.min(0) - r) / CELL), 0).astype(int), np.floor((P.max(0) + r + 1) / CELL).astype(int) + 1
    q, d = _nearest(labels(_worker["volume"], lo * CELL, _worker["threshold"], (hi - lo) * CELL), P - lo * CELL, r)
    s = q[:, 0] >= 0
    c = q[s, 0]
    return i[s], d[s], patches.key(lo[0] + (c >> 8), lo[1] + (c >> 4 & 15), lo[2] + (c & 15), q[s, 1])


class Wraps:
    """The numbered region: which wrap every line of the surface prediction belongs to.

    ``K`` patch keys (sorted), ``wrap`` numbers (relative: the origin is arbitrary), ``confidence`` 0-1, ``main`` (patches connected to
    the main piece), ``centre``, ``size``, ``normal`` (outwards), ``sense`` (how the number changes across the +-180 degree line), ``axis``,
    ``path`` and ``threshold`` of the surface prediction, ``directions`` (path of the direction maps that were used, if any), ``flat`` (a stack
    of layers that never goes round)."""
    directions, flat = "", False

    def __init__(self, **k):
        self.__dict__.update(k)

    @classmethod
    def compute(cls, volume, axis=None, z=None, y=None, x=None, sense=None, flat=False, processes=6, threshold=0, cache=CACHE, log=print, directions=None,
                turns=None, scan=None, known=None, joints=None) -> "Wraps":
        """Number the region (z0, z1), (y0, y1), (x0, x1); default: everything, or what has been marked of it (``surface``). Without an ``axis`` it is found. ``flat``: the piece is a
        stack of layers that never goes round. ``directions``: the ``*.lasagna.json`` of the direction maps of the scan (default: the published
        ones when there are any; "": do without). ``turns``: a file for the answers of a second network that counts
        (``turns.py``); it looks at the ``scan`` (default: the published one that the surface prediction was made on). ``joints``: a file for what is seen in that scan of the fibres behind every line of the core; where they say
        that two lines beside each other are not a turn apart, it is numbered again without that (``joints.py``). ``known``: numbers that people gave (``known.together``)."""
        from .surface import marked
        shape = open_volume(volume).shape
        all_of_it = marked(cls._path(volume)) or [(0, n) for n in shape]
        z, y, x = (q or (a, min(b, n)) for q, (a, b), n in zip((z, y, x), all_of_it, shape))
        d, depth = relations(volume, z, y, x, processes, threshold, cache, not flat, log)
        d["bend"] = None if flat else bends(d)
        if axis is None:
            axis = beside(d, log=log) if flat else locate(d, depth, log)
        if directions is None:
            directions = grain.published(getattr(volume, "path", volume))
            log(f"direction of the layers: {directions or 'no published maps for this scan'}")
        d, more = orient(d, axis, depth, log), None
        if turns:
            from .surface import scan_for
            from .turns import MOST, ZOOM, ask, close, outside, relations as counted, roomy
            path = getattr(volume, "path", volume)
            scan, some, own = scan_for(path, scan), {ZOOM: close(d)}, made_of(cls._path(volume))["network"]
            if not own:  # the published predictions leave sheets out where there is room, too; the network of ``surface`` finds them
                some[1.0] = roomy(d)
            if not flat:
                log("the numbers without the second network, to know where the core is")
                d = cls._directed(d, axis, volume, directions, log)
                out = outside(cls.solved(d, axis, sense, volume, threshold, log, None, directions))
                some = {k: s & out for k, s in some.items()}
            more = counted(d, ask(d, scan, turns, some, log=log), most=MOST if own else np.inf, log=log)
        d = cls._directed(d, axis, volume, directions, log) if known is not None or joints else d
        w = cls.solved(d, axis, sense, volume, threshold, log, more, directions)
        if joints and not flat:
            from .joints import apart, look, microns
            from .surface import scan_for
            scan = scan_for(getattr(volume, "path", volume), scan)
            less = apart(w, d, look(w, scan, joints, microns(scan), log), microns(scan), log)
            if less is not None:
                log("everything again, without that")
                d = less
                w = cls.solved(d, axis, w.sense, volume, threshold, log, more, directions)
        if known is not None:
            from .known import relations as said, report
            marks = said(w, known, log, processes)
            if marks is not None:
                log("everything again, with the marks")
                more = marks if more is None else tuple(np.concatenate(q) for q in zip(more, marks))
                w = cls.solved(d, axis, w.sense, volume, threshold, log, more, directions)
            report(w, known, log, processes)
        w.flat = flat
        return w

    @staticmethod
    def _path(volume):
        return str(volume) if isinstance(volume, (str, os.PathLike)) else getattr(volume, "path", "")

    @classmethod
    def _directed(cls, d, axis, volume, directions, log):
        """``d`` with what the maps of the direction of the layers say; once is enough."""
        if not directions or "ga" in d:
            return d
        maps = grain.Directions(directions, level_of(cls._path(volume)))
        d = {**d, **grain.relations(d, axis, maps, log), **grain.between(d, maps, log)}
        if grain.marked(d) < FEWER and not made_of(cls._path(volume))["network"]:
            log("  NOTE: this prediction leaves many sheets out. They get no number and will be missing; `surface` marks more of them, with a graphics card")
        return d

    @classmethod
    def solved(cls, d, axis, sense, volume, threshold=0, log=print, more=None, directions="") -> "Wraps":
        """The numbers of a region whose patches and relations are ready. ``more``: see ``solve.number``."""
        path, d = cls._path(volume), cls._directed(d, axis, volume, directions, log)
        wrap, confidence, main, sense = solve.number(d, sense, log, more, made_of(path)["network"])
        w = cls(K=d["K"], wrap=wrap.astype(np.int16), confidence=confidence, main=main, centre=d["centre"], size=d["size"], normal=d["normal"],
                sense=int(sense), axis=axis, path=path, threshold=threshold, directions=str(directions))
        if not path:
            w._volume = open_volume(volume)
        return w

    def save(self, file):
        a = self.axis
        np.savez(file, K=self.K, wrap=self.wrap, confidence=self.confidence, main=self.main, centre=self.centre, size=self.size, normal=self.normal,
                 sense=self.sense, axis=np.stack([a.z, a.x, a.y], 1), path=self.path, threshold=self.threshold, directions=self.directions, flat=self.flat)

    @classmethod
    def load(cls, file) -> "Wraps":
        with np.load(file) as z:
            d = {k: z[k] for k in z.files}
        return cls(**{**d, "axis": Axis(d["axis"]), "sense": int(d["sense"]), "path": str(d["path"]), "threshold": int(d["threshold"]), "directions": str(d.get("directions", "")), "flat": bool(d.get("flat", False))})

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
        jobs = [(inside[g], P[inside[g]], reach + 1) for g in np.split(r, np.flatnonzero(np.diff(k[r])) + 1)]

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
