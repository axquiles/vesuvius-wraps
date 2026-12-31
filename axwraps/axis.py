"""Where the middle of the scroll is, and which way is out.

* :class:`Axis`: the scroll axis (umbilicus): published, from a file, or found here.
* :class:`Depth`: how deep inside the scroll every point is, counted in lines of the surface prediction: "outwards" is where it gets less
  deep. Unlike the direction away from the axis, this also holds in crushed and folded scrolls, where the sheets of a lobe run along the
  radius. Close to the core it can be off by the lines that the prediction misses on one side.
* :func:`bends`: which way the sheets bend. This is what tells inside from outside close to the core, and where the core is."""
from __future__ import annotations

import json
import re
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit

from . import solve
from .volume import BUCKET, _http

STEP = 16     # distance between the points of a depth map, voxels
CORE = 0.7    # the axis is at least this deep, against the deepest point (sheets also go round the middle of a lobe, but that is not deep)
MOVE = 0.25   # what it costs that the axis leans, for every voxel sideways per voxel of height; 1 is what papyrus counts that goes round it perfectly


class Axis:
    """x and y of the scroll centre as a function of z (linear between control points, constant beyond them)."""

    def __init__(self, points):
        p = np.array(list(points), float).reshape(-1, 3)
        self.z, self.x, self.y = p[np.argsort(p[:, 0], kind="stable")].T

    def __call__(self, z):
        return np.interp(z, self.z, self.x), np.interp(z, self.z, self.y)

    def steady(self) -> "Axis":
        """Without its slips: points that are further from the line between their neighbours than these are from each other (in PHerc. 358 there is one, 5,400 voxels off)."""
        p = np.stack([self.z, self.x, self.y], 1)
        while len(p) > 2:
            f = ((p[1:-1, 0] - p[:-2, 0]) / (p[2:, 0] - p[:-2, 0]))[:, None]
            off = np.linalg.norm(p[1:-1, 1:] - (1 - f) * p[:-2, 1:] - f * p[2:, 1:], axis=1) / (p[2:, 0] - p[:-2, 0])
            if off.max() <= 1:
                break
            p = np.delete(p, off.argmax() + 1, 0)
        return Axis(p)

    @classmethod
    def load(cls, path) -> "Axis":
        d = json.loads(Path(path).read_text())
        return cls([(q["z"], q["x"], q["y"]) for q in d["control_points"]])

    def save(self, path):
        q = [dict(z=float(z), y=float(y), x=float(x)) for z, x, y in zip(self.z, self.x, self.y)]
        # "points" is what VC3D and its object store import (with an identity), "control_points" what the spiral fit and the open data have
        d = {"vc_umbilicus_json_version": "1", "uuid": str(uuid.uuid5(uuid.NAMESPACE_OID, json.dumps(q))), "name": "umbilicus", "points": q, "control_points": q}
        Path(path).write_text(json.dumps(d, indent=1))

    @classmethod
    def published(cls, scroll: str, volume: str, level: int = 0) -> "Axis | None":
        """The umbilicus the team published for that volume, or None. The files are in full-resolution voxels: ``level`` is the pyramid
        level the surface prediction was made on."""
        http = _http()
        r = http.request("GET", f"{BUCKET}/?list-type=2&prefix={scroll}/representations/umbilicus/{volume}-umbilicus-")
        keys = re.findall(r"<Key>([^<]+\.json)</Key>", r.data.decode())
        if not keys:
            return None
        d, f = json.loads(http.request("GET", f"{BUCKET}/{sorted(keys)[-1]}").data), 0.5**level
        return cls([(q["z"] * f, q["x"] * f, q["y"] * f) for q in d["control_points"]]).steady()


def slice_of(volume, z, threshold=0, side=512):
    """The surface prediction of one whole slice, as 0 and 1."""
    _, h, w = volume.shape
    m = np.zeros((h, w), np.uint8)

    def tile(o):
        y, x = o
        t = volume.box((z, y, x), (z + 1, min(y + side, h), min(x + side, w)))[0]
        m[y:y + t.shape[0], x:x + t.shape[1]] = t > threshold
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(tile, [(y, x) for y in range(0, h, side) for x in range(0, w, side)]))
    return m


def depth_map(m, directions=24, rank=3):
    """Depth of every ``STEP``-th point of a slice: the number of lines between it and the outside along the easiest of the straight ways
    out (the third easiest, so that one lucky hole does not count). Every wrap that goes round a point has to be crossed to get out, so
    the core of a scroll is the deepest place, also when it is crushed or folded."""
    import cv2
    solid = cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((24, 24), np.uint8))  # meaningless solid blocks outside the scan mask
    m = np.where(cv2.dilate(solid, np.ones((9, 9), np.uint8)) > 0, 0, m).astype(np.uint8)
    h, w = m.shape
    n = int(np.hypot(h, w)) // STEP * STEP + 2 * STEP
    y, x = np.mgrid[0:-(-h // STEP), 0:-(-w // STEP)] * STEP + STEP // 2 - np.array([h / 2, w / 2])[:, None, None]
    out = []
    for a in np.arange(directions) * np.pi / directions:
        c, s = np.cos(a), np.sin(a)  # u along the way out, v across it (one row every STEP)
        t = np.float32([[c, -s * STEP, w / 2 - (c - s) * n / 2], [s, c * STEP, h / 2 - (s + c) * n / 2]])
        r = cv2.warpAffine(m, t, (n, n // STEP), flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP)
        e = np.zeros(r.shape, np.int32)
        np.cumsum(r[:, 1:] > r[:, :-1], 1, out=e[:, 1:])
        i = np.clip(np.round((c * y - s * x + n / 2) / STEP).astype(int), 0, len(r) - 1)
        j = np.clip(np.round(c * x + s * y + n / 2).astype(int), 0, n - 1)
        out += [cv2.blur(q.astype(np.float32), (3, 3)) for q in (e[i, j], e[i, -1] - e[i, j])]
    return cv2.GaussianBlur(np.partition(np.stack(out), rank - 1, 0)[rank - 1], (0, 0), 1.5)


class Depth:
    """Depth maps of a few slices, sorted by height: ``z`` and ``maps`` (slices x rows x columns, a value every ``STEP`` voxels)."""

    def __init__(self, z, maps):
        o = np.argsort(z)
        self.z, self.maps = np.asarray(z)[o], np.stack(maps)[o].astype(np.float32)

    @staticmethod
    def heights(z0, z1, every=128):
        n = max(1, round((z1 - z0) / every))
        return [int(z0 + (k + 0.5) * (z1 - z0) / n) for k in range(n)]

    def _index(self, p):
        k = np.abs(p[:, 0, None] - self.z[None]).argmin(1) if len(self.z) > 1 else np.zeros(len(p), int)
        i, j = (np.clip((p[:, e] / STEP).astype(int), 0, self.maps.shape[e] - 1) for e in (1, 2))
        return k, i, j

    def at(self, p):
        """Depth at points (z, y, x), from the nearest slice."""
        return self.maps[self._index(p)]

    def outwards(self, p):
        """Unit direction (y, x) in which points (z, y, x) get less deep, times how clear that is (0-1). From the nearest slice."""
        out = np.zeros((len(p), 2), np.float32)
        k, i, j = self._index(p)
        for s in np.unique(k):
            q = k == s
            g = np.stack(np.gradient(self.maps[s], STEP), -1)[i[q], j[q]]
            out[q] = -g / np.sqrt((g**2).sum(-1, keepdims=True) + 0.01**2)  # a line every 100 voxels is hardly a direction
        return out


def bends(d: dict) -> np.ndarray:
    """Which way is out, told by how the sheets bend: along a sheet, the normals that point outwards open up. Per patch, + when its stored
    normal points outwards, near 0 when its sheet is flat for a long stretch. Whatever the shape, once around the scroll a sheet turns by
    exactly one whole turn, so this is most certain at the core, where the turns are tight and depth cannot tell."""
    a, b, N, c = d["ca"], d["cb"], d["normal"], d["centre"]
    t = c[b, 1:] - c[a, 1:]
    n, p = np.hypot(*t.T), (N[a] * N[b]).sum(1)
    s = np.where(p < 0, -1, 1)
    q = np.clip(((s[:, None] * N[b, 1:] - N[a, 1:]) * t).sum(1) / np.maximum(n, 1), -0.6, 0.6)  # radians turned from one to the other
    q *= solve.contact_weight(d) * ((n > 16) & (np.abs(p) > 0.5))
    v = np.bincount(a, q, len(N)) + np.bincount(b, s * q, len(N))
    return np.clip(solve.along_sheets(d, v.astype(np.float32), 0.003) / 0.05, -1, 1)


def _upright(d: dict):
    """The patches worth using, single sheets that stand along z: which, and their unit normals in the slice."""
    N = d["normal"]
    h = np.hypot(N[:, 1], N[:, 2])
    s = np.flatnonzero((d["size"] > 200) & (h > 0.7))
    return s, N[s, 1:] / h[s, None]


@njit(cache=True)
def _around(p, n, C):
    """For every candidate centre, how much of the papyrus around it goes round it: the mean of the cosine between the outward normals
    ``n`` and the direction away from the candidate, all scales counting the same."""
    out = np.zeros(len(C))
    for k in range(len(C)):
        s = t = 0.0
        for i in range(len(p)):
            y, x = p[i, 0] - C[k, 0], p[i, 1] - C[k, 1]
            r = np.sqrt(y * y + x * x)
            w = 1 / (r + 60) ** 2
            s += w * (n[i, 0] * y + n[i, 1] * x) / (r + 30)
            t += w
        out[k] = s / t
    return out


class _Core:
    """What there is to choose the axis from in one slice: how deep every point is, and the patches around with their outward normals."""

    def __init__(self, z, m, p, n):
        self.z, self.m, self.p, self.n = z, m, p, n
        i, j = np.nonzero(m >= CORE * m.max())
        self.points = (np.stack([i, j], 1) + 0.5) * STEP
        s = (i % 5 == 0) & (j % 5 == 0)
        self.first = self.points[s] if s.sum() > 40 else self.points  # coarse, then fine

    def deep(self, C):
        i, j = (np.asarray(C) / STEP).astype(int).T
        return self.m[i, j]

    def score(self, C):
        """How good the points are as the axis: how much of the papyrus goes round them."""
        return _around(self.p, self.n, C)

    @staticmethod
    def of(d: dict, depth: Depth, log=print) -> list:
        """One for every slice of ``depth`` with enough papyrus."""
        s, n = _upright(d)
        n, out = n * d["bend"][s, None], []
        for z, m in zip(depth.z, depth.maps):
            q = np.abs(d["centre"][s, 0] - z) < 64
            if m.max() < 2 or q.sum() < 200:
                log(f"  z {z}: almost no papyrus ({q.sum()} patches)")
                continue
            out.append(_Core(z, m, d["centre"][s[q], 1:].astype(float), n[q].astype(float)))
        return out


def through(cores: list, log=print) -> Axis:
    """The axis through some slices: the best points of all of them together, less what it costs to lean from one to the next (``MOVE``).
    Without that a slice can take another place of the core for the axis than the one before, and the turns between the two are lost."""
    if not cores:
        raise SystemExit("no papyrus found, cannot find the axis")
    best, back = cores[0].score(cores[0].first), []
    for a, b in zip(cores[:-1], cores[1:]):
        t = best[None] - MOVE * np.linalg.norm(b.first[:, None] - a.first[None], axis=2) / (b.z - a.z)
        back.append(t.argmax(1))
        best = b.score(b.first) + t.max(1)
    k = [int(best.argmax())]
    for q in back[::-1]:
        k.append(int(q[k[-1]]))
    out = []
    for c, i in zip(cores, k[::-1]):
        near = c.points[np.abs(c.points - c.first[i]).max(1) <= 5 * STEP]
        y, x = near[c.score(near).argmax()]
        out.append((c.z, x, y))
        q = np.array([[y, x]])
        log(f"  z {c.z}: x {x:.0f}, y {y:.0f}; {c.deep(q)[0]:.0f} lines deep, roundness {_around(c.p, c.n, q)[0]:.2f}")
    return Axis(out)


def locate(d: dict, depth: Depth, log=print) -> Axis:
    """The axis of a region whose patches and contacts are known: in every slice of ``depth``, a deep point that the sheets go round. In a
    crushed scroll any point of the core line is as good as another, so it may move along that line from slice to slice; what matters is
    that it stays inside the innermost wraps."""
    return through(_Core.of(d, depth, log), log)


def estimate(volume, z0: int, z1: int, slices: int = 8, processes: int = 6, log=print) -> Axis:
    """The axis alone, without numbering anything: looks at the core of a few slices only."""
    from .region import relations
    out = []
    for z in Depth.heights(z0, z1, (z1 - z0) / slices):
        m = depth_map(slice_of(volume, z))
        if m.max() < 2:
            continue
        i, j = np.nonzero(m >= CORE * m.max())
        y, x = ((max(0, q.min() - 20) * STEP, (q.max() + 21) * STEP) for q in (i, j))
        d = relations(volume, (z, z + 1), y, x, processes, slices=False, log=lambda *_: None)[0]
        d["bend"] = bends(d)
        out += _Core.of(d, Depth([z], [m]), log)
    return through(out, log)


def beside(d: dict, far: float = 30000.0, log=print) -> Axis:
    """For flat pieces, a stack of layers that never goes round: an axis far away to one side, so that "outwards" simply means across
    the stack and no layer ever comes back to itself."""
    s, u = _upright(d)
    if not len(s):
        raise SystemExit("no papyrus found, cannot place the axis")
    w, c = d["size"][s].astype(float), d["centre"][s]
    n = np.linalg.eigh(np.einsum("i,ij,ik->jk", w, u, u))[1][:, 1]
    n = n if n[0] > 0 else -n  # below the piece in the slice, away from the +-180 degree line
    p = np.average(c[:, 1:], 0, w) + far * n
    log(f"  flat piece: axis placed {far:.0f} voxels away; {np.average(np.abs(u @ n) > 0.8, 0, w):.0%} of the patches face it")
    return Axis([(c[:, 0].min(), p[1], p[0]), (c[:, 0].max(), p[1], p[0])])


def nearer(wraps) -> Axis:
    """The axis of a flat piece for ``sheets``: on the same side as that of ``beside``, but so near that one step of the angle is short on the layers. They take up less than a
    third of a turn there."""
    s = wraps.main & (wraps.size > 100)
    c = wraps.centre[s].astype(float)
    x, y = wraps.axis(c[:, 0])
    n = np.stack([y - c[:, 1], x - c[:, 2]], 1).mean(0)
    n /= np.linalg.norm(n)
    t = np.array([-n[1], n[0]])
    (a0, a1), (b0, b, b1) = np.percentile(c[:, 1:] @ t, (0.5, 99.5)), np.percentile(c[:, 1:] @ n, (0.5, 50, 99.5))
    p = t * (a0 + a1) / 2 + n * (b + max(0.6 * (a1 - a0), 1.5 * (b1 - b0)))
    return Axis([(c[:, 0].min(), p[1], p[0]), (c[:, 0].max(), p[1], p[0])])
