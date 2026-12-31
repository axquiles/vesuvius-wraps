"""Whole sheets, one per wrap, from the wrap numbers.

Every point has a height and an angle along its wrap (``frame``: the angle seen from the axis, bent until it follows the sheets, so that
sheets that run towards the axis or fold back have one point per angle too). For each wrap we fill a table (height x angle) with the place
where its line is seen. Entries that do not fit their neighbours are dropped. Where a wrap has no line, the gap is filled with the shape of
the wraps inside and outside it, joined without a step to what is seen around the gap. That is done twice: the second time without the lines
that turned out to be far from the sheet of their number. Where the direction of the layers is known, what fills the gaps then follows it
(``gaps``). Then the sheets take, twice, the lines that pass right next to them in the gaps and have no number, or one that does not fit there.
Last, what fills the gaps is drawn to the scraps of its own lines that are left in them. Where a sheet then goes through the lines of others,
it has ended: there the papyrus is broken, and nothing is written.
Each table is then flattened with as little distortion as possible (ARAP) and written as a tifxyz surface.

Limits: folds narrower than about 50 voxels are only partly represented."""
from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from copy import copy
from pathlib import Path

import numpy as np
from numba import njit, prange
from scipy import ndimage as nd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from . import gaps, passes, region, tifxyz
from .axis import Axis, nearer
from .frame import follow
from .grain import Directions
from .patches import BLOCK, CELL, cell_of, key
from .surface import scan_for
from .volume import level_of

NA = 1571          # table entries in one turn
DA, DZ = 2 * np.pi / NA, 5.0  # table entry: angle (rad), height (voxels)
AGAIN = (150, 150)  # rounds in which the gaps take the lines that pass by, and sweeps of ``_fill`` in each
NEAR = 0.35         # a line without a number, or with one that does not fit, belongs to a sheet that passes nearer than this part of the way to the next one
TOUCH = 3.0         # a sheet touches the patches of lines, whatever their number, that it passes nearer than so many voxels;
ALONG, ACROSS = 0.87, 0.77  # they run along it, or across it, when the cosine of the angle between them is more than the first, less than the second
CUT, AROUND = 0.3, 40.0    # and it ends where this part of those that it touches, so many voxels around, runs across it,
AIR = 24.0           # or where there is no line at all that is nearer than so many voxels
PIECES = " bcdefgh"  # a sheet in more than one piece: what comes after its number in their names, the largest first


@njit(cache=True, fastmath=True)
def _collect(L, lo, ex, ey, bend, a0, z0, nz, na):
    """For every patch of a block: the table entries it covers, voxels in each, sums of the place seen from the axis (x, y, against
    ``lo[3:]``) and of its square. ``bend``: what to add to the angle seen from the axis, every 16 voxels in a slice and every 128 in height."""
    out = np.zeros((4000000, 7), np.float32)
    m = 0
    where = np.full((nz, na), -1, np.int64)
    for a in range(L.shape[0] // CELL):
        for b in range(L.shape[1] // CELL):
            for c in range(L.shape[2] // CELL):
                for l in range(1, 251):
                    first, more = m, False
                    for z in range(a * CELL, a * CELL + CELL):
                        iz = int((lo[0] + z - z0) / DZ)
                        for y in range(b * CELL, b * CELL + CELL):
                            dy = lo[1] + y - ey[z]
                            for x in range(c * CELL, c * CELL + CELL):
                                if L[z, y, x] != l:
                                    more = more or L[z, y, x] > l
                                    continue
                                dx = lo[2] + x - ex[z]
                                i, j, k = z >> 7, y >> 4, x >> 4
                                u, v, w = (z & 127) / 128, (y & 15) / 16, (x & 15) / 16
                                q0 = (bend[i, j, k] * (1 - w) + bend[i, j, k + 1] * w) * (1 - v) + (bend[i, j + 1, k] * (1 - w) + bend[i, j + 1, k + 1] * w) * v
                                q1 = (bend[i + 1, j, k] * (1 - w) + bend[i + 1, j, k + 1] * w) * (1 - v) + (bend[i + 1, j + 1, k] * (1 - w) + bend[i + 1, j + 1, k + 1] * w) * v
                                ia = int(np.floor((np.arctan2(dx, -dy) + q0 * (1 - u) + q1 * u - a0) / DA))
                                if ia < 0 or ia >= na or iz >= nz:
                                    continue
                                k = where[iz, ia]
                                if k < first:
                                    if m >= len(out):
                                        return out[:m]
                                    k = where[iz, ia] = m
                                    m += 1
                                    out[k, 0], out[k, 1], out[k, 2] = ((a * 8 + b) * 8 + c) * 256 + l, iz, ia
                                px, py = dx - lo[3], dy - lo[4]
                                out[k, 3] += 1
                                out[k, 4] += px
                                out[k, 5] += py
                                out[k, 6] += px * px + py * py
                    if not more:
                        break
    return out[:m]


def _start(path, threshold, frame):
    region._start(path, threshold, None)
    region._worker["frame"] = frame


def _entries(o):
    """Table entries of one block: patch keys, then per entry patch, height, angle, voxels, mean x and y seen from the axis, variance."""
    w = region._worker
    L = region.labels(w["volume"], o, w["threshold"])
    if not L.any():
        return None
    ex, ey = w["frame"].axis(o[0] + np.arange(BLOCK))
    g = np.stack(np.meshgrid(o[0] + np.array([0.0, 128, 256]), o[1] + np.arange(0.0, 257, 16), o[2] + np.arange(0.0, 257, 16), indexing="ij"), -1)
    bend = w["frame"].correction(g.reshape(-1, 3)).reshape(g.shape[:3])
    q = region.angle_of(g.reshape(-1, 3), w["frame"].axis)
    if np.ptp(q) > 3.5:
        q = np.array([-np.pi, np.pi])
    a0 = (np.floor((q.min() + bend.min()) / DA) - 1) * DA
    na = int(np.ceil((q.max() + bend.max() - a0) / DA)) + 2
    z0 = np.floor(o[0] / DZ) * DZ
    u0, v0 = float(o[2] + 128 - ex[128]), float(o[1] + 128 - ey[128])
    s = _collect(L, np.array([*o, u0, v0], np.float64), ex, ey, bend, a0, z0, int(BLOCK / DZ) + 2, na)
    k = s[:, 0].astype(np.int64)
    c = k >> 8
    K, p = np.unique(key(o[0] // CELL + (c >> 6), o[1] // CELL + (c >> 3 & 7), o[2] // CELL + (c & 7), k & 255), return_inverse=True)
    x, y = s[:, 4].astype(np.float64) / s[:, 3], s[:, 5].astype(np.float64) / s[:, 3]
    v = np.maximum(s[:, 6] / s[:, 3] - x**2 - y**2, 0)
    return (K, p.astype(np.int32), s[:, 1].astype(np.int32) + int(round(z0 / DZ)), s[:, 2].astype(np.int32) + int(round(a0 / DA)), s[:, 3].astype(np.uint16),
            (x + u0).astype(np.float32), (y + v0).astype(np.float32), v.astype(np.float32))


def _places(num, i, a, shape, first, sense):
    """Index in the table of wraps x heights x angles of every entry, -1 for those outside. ``first``: what the table starts with."""
    turn = (a + NA // 2) // NA  # past +-180 degrees along the wrap it is the next wrap
    n, y, x = num + sense * turn - first[0], i - first[1], a - turn * NA - first[2]
    inside = (n >= 0) & (n < shape[0]) & (y >= 0) & (y < shape[1]) & (x >= 0) & (x < shape[2])
    return np.where(inside, (n.astype(np.int64) * shape[1] + y) * shape[2] + x, -1).astype(np.int32 if np.prod(shape, dtype=np.int64) < 2**31 else np.int64)


def _place(i, a, shape, first):
    """Index of every entry in the table of one wrap, whichever it is; -1 for those outside."""
    y, x = i - first[1], a - (a + NA // 2) // NA * NA - first[2]
    return np.where((y >= 0) & (y < shape[1]) & (x >= 0) & (x < shape[2]), y * shape[2] + x, -1).astype(np.int32)


@njit(cache=True)
def _add(count, sx, sy, sq, at, c, u, w, v, use):
    for k in range(len(at)):
        if use[k]:
            q = at[k]
            count[q] += c[k]
            sx[q] += c[k] * u[k]
            sy[q] += c[k] * w[k]
            sq[q] += c[k] * (v[k] + np.float64(u[k]) ** 2 + np.float64(w[k]) ** 2)


def _share_out(count, *sums):
    """Near the axis an entry is narrower than a voxel and most of them stay empty: there every entry also counts what its neighbours have, two
    voxels in all. ``sums``: the last one is that of the squares of the distance to the axis."""
    if not count.any():
        return
    k = int(round(2 / (DA * np.sqrt(sums[-1].sum() / count.sum()))))
    if k > 1:
        k |= 1
        for q in (count, *sums):
            q[:] = np.round(nd.uniform_filter1d(q.astype(np.float64), k, axis=1, mode="constant") * k, 3)


def local_plane(tables, w, sigma, least=1.0):
    """For every one of ``tables``: the value of each entry on the best plane through its neighbours (weights ``w``, the same for all the tables,
    in a Gaussian window; ``sigma``: entries, or one for heights and one for angles)."""
    g = []
    for s in (sigma if isinstance(sigma, tuple) else (sigma, sigma)):
        k = np.arange(-int(3 * s + 1), int(3 * s + 1) + 1)
        g.append([np.exp(-0.5 * (k / s) ** 2) * (k / s) ** p for p in range(3)])

    def f(q, *powers):  # sums over the window, with these powers of the distance in height and in angle
        rows = {a: nd.correlate1d(q, g[0][a], 0, mode="constant") for a in {a for a, _ in powers}}
        return [nd.correlate1d(rows[a], g[1][b], 1, mode="constant") for a, b in powers]
    W = w.astype(np.float64)
    n, a, b, aa, ab, bb = f(W, (0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
    ok = n > least
    n, a, b, aa, ab, bb = (q[ok] for q in (n, a, b, aa, ab, bb))
    aa, bb = aa + 1e-3 * n, bb + 1e-3 * n
    c0, c1, c2 = aa * bb - ab * ab, b * ab - a * bb, a * ab - b * aa  # Cramer: the first row of the inverse
    det = n * c0 + a * c1 + b * c2
    out = np.full((len(tables), *w.shape), np.nan)
    for q, o in zip(tables, out):
        t0, t1, t2 = (t[ok] for t in f(W * np.where(W > 0, q, 0), (0, 0), (1, 0), (0, 1)))
        o[ok] = (c0 * t0 + c1 * t1 + c2 * t2) / det
    return out


def _clean(X, Y, count, var):
    """The entries that fit their neighbours. ``X`` and ``Y``: the place seen from the axis."""
    wide = [np.full(count.shape, np.nan) for _ in range(2)]  # how much of the sheet an entry covers
    for q, w in ((X, wide[0]), (Y, wide[1])):
        w[:, 1:-1] = np.where((count[:, 2:] > 0) & (count[:, :-2] > 0), (q[:, 2:] - q[:, :-2]) / 2, np.nan)
    wide = np.hypot(*wide)
    usual = wide[(count > 12) & np.isfinite(wide)]
    usual = max(float(np.median(usual)), 0.02) if len(usual) else DA * 1000
    wide = np.clip(np.nan_to_num(wide, nan=usual), 0.3 * usual, 3 * usual)
    full = 3 * DZ * wide  # voxels of a complete entry: a line is about three voxels thick
    v = (count >= np.minimum(12, 0.35 * full)) & (var < 16 + wide**2 / 6)
    more = min(max(1.0, 3.0 / usual), 12.0)  # near the axis an entry covers less than a voxel: the window has to take more of them
    for sigma, tol in ((3.0, 7), (2.5, 4), (2.0, 3)):
        w = v * np.minimum(count / np.minimum(60, full), 1)
        v &= np.hypot(*(q - np.nan_to_num(p, nan=1e9) for q, p in zip((X, Y), local_plane((X, Y), w, (sigma, sigma * more))))) < tol
    l, k = nd.label(v, np.ones((3, 3)))
    if k:
        v &= np.bincount(l.ravel())[l] >= 60
    return v


@njit(cache=True, parallel=True, fastmath=True)
def _nearest(X, Y, own, ours, place, u, w, near, out):
    """Index in the table of the sheet that passes nearest to every entry (``place``: height and angle, -1 for none), if it is one of ``ours``, no line
    of its own is seen there and the next sheet is far enough; else -1."""
    nn, nz, na = X.shape
    for k in prange(len(place)):
        out[k] = -1
        if place[k] < 0:
            continue
        i, j = place[k] // na, place[k] % na
        a, b, r = 0, nn - 1, u[k] * u[k] + w[k] * w[k]
        while b - a > 1:  # every wrap is further out than the one before
            m = (a + b) // 2
            if X[m, i, j] ** 2 + Y[m, i, j] ** 2 < r:
                a = m
            else:
                b = m
        first = second = 1e12
        n = -1
        for m in range(max(a - 1, 0), min(b + 2, nn)):
            d = np.sqrt((X[m, i, j] - u[k]) ** 2 + (Y[m, i, j] - w[k]) ** 2)
            if d < first:
                first, second, n = d, first, m
            elif d < second:
                second = d
        if ours[n] and not own[n, i, j] and first < near * (first + second):
            out[k] = (n * nz + i) * na + j


@njit(cache=True, fastmath=True)
def _add_row(s, k, c, R, i):
    up, down, left, here, right = R[i - 1, 1:-1], R[i + 1, 1:-1], R[i, :-2], R[i, 1:-1], R[i, 2:]
    for j in range(len(s)):
        s[j] += k * (up[j] + down[j] + left[j] + right[j]) + c * here[j]


@njit(cache=True, fastmath=True)
def _move_row(r, s, w, free, turn):
    for j in range(len(s)):
        r[j] += np.float32(free[j]) * turn[j] * (w * s[j] - np.float32(1.6) * r[j])


@njit(cache=True, parallel=True, fastmath=True)
def _relax(R, free, sweeps):
    nn, nz, na = R.shape
    one, few = np.float32(1), np.float32(0.01)
    turn = (np.arange(na) % 2).astype(np.float32)  # every other place
    for it in range(2 * sweeps):
        for n in prange(nn):  # the frame repeats what is next to it
            R[n, 0], R[n, nz - 1] = R[n, 1], R[n, nz - 2]
            R[n, :, 0], R[n, :, na - 1] = R[n, :, 1], R[n, :, na - 2]
        for i in prange(1, nz - 1):
            s = np.empty(na - 2, np.float32)
            for n in range(nn):
                near = np.float32((n > 0) + (n < nn - 1))
                even = few if 0 < n < nn - 1 else np.float32(0)
                s[:] = 0
                _add_row(s, near + 5 * few, 0 * one, R[n], i)
                if n > 0:
                    _add_row(s, -one, 4 * one + even, R[n - 1], i)
                if n < nn - 1:
                    _add_row(s, -one, 4 * one + even, R[n + 1], i)
                w = np.float32(1.6) / (4 * (near + 5 * few) + 2 * even)
                k = (i + n + it) % 2
                _move_row(R[n, i, 1:-1], s, w, free[n, i, 1:-1], turn[k:k + na - 2])


def _fill(R, V, sweeps):
    """Unseen entries: same shape as the wraps next to them, joined to what is seen (red-black over-relaxation)."""
    q = np.pad(R.astype(np.float32), ((0, 0), (1, 1), (1, 1)), mode="edge")
    _relax(q, np.pad(~V, ((0, 0), (1, 1), (1, 1))), sweeps)
    return q[:, 1:-1, 1:-1]


def _first_guess(R, V, step, reach):
    """Unseen entries start evenly spaced between the nearest seen wraps inside and outside (``step``: from one wrap to the next, where only
    one side is seen). Where no wrap at all is seen, they start from the nearest place that has some, up to ``reach`` entries away; further
    than that nothing is filled (second result: False)."""
    nn = len(R)
    n, r, some = np.arange(nn, dtype=np.int32)[:, None, None], np.empty_like(R), V.any(0)
    for k in range(0, R.shape[1], 64):  # a few heights at a time: the whole table six times over would not fit
        s = np.s_[:, k:k + 64]
        a = np.maximum.accumulate(np.where(V[s], n, -1), 0)
        b = np.minimum.accumulate(np.where(V[s], n, nn)[::-1], 0)[::-1]
        ra, rb = np.take_along_axis(R[s], np.maximum(a, 0), 0), np.take_along_axis(R[s], np.minimum(b, nn - 1), 0)
        t = (n - a) / np.maximum(b - a, 1)
        q = np.where((a >= 0) & (b < nn), ra + (rb - ra) * t, np.where(a >= 0, ra + step[s[1:]] * (n - a), rb - step[s[1:]] * (b - n)))
        r[s] = np.where(V[s], R[s], q)
    if some.all():
        return r, some
    d, (i, j) = nd.distance_transform_edt(~some, return_indices=True)
    for k in range(nn):
        q = r[k][i, j]
        r[k] = np.where(some, q, nd.gaussian_filter(q, 6))
    return r, d <= reach


def _table(groups, shape, processes):
    """x and y seen from the axis over the whole table, how many voxels each entry has, and which of them fit their neighbours. ``groups``: entries, and which of them to use."""
    count, sx, sy, sq = (np.zeros(int(np.prod(shape)), t) for t in (np.int32, np.float32, np.float32, np.float64))
    for at, c, u, w, v, use in groups:
        _add(count, sx, sy, sq, at, c, u, w, v, use)
    for q in zip(*(q.reshape(shape) for q in (count, sx, sy, sq))):
        _share_out(*q)
    with np.errstate(all="ignore"):
        R = [q / count.astype(np.float32) for q in (sx, sy)]
        var = np.maximum(sq / count - R[0].astype(np.float64) ** 2 - R[1].astype(np.float64) ** 2, 0).astype(np.float32).reshape(shape)
    for q in R:
        q[count == 0] = 0
    del sx, sy, sq
    R, count = [q.reshape(shape) for q in R], count.reshape(shape)
    with ThreadPoolExecutor(processes) as ex:
        V = np.stack(list(ex.map(_clean, *R, count, var)))
    return R, V


def _surfaces(at, c, u, w, v, shape, processes=6, reach=80, sweeps=(100, 400), log=print, stray=None, follow=None, again=(150, 150), pull=None):
    """Where every wrap passes, from the entries of its lines: x and y seen from the axis over the whole table, which entries are seen, and
    which places of a wrap can be used. Every round after the first leaves out the lines that are far from the sheet of their number.
    ``follow(R, V, usable)``: moves what was filled in, along the direction of the layers. Then come the rounds of ``again``: a sheet takes, where none of its
    lines is seen, the line that passes next to it, also one without a number (``stray``: place in one wrap, or -1, voxels, x, y, variance) or with one that does not fit.
    ``pull(R, V, usable)``, at the end: draws what was filled in to the scraps of its lines."""
    use = np.ones(len(at), bool)
    for k, n in enumerate(sweeps):
        R, V = _table([(at, c, u, w, v, use)], shape, processes)
        # from one wrap to the next one out, around every place
        both = V[1:] & V[:-1]
        near = nd.gaussian_filter(both.sum(0).astype(np.float64), 12) + 1e-9
        step = [nd.gaussian_filter(np.where(both, q[1:] - q[:-1], 0).sum(0), 12) / near for q in R]
        pitch = float(np.median(np.hypot(*(q[1:] - q[:-1] for q in R))[both])) if both.any() else 14.0
        for j in range(2):
            R[j], usable = _first_guess(R[j], V, step[j], reach)
            R[j] = _fill(R[j], V, n)
        if k + 1 < len(sweeps):
            use = np.hypot(*(q.ravel()[at] - p for q, p in zip(R, (u, w)))) < 0.45 * pitch
            log(f"  {1 - np.average(use, weights=c):.0%} of the lines are far from the sheet of their number")
    if follow:
        follow(R, V, usable)
    if stray is not None:
        one, own, ours = shape[1] * shape[2], V, V.any((1, 2))
        use = np.hypot(*(q.ravel()[at] - p for q, p in zip(R, (u, w)))) < 0.45 * pitch
        for n in again:
            groups, more = [(at, c, u, w, v, use)], 0
            for q in ((np.where(use, -1, at % one).astype(np.int32), c, u, w, v), stray):
                new = np.empty(len(q[0]), at.dtype)
                _nearest(*R, own, ours, q[0], q[2], q[3], NEAR, new)
                k = np.flatnonzero(new >= 0)
                groups.append((new[k], *(p[k] for p in q[1:]), np.ones(len(k), bool)))
                more += int(q[1][k].sum(dtype=np.int64))
            old, before = R, V.mean()
            R, V = _table(groups, shape, processes)
            for j in range(2):
                R[j] = _fill(np.where(V, R[j], old[j]), V, n)
            log(f"  {more / max(int(c.sum(dtype=np.int64)), 1):.1%} more lines for the gaps, by their place: {before:.1%} of the table seen before, {V.mean():.1%} now")
            del old, groups
            if follow:
                follow(R, V, usable)
    if pull:
        pull(R, V, usable)
    return R, V, usable, pitch


def _across(x, y, z, usable, tree, normal, threads=6):
    """Where a sheet (``x``, ``y``: height x angle, at the heights ``z``) goes through the lines of others instead of along its own, or where there are none. No papyrus does that:
    its sheet has ended there, or is broken, and what was filled in only joins it to where it goes on."""
    wide = np.hypot(np.diff(x, axis=1), np.diff(y, axis=1))[usable[:, 1:] & usable[:, :-1]]
    out = np.zeros(usable.shape, bool)
    if not len(wide) or not tree.n:
        return out
    wide = max(float(np.median(wide)), 0.3)
    rows, cols, soft = 4, int(np.clip(round(4 * DZ / wide), 1, 60)), (10 / DZ, min(10 / wide, 40.0))  # one place every 20 voxels; the direction of the sheet is taken over 10
    w = nd.gaussian_filter(usable.astype(np.float32), soft) + 1e-6
    x, y = (nd.gaussian_filter(np.where(usable, q, 0).astype(np.float32), soft) / w for q in (x, y))
    dx, dy = (np.stack(np.gradient(q)) for q in (x, y))  # down (a step of DZ in z) and along
    n = np.stack([dy[0] * dx[1] - dx[0] * dy[1], -DZ * dx[1], DZ * dy[1]], -1)[rows // 2::rows, cols // 2::cols]  # z, y, x
    P = np.stack([np.broadcast_to(z[:, None], x.shape), y, x], -1)[rows // 2::rows, cols // 2::cols]
    ok = usable[rows // 2::rows, cols // 2::cols] & (np.linalg.norm(n, axis=-1) > 1e-6)
    P, n = P[ok], n[ok] / np.linalg.norm(n[ok], axis=1)[:, None]
    count = np.zeros((2, len(P)), np.float32)
    d, i = tree.query(P, k=6, distance_upper_bound=AIR, workers=threads)
    for k in range(6):
        s = np.flatnonzero(d[:, k] < 16)
        N = normal[i[s, k]]
        touch, cosine = np.abs(((P[s] - tree.data[i[s, k]]) * N).sum(1)) < TOUCH, np.abs((n[s] * N).sum(1))
        count[0, s] += touch & (cosine > ALONG)
        count[1, s] += touch & (cosine < ACROSS)
    along, across = np.zeros((2, *ok.shape), np.float32)
    along[ok], across[ok] = count
    along, across, some = (nd.gaussian_filter(q, (AROUND / (rows * DZ), AROUND / (cols * wide))) for q in (along, across, ok.astype(np.float32)))
    part = np.where(along + across > 0.15 * some, across / np.maximum(along + across, 1e-6), 0)
    air = np.zeros(ok.shape, np.float32)
    air[ok] = ~np.isfinite(d[:, 0])
    i, j = (np.clip((np.arange(n) - q // 2) / q, 0, m - 1) for n, q, m in zip(out.shape, (rows, cols), part.shape))
    at = np.meshgrid(i, j, indexing="ij")
    return ((nd.map_coordinates(part, at, order=1, output=np.float32) > CUT) | (nd.map_coordinates(air, at, order=1, output=np.float32) > 0.5)) & usable


def _triangles(shape, use):
    q = np.arange(shape[0] * shape[1]).reshape(shape)
    a, b, c, d = (k.ravel() for k in (q[:-1, :-1], q[:-1, 1:], q[1:, :-1], q[1:, 1:]))
    T = np.concatenate([np.stack([a, b, d], 1), np.stack([a, d, c], 1)])
    return T[use.ravel()[T].all(1)]


def _in_one(use):
    """The largest part of a piece that hangs together: an island in one of its holes has no place on the plane."""
    T, n = _triangles(use.shape, use), use.size
    part = connected_components(coo_matrix((np.ones(2 * len(T), bool), (T[:, :2].T.ravel(), T[:, 1:].T.ravel())), shape=(n, n)), directed=False)[1]
    out = np.zeros(n, bool)
    out[T[part[T[:, 0]] == np.bincount(part[T[:, 0]]).argmax()]] = True
    return out.reshape(use.shape)


def flatten(X, use, rounds=40):
    """As-rigid-as-possible flattening of a grid of points: complex uv in voxels, and the 1/50/99 % length ratios."""
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu
    f, c = X.shape[:2]
    T = _triangles((f, c), use)
    P = X.reshape(-1, 3).astype(np.float64)
    e1, e2 = P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]
    l1 = np.linalg.norm(e1, axis=1) + 1e-9
    x2 = (e2 * e1).sum(1) / l1
    y2 = np.sqrt(np.maximum((e2**2).sum(1) - x2**2, 1e-9))
    z = np.stack([np.zeros(len(T), complex), l1 + 0j, x2 + 1j * y2], 1)
    I, J, H, W = [], [], [], []
    for k in range(3):
        i, j, o = k, (k + 1) % 3, (k + 2) % 3
        p, r = z[:, i] - z[:, o], z[:, j] - z[:, o]
        cot = (p.conj() * r).real / np.maximum(np.abs((p.conj() * r).imag), 1e-6)
        I.append(T[:, i]); J.append(T[:, j]); H.append(z[:, i] - z[:, j]); W.append(np.clip(cot, 0.05, 20) / 2)
    I, J, H, W = (np.stack(k, 1) for k in (I, J, H, W))
    n = f * c
    i, j, w = I.ravel(), J.ravel(), W.ravel()
    L = csc_matrix((np.concatenate([-w, -w, w, w]), (np.concatenate([i, j, i, j]), np.concatenate([j, i, i, j]))), shape=(n, n))
    used = np.zeros(n, bool)
    used[T.ravel()] = True
    centre = np.flatnonzero(used)[used.sum() // 2]
    L = L + csc_matrix((np.where(used, 0, 1.0) + (np.arange(n) == centre), (np.arange(n), np.arange(n))), shape=(n, n))
    lu = splu(L)
    du, dv = np.linalg.norm(np.diff(X, axis=1), axis=2), np.linalg.norm(np.diff(X, axis=0), axis=2)
    u = np.concatenate([np.zeros((f, 1)), np.cumsum(du, 1)], 1)
    v = np.concatenate([np.zeros((1, c)), np.cumsum(dv, 0)], 0)
    U = ((u - u[:, c // 2:c // 2 + 1]) + 1j * (v - v[f // 2:f // 2 + 1])).ravel()
    U[~used] = 0
    for k in range(rounds):
        E = U[I] - U[J]
        r = (W * H.conj() * E).sum(1)
        r /= np.abs(r) + 1e-12
        t = (W * r[:, None] * H).ravel()
        B = np.bincount(i, t.real, n) - np.bincount(j, t.real, n) + 1j * (np.bincount(i, t.imag, n) - np.bincount(j, t.imag, n))
        N = lu.solve(B.real) + 1j * lu.solve(B.imag)
        moved = np.abs(N - N[used].mean() - U + U[used].mean())[used].max()
        U = N
        if moved < 0.05:
            break
    stretch = np.abs(U[I] - U[J]) / np.maximum(np.abs(H), 1e-6)
    zz = P[used, 2] - P[used, 2].mean()  # turn it so that z is vertical
    U -= U[used].mean()
    M = np.linalg.lstsq(np.stack([U[used].real, U[used].imag], 1), zz, rcond=None)[0]
    return (U * np.exp(-1j * (np.arctan2(M[1], M[0]) - np.pi / 2))).reshape(f, c), np.percentile(stretch, [1, 50, 99])


@njit(cache=True)
def _raster(p, T, X, H, W):
    """Interpolate vertex values X on the integer nodes of a grid, triangle by triangle."""
    r = np.full((H, W, X.shape[1]), np.nan)
    for t in range(len(T)):
        a, b, c = T[t]
        x0, y0, x1, y1, x2, y2 = p[a, 0], p[a, 1], p[b, 0], p[b, 1], p[c, 0], p[c, 1]
        D = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
        if D <= 1e-6:  # flipped
            continue
        for i in range(max(0, int(np.ceil(min(y0, y1, y2) - 1e-6))), min(H - 1, int(np.floor(max(y0, y1, y2) + 1e-6))) + 1):
            for j in range(max(0, int(np.ceil(min(x0, x1, x2) - 1e-6))), min(W - 1, int(np.floor(max(x0, x1, x2) + 1e-6))) + 1):
                u = ((x1 - j) * (y2 - i) - (y1 - i) * (x2 - j)) / D
                v = ((x2 - j) * (y0 - i) - (y2 - i) * (x0 - j)) / D
                w = 1 - u - v
                if u >= -1e-6 and v >= -1e-6 and w >= -1e-6:
                    for k in range(X.shape[1]):
                        r[i, j, k] = u * X[a, k] + v * X[b, k] + w * X[c, k]
    return r


def _finer(U, use, rows, cols):
    """The flat coordinates at every entry of a table, from those of one entry every ``rows`` and ``cols``: linear on each of the triangles, nan outside."""
    U = np.where(use, U, np.nan)
    i, j = np.arange((U.shape[0] - 1) * rows + 1), np.arange((U.shape[1] - 1) * cols + 1)
    a, b = np.minimum(i // rows, U.shape[0] - 2)[:, None], np.minimum(j // cols, U.shape[1] - 2)[None]
    s, t = i[:, None] / rows - a, j[None] / cols - b
    first, right, down, last = U[a, b], U[a, b + 1], U[a + 1, b], U[a + 1, b + 1]
    return np.where(t >= s, first + t * (right - first) + s * (last - right), first + s * (down - first) + t * (last - down))


def _grid(X, U, extra, use, step):
    """The sheet with one point every ``step`` voxels, recto towards the axis: rows go down in z, columns towards smaller angles. And what each of ``extra`` is there."""
    T = _triangles(U.shape, use)
    p = np.stack([-U.real.ravel(), -U.imag.ravel()], 1) / step
    used = np.unique(T)
    p -= np.floor(p[used].min(0))
    W, H = (np.ceil(p[used].max(0)) + 1).astype(int)
    r = _raster(p, T, np.concatenate([X.reshape(-1, 3), *(q.reshape(-1, 1) for q in extra)], 1).astype(np.float64), H, W)
    return r[..., :3].astype(np.float32), *np.moveaxis(r[..., 3:], -1, 0)


def _turns(G, along, wrap, sense, zc, ex, ey):
    """The winding coordinate of every point: its wrap plus the turn made since the angle 0, so that it goes on evenly from one wrap to the next."""
    a = np.arctan2(G[..., 0] - np.interp(G[..., 2], zc, ex), np.interp(G[..., 2], zc, ey) - G[..., 1]) / (2 * np.pi)
    return (wrap + sense * (a + np.round(along / (2 * np.pi) - a))).astype(np.float32)


def _sheet(job):
    """One wrap, from its table to the disk."""
    out, name, wrap, R, seen, usable, ex, ey, zc, step, support, least, sense, along, scale, *more = job
    X = np.stack([ex[:, None] + R[0], ey[:, None] + R[1], np.repeat(zc[:, None], seen.shape[1], 1)], -1)
    keep = nd.uniform_filter(seen.astype(np.float32), 61, mode="constant") > support
    keep = nd.binary_opening(np.pad(keep & usable, 12), np.ones((21, 21)))[12:-12, 12:-12]
    l, k = nd.label(keep)
    n = np.bincount(l.ravel())
    n[0] = 0
    done = []
    for i, q in enumerate(q for q in np.argsort(-n)[:len(PIECES)] if n[q] >= least):
        piece = nd.binary_fill_holes(l == q) & usable
        fi, co = np.flatnonzero(piece.any(1)), np.flatnonzero(piece.any(0))
        wide = np.median(np.linalg.norm(np.diff(X, axis=1), axis=2)[piece[:, 1:]])
        every = 2, int(np.clip(round(2 * DZ / wide), 1, 60))
        w = (slice(fi[0], fi[-1] + 1, every[0]), slice(co[0], co[-1] + 1, every[1]))  # flattened with about one point every 2 * DZ voxels, and written from all of them
        use = _in_one(piece[w])
        U, stretch = flatten(X[w], use)
        U = _finer(U, use, *every)
        w = tuple(slice(q[0], q[0] + n) for q, n in zip((fi, co), U.shape))
        G, v, a = _grid(X[w], U, (nd.uniform_filter(seen.astype(np.float32), 3)[w], np.broadcast_to(along, seen.shape)[w]), piece[w] & np.isfinite(U), step)
        ok, v = np.isfinite(G[..., 0]), np.nan_to_num(v)
        full = f"{name}{PIECES[i].strip()}"
        tifxyz.write(Path(out) / full, tifxyz.scaled(G, scale), step * scale, wrap=int(wrap), seen=round(float(v[ok].mean()), 3), stretch=[round(float(c), 4) for c in stretch],
                     sense=int(sense), mesh_scale=scale, mesh_offset=(scale - 1) / 2, **(more[0] if more else {}))
        np.savez_compressed(Path(out) / full / "seen.npz", seen=(v * 255).astype(np.uint8))
        tifxyz.put(Path(out) / full / "turn.tif", _turns(G, a, wrap, sense, zc, ex, ey))
        tifxyz.put(Path(out) / full / "along.tif", wrap + sense * a / (2 * np.pi))  # the same with the angle along the wrap, which goes on evenly where a sheet turns back
        done.append(f"  {full}: {G.shape[0]} x {G.shape[1]} points, {ok.sum() * step * step / 1e6:.1f} Mvoxel, {v[ok].mean():.0%} on the prediction, stretch {np.round(stretch, 3).tolist()}")
    return "\n".join(done) or f"  {name}: hardly seen, skipped"


def _memory():
    """How much memory this computer has, in GB; no limit where it does not say (Windows)."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30
    except (AttributeError, ValueError, OSError):
        return np.inf


def build(wraps, out, which=None, z=None, angle=(-180.0, 180.0), step=5, least_confidence=0.5, processes=6, at_once=3, support=None, prefix="w", offset=0, mesh_scale=1.0, log=print,
          turns=None, scan=None):
    """Write one tifxyz surface per wrap number in ``which`` (default: all). ``angle``: degrees along the wrap (see ``frame``). ``support``:
    a place is written when this part of what is around it (about 300 voxels in height and 14 degrees along the wrap) is seen; default: 0.3,
    and 0.1 when the gaps follow the direction of the layers. ``offset`` is added to the number in the folder name.
    ``mesh_scale``: the coordinates are written in the voxels of a level of the scan that is so many times finer. ``turns``: a folder for the answers of a second network, asked in the gaps (``passes.py``); it looks at the
    ``scan`` (default: the published one that the surface prediction was made on)."""
    t0 = time.time()
    if turns:
        scan = scan_for(wraps.path, scan)
    if wraps.flat:
        wraps = copy(wraps)
        wraps.axis = nearer(wraps)
    lo, hi = wraps.box
    zr = z or (int(lo[0]), int(hi[0]))
    ok = wraps.main & (wraps.confidence >= least_confidence)
    K, num = wraps.K[ok], wraps.wrap[ok].astype(np.int64)
    which = sorted(which) if which else list(range(int(num.min()), int(num.max()) + 1))
    n0, n1 = min(which) - 3, max(which) + 4  # three more on each side guide the filling
    iz0, iz1 = int(zr[0] / DZ), int(zr[1] / DZ) + 1
    ia0, ia1 = (int(np.clip(round(np.radians(q) / DA), -(NA // 2), NA // 2)) for q in angle)
    ia1 += 1
    shape = (n1 - n0, iz1 - iz0, ia1 - ia0)
    need, have = max(1.0, np.prod(shape) * 1.3e-7), _memory()  # PHerc. 332, all of it: 210 million places, 22 GB
    log(f"  a table of {shape[0]} wraps x {shape[1]} heights x {shape[2]} angles: it takes up to {need:.0f} GB of memory")
    if need > have:
        raise SystemExit(f"this computer has {have:.0f} GB: take the sheets out in parts, with --z, {max(int((zr[1] - zr[0]) * have / need) // BLOCK, 1) * BLOCK} slices at a time")
    frame = follow(wraps, *zr, threads=processes, log=log)
    blocks = [tuple(int(v) for v in o) for o in np.unique(cell_of(K) * CELL // BLOCK * BLOCK, axis=0) if o[0] + BLOCK > zr[0] and o[0] < zr[1]]
    parts, stray = ([[] for _ in range(5)] for _ in range(2))  # place in the table, voxels, x, y, variance

    def collect(it):
        for d in it:
            if d is not None:
                i = np.minimum(np.searchsorted(K, d[0]), len(K) - 1)
                n = np.where(K[i] == d[0], num[i], -99999)[d[1]]
                at = _places(n, d[2], d[3], shape, (n0, iz0, ia0), wraps.sense)
                one = np.where(n == -99999, _place(d[2], d[3], shape, (n0, iz0, ia0)), -1)
                for into, at in ((parts, at), (stray, one)):
                    s = at >= 0
                    for q, new in zip(into, (at, *d[4:])):
                        q.append(new[s])
    if processes <= 1 or not wraps.path:
        region._worker.update(volume=wraps.volume, frame=frame, threshold=wraps.threshold)
        collect(map(_entries, blocks))
    else:
        with ProcessPoolExecutor(processes, initializer=_start, initargs=(wraps.path, wraps.threshold, frame)) as ex:
            collect(ex.map(_entries, blocks, chunksize=2))
    if not any(len(q) for q in parts[0]):
        raise SystemExit("there are no lines of these wraps in this part of the scroll")
    for p in (parts, stray):
        for k in range(5):
            p[k] = np.concatenate(p[k])
    log(f"  the lines are read, {time.time() - t0:.0f} s")
    zc = (np.arange(iz0, iz1) + 0.5) * DZ
    maps = Directions(wraps.directions, level_of(wraps.path)) if wraps.directions else None
    follow_ = (lambda R, V, usable: gaps.fill(R, V, usable, wraps, zc, maps, shape[2] == NA, log)) if maps else None
    along = (np.arange(ia0, ia1) + 0.5) * DA

    def pull(R, V, usable):
        lines = [parts[:4]]
        if turns:
            *more, wrong = passes.ask(R, V, usable, wraps, n0, zc, along, scan, turns, log=log, field=frame.field)
            np.put(V, wrong, False)
            lines.append(more)
        gaps.pull(R, V, usable, *lines, sense=wraps.sense if shape[2] == NA else 0, log=log)
    R, V, usable, pitch = _surfaces(*parts, shape, processes, 160 if maps else 80, log=log, stray=stray if AGAIN else None, follow=follow_, again=AGAIN, pull=pull)
    del parts, stray
    log(f"  {V.mean():.0%} of the table seen, {pitch:.1f} voxels from wrap to wrap; gaps filled, {time.time() - t0:.0f} s")
    if support is None:
        support = 0.1 if wraps.directions else 0.3
    ex_, ey_ = wraps.axis(zc)
    os.makedirs(out, exist_ok=True)
    near = (wraps.size > 0) & (wraps.centre[:, 0] > zr[0] - 40) & (wraps.centre[:, 0] < zr[1] + 40)
    tree, normal = cKDTree(wraps.centre[near].astype(np.float64)), wraps.normal[near]
    jobs, ends = [], []
    for v in which:
        x, y, seen = (q[v - n0] for q in (*R, V))
        if seen.sum() > 5000:
            cut = _across(x + ex_[:, None], y + ey_[:, None], zc, usable, tree, normal, processes)
            ends.append((cut & ~seen).sum() / max((usable & ~seen).sum(), 1))
            jobs.append((str(out), f"{prefix}{v + offset:03d}", v + offset, (x.copy(), y.copy()), seen & ~cut, usable & ~cut, ex_, ey_, zc, step, support, 5000, wraps.sense, along, mesh_scale,
                         dict(prediction=str(wraps.path or ""), **({"flat": True} if wraps.flat else {}))))
    del tree, normal
    log(f"  {np.mean(ends) if ends else 0:.0%} of what was filled in is left out again: it went through the lines of other sheets, or where there are none, {time.time() - t0:.0f} s")
    del R, V
    if at_once <= 1:
        for j in jobs:
            log(f"{_sheet(j)}; {time.time() - t0:.0f} s")
    else:
        with ProcessPoolExecutor(at_once, max_tasks_per_child=1) as ex:
            for m in ex.map(_sheet, jobs):
                log(f"{m}; {time.time() - t0:.0f} s")
    old = sorted(q.parent.name for q in Path(out).glob("*/meta.json") if q.stat().st_mtime < t0 - 1)
    if old:
        log(f"  still in {out} from an earlier run, and not written again: {', '.join(old[:8])}{f' and {len(old) - 8} more' if len(old) > 8 else ''}. ``picture`` takes all that are in a folder: delete what you do not want")
    return [Path(out) / j[1] for j in jobs if (Path(out) / j[1] / "meta.json").exists()]
