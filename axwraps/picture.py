"""The scroll unrolled: its sheets side by side, as one long strip of papyrus, in one picture.

Every sheet was flattened when it was written, so on its own grid nothing is stretched. Where the turn of one ends, at the +-180 degree line, the next one goes on: the same
line of the papyrus is the edge of both. So the grids are put next to each other as they are, each moved to where its edge meets that of its neighbours, from the outer end of
the scroll to its core; a piece that touches no other goes where its winding says. Then the scan is read along all of them.

The strip is seen from the axis, which is where the text is, with the outer end to the left: there a scroll begins. Which way the scroll is wound says if that is with the
heights going down or up."""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import cv2
import numpy as np
import tifffile
from numba import njit, prange
from scipy import ndimage as nd

from . import tifxyz
from .other import place
from .surface import scan_for
from .volume import Volume, open_volume

BINS = 90        # parts of a turn in which the length of the sheets is measured
EDGE = 0.03      # the edge of a sheet: this last part of its turn
BAND = 16.0      # voxels of height in which two edges are compared,
TALL = 128.0     # and in which two sheets are, to level them
LOOSE = 1e-3     # what the winding counts for the place of a sheet, against the edges
HOLE = 50.0      # a gap up to so many voxels wide is filled in, when there is a sheet on both sides
DEEP = 2         # voxels to each side of the sheet that count for the brightness
AT_ONCE = 1.5e9  # voxels of the scan in memory
WIDE = 4         # the scan is read at the level where a pixel is still so many voxels wide: every level has an eighth of the voxels of the one before
DARKER = 3.0     # air is darker than the papyrus by so many times what its brightness varies
SPECK = 150      # pixels
AWAY = 1000.0    # voxels
TOP, EDGES, GAP, FOOT = 60, 40, 44, 50  # the margins of the picture, in pixels: above, to the sides, between two rows and below
LIGHT, DARK, PAPER, INK = (238, 206, 156), (112, 74, 42), (250, 249, 246), (90, 80, 72)  # red, green, blue


def _cells(g, t, wrap, step, sense, z0, tall):
    """The mean place on the grid (x, y) and the mean height, downwards, of a sheet in every cell of ``BINS`` parts of its turn and ``tall`` parts of the height; and how many points it has there."""
    i, j = np.nonzero(np.isfinite(t))
    a = np.floor((t[i, j] - wrap + 0.5) * BINS).astype(int)
    s = (a >= 0) & (a < BINS)
    i, j = i[s], j[s]
    k = a[s] * tall + ((g[i, j, 0] - z0) / TALL).astype(int)
    n = np.bincount(k, minlength=BINS * tall)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.stack([np.bincount(k, q, BINS * tall) / n for q in (j * step, i * step, -sense * g[i, j, 0].astype(float))]), n


def _level(sheets, step, sense):
    """Turn every grid by the small angle that makes the scroll go straight on, and say how high it goes.

    A scroll does not stand straight in the scan, and it is not round: along a turn the heights go up and down. But they do so in the same way in the sheets beside it, and where
    a turn ends the next one goes on at the same height. Both together say how every sheet lies, also a piece of one. Returns the sheets with the row where their grid begins, in voxels."""
    z0, z1 = (f(q(g[..., 0]) for g, _, _ in sheets) for f, q in ((min, np.nanmin), (max, np.nanmax)))
    n, tall = len(sheets), int((z1 - z0) / TALL) + 1
    now, many = zip(*(_cells(*q, step, sense, z0, tall) for q in sheets))
    now, has = list(now), [q > 3 for q in many]
    pairs = [(k, None, np.flatnonzero(has[k]), None, 1e-3) for k in range(n)]  # each one by itself: next to nothing
    for k in range(n):
        for m in range(n):
            far = sheets[k][2] - sheets[m][2]
            if 1 <= far <= 3:
                c = np.flatnonzero(has[k] & has[m])
                pairs.append((k, m, c, c, 1 / far))
            if far == 1 or far == 0 and k != m:  # where it ends, and where the next one in begins, or the same one goes on: a tear there may be up to a quarter of a turn wide
                a, b = (q.reshape(BINS, tall) for q in (has[k], has[m]))
                first, last = a.argmax(0), BINS - 1 - b[::-1].argmax(0)
                tear, h = first + far * BINS - 1 - last, np.arange(tall)
                s = a.any(0) & b.any(0) & (tear >= 0) & (tear < BINS / 4)
                pairs.append((k, m, (first * tall + h)[s], (last * tall + h)[s], 10 / (1 + tear[s])))
    pairs = [q for q in pairs if len(q[2])]
    turn, high = np.zeros(n), np.zeros(n)
    for _ in range(15):
        A, B = np.zeros((2 * n, 2 * n)), np.zeros(2 * n)
        for k, m, c, e, w in pairs:
            x, y, h = now[k][:, c]
            off, J, at = y - h + high[k], [x / 1000, np.ones(len(c))], [k, n + k]
            if m is not None:
                x, y, h = now[m][:, e]
                off, J, at = off - (y - h + high[m]), J + [-x / 1000, -np.ones(len(c))], at + [m, n + m]
            J = np.stack(J)
            v = J * (w / (1 + np.abs(off) / 10))
            A[np.ix_(at, at)] += v @ J.T
            B[at] -= v @ off
        d = np.linalg.solve(A + 1e-9 * np.eye(2 * n) * np.trace(A), B)
        for k in range(n):
            q = np.clip(d[k] / 1000, -0.3, 0.3)
            x, y, h = now[k]
            now[k], turn[k] = np.stack([x * np.cos(q) - y * np.sin(q), x * np.sin(q) + y * np.cos(q), h]), turn[k] + q
        high += d[n:]
    out = []
    for (g, t, wrap), q, y0 in zip(sheets, turn, high):
        cos, sin = np.cos(q), np.sin(q)
        i, j = np.nonzero(np.isfinite(t))
        u, v = j * cos - i * sin, j * sin + i * cos
        u, v = np.meshgrid(np.arange(np.floor(u.min()), np.ceil(u.max()) + 1), np.arange(np.floor(v.min()), np.ceil(v.max()) + 1))
        at = (u * cos + v * sin).astype(np.float32), (v * cos - u * sin).astype(np.float32)
        g, t = (cv2.remap(np.ascontiguousarray(q), *at, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=(np.nan,) * 4) for q in (g, t))
        if np.isfinite(t).any():
            out.append((np.where(np.isfinite(t)[..., None], g, np.nan), np.where(np.isfinite(g[..., 0]), t, np.nan), wrap, v[0, 0] * step + y0))
    return out


def _load(folders, scale, on, sense, wraps, z, log=print, flat=False):
    """The grids of the sheets, turned the way they are shown: the place in the scan (z, y, x) and the winding of every point, nan where there is none; and the wrap. Also how far apart the points are."""
    sheets, steps = [], set()
    for f in folders:
        if not (f / "turn.tif").exists():
            raise SystemExit(f"{f}: there is no turn.tif with the winding of every point")
        g, step = tifxyz.read(f)
        steps.add(round(step * scale, 3))
        t = np.where(np.isfinite(g[..., 0]), tifffile.imread(f / ("along.tif" if (f / "along.tif").exists() else "turn.tif")), np.nan).astype(np.float32)
        g = on(g[..., ::-1])
        if wraps:
            t[~((t >= min(wraps) - 0.5) & (t < max(wraps) + 0.5))] = np.nan
        if z:
            t[~((g[..., 0] >= z[0]) & (g[..., 0] < z[1]))] = np.nan
        ok = np.isfinite(t)
        if not ok.any():
            continue
        i, j = np.flatnonzero(ok.any(1)), np.flatnonzero(ok.any(0))
        w = slice(i[0], i[-1] + 1), slice(j[0], j[-1] + 1)
        g, t = np.where(ok[w][..., None], g[w], np.nan), t[w]
        if sense < 0:
            g, t = g[::-1, ::-1], t[::-1, ::-1]
        sheets.append((g, t, round(float(np.nanmedian(t)))))
    if not sheets:
        raise SystemExit("there are no sheets here")
    if len(steps) > 1:
        raise SystemExit(f"the points of these sheets are not all equally far apart: {sorted(steps)} voxels")
    step = steps.pop()
    return _crooked(_level(sheets, step, sense), step, sense, log, flat), step


def _crooked(sheets, step, sense, log=print, flat=False):
    """Leave out what cannot be laid beside the others. At the very core the axis runs through the sheets, and what is cut out there can be a ribbon that goes askew over its grid: much longer
    than its winding says, or, turned upright, far above or below the sheets beside it."""
    (turn, far), wraps = _length(sheets, step, flat), np.array([q[2] for q in sheets])
    high = np.array([np.nanmedian(np.where(np.isfinite(t), np.arange(len(t))[:, None] * step + y0 + sense * g[..., 0], np.nan)) for g, t, _, y0 in sheets])
    out = []
    for q, at in zip(sheets, high):
        t, wrap = q[1:3]
        long, says = t.shape[1] * step, float(np.ptp(np.interp((np.nanmin(t), np.nanmax(t)), turn, far)))
        away = abs(at - np.median(high[np.abs(wraps - wrap) <= 3]))
        if long > 2 * says + 100:
            log(f"  a piece of wrap {wrap} is left out: it takes {long:.0f} voxels along the strip, and {says:.0f} are what it has of its turn")
        elif away > AWAY:
            log(f"  a piece of wrap {wrap} is left out: it would lie {away:.0f} voxels above or below the sheets beside it")
        else:
            out.append(q)
    return out


def _missing(wide, some, most=8):
    """How wide a part of a turn is (wraps x parts) where a wrap has no sheet, because it is broken there: as wide as the same part of the nearest wrap that has it, which goes round
    the same corner, and as much more or less as the two differ in the parts around."""
    out, left = wide.copy(), ~some
    near = lambda q: nd.gaussian_filter1d(q.astype(np.float64), 5, axis=1, mode="wrap")
    for far in range(1, most + 1):
        for way in (1, -1):
            other, has = np.roll(wide, way * far, 0), np.roll(some, way * far, 0)
            has[:far] &= way < 0
            has[len(has) - far:] &= way > 0
            both, take = some & has, left & has
            if take.any():
                out[take] = (other * (near(wide * both) + 1e-3 * other) / (near(other * both) + 1e-3 * other))[take]
                left &= ~take
    return out


def _length(sheets, step, flat=False):
    """How far along the strip every winding is, in voxels, taken over all heights: two arrays, for ``np.interp``. The layers of a
    ``flat`` piece, which take up a part of a turn only, get all the same room: what the longest takes, and a little more."""
    half = 0.5 if flat else 0.0                                       # the angle 0 is in the middle of a layer
    first, last = np.floor(min(np.nanmin(q[1]) for q in sheets) + half) - half, np.ceil(max(np.nanmax(q[1]) for q in sheets) - half) + half
    bins = int(last - first) * BINS
    long, turns = np.zeros(bins), np.zeros(bins)
    for _, t, *_ in sheets:
        d = t[:, :-1] - t[:, 1:]
        ok = (d > 0) & (d < 0.2)
        b = ((t[:, 1:][ok] - first) * BINS).astype(int)
        long += np.bincount(b, minlength=bins)[:bins] * step
        turns += np.bincount(b, d[ok], bins)[:bins]
    some, b = turns > 1e-3 * np.median(turns[turns > 0]), np.arange(bins)
    wide = np.interp(b, b[some], long[some] / turns[some]) / BINS
    if not flat:
        wide = _missing(wide.reshape(-1, BINS), some.reshape(-1, BINS)).ravel()
    wide = nd.gaussian_filter1d(wide, 1.5, mode="nearest")
    if flat:
        wide, there = wide.reshape(-1, BINS), nd.binary_dilation(some).reshape(-1, BINS)
        own = (wide * there).sum(1)
        wide = np.where(there, wide, ((1.06 * own.max() - own) / np.maximum((~there).sum(1), 1))[:, None]).ravel()
    return first + np.arange(bins + 1) / BINS, np.r_[0, np.cumsum(wide)]


def _edges(sheet, step, z0, bins):
    """Where the two edges of a sheet are on its own grid, at every height: ``[first or last, x or y, height]``, in voxels, nan where the sheet does not get there."""
    g, t, wrap, _ = sheet
    out, (i, j) = np.full((2, 2, bins), np.nan), np.nonzero(np.isfinite(t))
    v = t[i, j]
    d = t[:, :-1] - t[:, 1:]
    for k, end in enumerate((wrap + 0.5, wrap - 0.5)):
        s = np.abs(v - end) < EDGE
        near = d[(np.abs(t[:, 1:] - end) < EDGE) & (d > 0)]
        if len(near):
            b = ((g[i[s], j[s], 0] - z0) / BAND).astype(int)
            n = np.bincount(b, minlength=bins)
            for m, q in enumerate((j[s] + (v[s] - end) / np.median(near), i[s])):
                with np.errstate(invalid="ignore"):
                    out[k, m] = np.where(n > 0, np.bincount(b, q * step, bins) / n, np.nan)
    return out


def _meet(sheets, step, sense, log=print, flat=False):
    """Where the first point of every grid goes on the strip (x, y), in voxels: the edges of neighbours meet, and the heights stay the heights of the scan as well as they can."""
    z0, z1 = (f(q(g[..., 0]) for g, *_ in sheets) for f, q in ((min, np.nanmin), (max, np.nanmax)))
    bins, (turn, far), n = int((z1 - z0) / BAND) + 1, _length(sheets, step, flat), len(sheets)
    edge = [_edges(q, step, z0, bins) for q in sheets]
    says = np.empty((n, 2))                                           # the place that the winding and the height give
    for k, (_, t, _, y0) in enumerate(sheets):
        i, j = np.nonzero(np.isfinite(t))
        says[k] = np.mean(far[-1] - np.interp(t[i, j], turn, far) - j * step), y0
    rows, off = [], []
    for a in range(n):
        for b in range(n):
            if sheets[a][2] - sheets[b][2] in (0, 1) and a != b:
                rows.append((a, b, LOOSE, *(says[a] - says[b])))
            if sheets[a][2] - sheets[b][2] == 1:
                d = edge[a][1] - edge[b][0]                           # the last edge of one and the first of the next one in
                s = np.isfinite(d).all(0)
                if s.sum() >= 3:
                    m = np.median(d[:, s], 1)
                    rows.append((a, b, float(s.sum()), *-m))
                    off.append(np.abs(d[:, s] - m[:, None]).T)
    A = np.zeros((len(rows) + n, n))
    B, W = np.zeros((len(A), 2)), np.zeros((len(A), 2))
    for k, (a, b, w, x, y) in enumerate(rows):
        A[k, a], A[k, b], B[k], W[k] = 1, -1, (x, y), w
    A[len(rows):], B[len(rows):] = np.eye(n), says                    # each one by itself: next to nothing along the strip, a little more in height
    W[len(rows):] = 1e-6, 0.05 * bins
    at = np.stack([np.linalg.lstsq(A * np.sqrt(W[:, k:k + 1]), B[:, k] * np.sqrt(W[:, k]), rcond=None)[0] for k in range(2)], 1)
    if off:
        off = np.concatenate(off)
        log(f"  the edges of neighbouring sheets meet within {np.percentile(off[:, 0], 50):.0f} voxels along the strip, {np.percentile(off[:, 0], 95):.0f} at 95% of the places; {np.percentile(off[:, 1], 95):.0f} in height")
    return at - at.min(0) * ([0, 1] if flat else 1)                   # the first layer stays in the middle of its room


def _bridge(P, node):
    """Fill the small holes of the table in a straight line, along the rows and then down."""
    for axis in (1, 0):
        q = np.moveaxis(P, axis, 1)
        ok = np.isfinite(q[..., 0])
        n = np.arange(q.shape[1])
        a = np.maximum.accumulate(np.where(ok, n, -1), 1)
        b = np.minimum.accumulate(np.where(ok, n, 10**9)[:, ::-1], 1)[:, ::-1]
        i, j = np.nonzero(~ok & (a >= 0) & (b - a <= HOLE / node + 1))
        a, b = a[i, j], b[i, j]
        u, v = q[i, a], q[i, b]
        near = np.linalg.norm(u - v, axis=1) < 1.5 * node * (b - a)  # not from one side of a tear to the other
        i, j, a, b, u, v = (w[near] for w in (i, j, a, b, u, v))
        s = ((j - a) / (b - a))[:, None].astype(np.float32)
        q[i, j] = u * (1 - s) + v * s
    return P


def table(sheets, step, sense, thin=1, log=print, flat=False):
    """All the sheets on one grid with a point every ``step * thin`` voxels, the outer end of the scroll first: the place in the scan (z, y, x) and the winding of every point, nan where there is none."""
    node, at = step * thin, _meet(sheets, step, sense, log, flat)
    at = np.round(at / node).astype(int)
    thinned = [(g[::thin, ::thin], t[::thin, ::thin]) for g, t, *_ in sheets]
    high, long = (max(p[1 - k] + t.shape[k] for p, (_, t) in zip(at, thinned)) for k in (0, 1))
    P, T = np.full((high, long, 3), np.nan, np.float32), np.full((high, long), np.nan, np.float32)
    for k in sorted(range(len(sheets)), key=lambda k: -np.isfinite(thinned[k][1]).sum()):
        (g, t), (x, y) = thinned[k], at[k]
        w = slice(y, y + t.shape[0]), slice(x, x + t.shape[1])
        new = np.isnan(T[w]) & np.isfinite(t)
        P[w][new], T[w][new] = g[new], t[new]
    i, j = np.flatnonzero(np.isfinite(T).any(1)), np.flatnonzero(np.isfinite(T).any(0))
    w = slice(i[0], i[-1] + 1), slice(0 if flat else j[0], j[-1] + 1)
    return _bridge(P[w], node), T[w], node


@njit(inline="always")
def _mix(p, q, s, t, r, c, k):
    return (p[k] * (1 - c) + q[k] * c) * (1 - r) + (s[k] * (1 - c) + t[k] * c) * r


@njit(parallel=True, cache=True)
def _heights(P, node, pixel, out):
    """The mean height of the sheet in every pixel, nan where there is none."""
    for y in prange(out.shape[0]):
        i0, i1 = int(y * pixel / node), min(int((y + 1) * pixel / node) + 1, P.shape[0] - 1)
        for x in range(out.shape[1]):
            total, n = 0.0, 0
            for i in range(i0, i1 + 1):
                for j in range(int(x * pixel / node), min(int((x + 1) * pixel / node) + 1, P.shape[1] - 1) + 1):
                    if np.isfinite(P[i, j, 0]):
                        total += P[i, j, 0]
                        n += 1
            out[y, x] = total / n if n else np.nan
    return out


@njit(parallel=True, cache=True)
def _look(V, lo, P, node, deep, pixel, ys, xs, out, some):
    """The mean brightness of the scan in the pixels ``ys``, ``xs``, and which part of each has a sheet."""
    looks = max(1, int(round(pixel / 2)))
    nz, ny, nx = V.shape
    for one in prange(len(ys)):
        y, x = ys[one], xs[one]
        total, n = 0.0, 0
        for a in range(looks):
            r = (y + (a + 0.5) / looks) * pixel / node
            i = int(r)
            r -= i
            if i + 1 >= P.shape[0]:
                continue
            for b in range(looks):
                c = (x + (b + 0.5) / looks) * pixel / node
                j = int(c)
                c -= j
                if j + 1 >= P.shape[1]:
                    continue
                p, q, s, t = P[i, j], P[i, j + 1], P[i + 1, j], P[i + 1, j + 1]
                if not (np.isfinite(p[0]) and np.isfinite(q[0]) and np.isfinite(s[0]) and np.isfinite(t[0])):
                    continue
                # where the sheet is, and the direction across it
                z, v, u = _mix(p, q, s, t, r, c, 0), _mix(p, q, s, t, r, c, 1), _mix(p, q, s, t, r, c, 2)
                e, f = (q - p) * (1 - r) + (t - s) * r, (s - p) * (1 - c) + (t - q) * c
                ez, ey, ex, fz, fy, fx = e[0], e[1], e[2], f[0], f[1], f[2]
                gz, gy, gx = ey * fx - ex * fy, ex * fz - ez * fx, ez * fy - ey * fz
                h = np.sqrt(gz * gz + gy * gy + gx * gx) + 1e-9
                for d in range(-deep, deep + 1):
                    zz, yy, xx = z + d * gz / h - lo[0], v + d * gy / h - lo[1], u + d * gx / h - lo[2]
                    k, l, m = int(zz), int(yy), int(xx)
                    if zz < 0 or yy < 0 or xx < 0 or k + 1 >= nz or l + 1 >= ny or m + 1 >= nx:
                        continue
                    zz, yy, xx = zz - k, yy - l, xx - m
                    total += (((V[k, l, m] * (1 - xx) + V[k, l, m + 1] * xx) * (1 - yy) + (V[k, l + 1, m] * (1 - xx) + V[k, l + 1, m + 1] * xx) * yy) * (1 - zz)
                              + ((V[k + 1, l, m] * (1 - xx) + V[k + 1, l, m + 1] * xx) * (1 - yy) + (V[k + 1, l + 1, m] * (1 - xx) + V[k + 1, l + 1, m + 1] * xx) * yy) * zz)
                    n += 1
        if n:
            out[y, x] = total / n
            some[y, x] = n / (looks * looks * (2 * deep + 1))


def read(P, node, volume, pixel, by=1, log=print):
    """The papyrus along the table, which has a point every ``node`` voxels: its brightness in every pixel (``pixel`` voxels wide), and which part of the pixel has a sheet.
    ``by``: how many of these voxels one voxel of ``volume`` is wide."""
    t0, shape = time.time(), tuple(int(n * node / pixel) for n in P.shape[:2])
    out, some = np.zeros(shape, np.float32), np.zeros(shape, np.float32)
    P, node, deep, pixel = (P - (by - 1) / 2) / by if by > 1 else P, node / by, DEEP // by, pixel / by
    H, edge = _heights(P, node, pixel, np.empty(shape, np.float32)), int(np.ceil(1.5 * pixel + node + deep)) + 2  # no part of a pixel is that far from its mean height
    (z0, *lo), (z1, *hi) = np.floor(np.nanmin(P, (0, 1))).astype(int), np.ceil(np.nanmax(P, (0, 1))).astype(int) + 1
    high = int(np.clip(AT_ONCE / ((hi[0] - lo[0]) * (hi[1] - lo[1])) - 2 * edge, 16, 256))  # slices at once, of all of the scroll: a turn of the strip goes all the way round it
    for n, z in enumerate(range(z0, z1, high)):
        ys, xs = np.nonzero((H >= z) & (H < z + high))
        if len(ys):
            a = np.array([z - edge, lo[0] - deep - 2, lo[1] - deep - 2])
            _look(volume.box(a, (z + high + edge, hi[0] + deep + 3, hi[1] + deep + 3)), a.astype(np.float64), P, node, deep, float(pixel), ys, xs, out, some)
        if n % 8 == 7:
            log(f"  {min((z + high - z0) / (z1 - z0), 1):.0%} of the papyrus read, {time.time() - t0:.0f} s")
    return out, some


def _open(scan, pixel):
    """The level of the pyramid of a scan where a pixel is still ``WIDE`` voxels wide, or the nearest there is; and how many voxels of ``scan`` one of its voxels is wide."""
    if not isinstance(scan, np.ndarray):
        up, _, level = str(scan).replace("\\", "/").rstrip("/").rpartition("/")
        for k in range(int(np.log2(max(pixel / WIDE, 1))) if up and level.isdigit() else 0, -1, -1):
            try:
                return Volume(f"{up}/{int(level) + k}" if k else scan, cache=None), 2**k
            except FileNotFoundError:
                if not k:
                    raise
    return open_volume(scan), 1


def _air(out, some):
    """Where the scan shows nothing but air on the sheet, in a spot at least 5 pixels wide: a hole in the papyrus, or its end. What floats in it, less than ``SPECK`` pixels, goes too."""
    s = some > 0.5
    if s.sum() < 100:
        return np.zeros(s.shape, bool)
    middle, bright = np.percentile(out[s], (50, 84))
    varies = max(bright - middle, 0.05 * middle)
    w = cv2.GaussianBlur(s.astype(np.float32), (0, 0), 1)
    dark = s & (cv2.GaussianBlur(np.where(s, out, 0).astype(np.float32), (0, 0), 1) < (middle - DARKER * varies) * w)
    spot = cv2.morphologyEx(dark.astype(np.uint8), cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5)))
    air = nd.binary_propagation(spot > 0, mask=dark)
    l, k = nd.label(s & ~air, np.ones((3, 3)))
    if k:
        small, by = np.bincount(l.ravel()) < SPECK, np.unique(l[nd.binary_dilation(air)])
        air |= np.isin(l, by[small[by] & (by > 0)])
    return air | ~s & nd.binary_dilation(air, iterations=2)  # with the rim of the sheet beside it


def paint(out, some, far=24):
    """The papyrus in browns, with the contrast made even (``far``: pixels), and nothing where there is only air."""
    some = np.where(_air(out, some), 0, some)
    s = (some > 0.5).astype(np.float32)
    blur = lambda q: cv2.GaussianBlur(q, (0, 0), far)
    n = np.maximum(blur(s), 1e-3)
    m = blur(out * s) / n
    d = np.sqrt(np.maximum(blur((out - m) ** 2 * s) / n, 1))
    f = np.clip(0.6 + (out - m) / (5.5 * d), 0, 1)[..., None]
    a = np.clip(some, 0, 1)[..., None]
    c = np.array(DARK, np.float32) * (1 - f) + np.array(LIGHT, np.float32) * f
    return (c * a + np.array(PAPER, np.float32) * (1 - a)).clip(0, 255).astype(np.uint8)


def _write(I, text, x, y, size=0.6):
    """Text centred at ``x``, or ending there when it would leave the picture."""
    (w, h), _ = cv2.getTextSize(text, cv2.FONT_HERSHEY_SIMPLEX, size, 1)
    cv2.putText(I, text, (int(np.clip(x - w / 2, 2, I.shape[1] - w - 2)), int(y)), cv2.FONT_HERSHEY_SIMPLEX, size, INK, 1, cv2.LINE_AA)


def _rows(some, node, width):
    """In how many rows of ``width`` pixels to show the strip (``some``: where the table has a sheet): as many as fit into a picture that is about as high as it is wide."""
    long, high = some.shape[1], len(some)
    first, last = np.where(some.any(0), some.argmax(0), high), np.where(some.any(0), high - some[::-1].argmax(0), 0)
    best = 1
    for rows in range(1, 200):
        pixel, at = max(long * node / rows / width, 1.0), np.arange(rows) * long // rows
        tall = np.maximum(np.maximum.reduceat(last, at) - np.minimum.reduceat(first, at), 0) * node / pixel
        if TOP + tall.sum() + rows * GAP + FOOT > 1.25 * (width + 2 * EDGES):
            break
        best = rows
        if pixel == 1:
            break
    return best


def _whole(P, T, node, room, width, rows=None):
    """A ``flat`` piece with whole layers in every row: ``P`` and ``T`` with empty places at the end, and in how many rows to show them. As few in a row as fit into a picture that is about as high as it is wide."""
    n, most = max(int(np.ceil(T.shape[1] * node / room)), 1), 1.25 * (width + 2 * EDGES) - TOP - FOOT
    side = -(-n // rows) if rows else next((m for m in range(1, n) if -(-n // m) * (len(T) * node / max(m * room / width, 1.0) + GAP) <= most), n)
    rows = -(-n // side)
    more = max(int(round(rows * side * room / node)) - T.shape[1], 0)
    return np.pad(P, ((0, 0), (0, more), (0, 0)), constant_values=np.nan), np.pad(T, ((0, 0), (0, more)), constant_values=np.nan), rows


def picture(folder, out, scan=None, scale=None, sense=None, rows=None, width=3000, wraps=None, z=None, log=print):
    """Write the picture ``out`` of the sheets in ``folder``. What it has to know about them is in the ``meta.json`` of the sheets of this program; for others: ``scan``, the level of the
    zarr volume that they lie on, ``scale``, by which their coordinates are multiplied for that, and ``sense``, 1 if the winding grows clockwise in a slice (x to the right, y down), else -1.
    Returns the place in the scan and the winding of every point of the strip (see ``table``), how many voxels wide a pixel is, and for every row of the picture which line of the
    strip is its first, and on which line of the picture that is."""
    t0 = time.time()
    path, by = place(folder)
    folders = tifxyz.find([path])
    if not folders:
        raise SystemExit(f"{path}: there are no tifxyz surfaces")
    meta = json.loads((folders[0] / "meta.json").read_text())
    if scan is None:
        if not meta.get("prediction"):
            raise SystemExit("which scan do these surfaces lie on? (--scan PATH_OR_URL)")
        scan = scan_for(meta["prediction"])
    sense = sense or meta.get("sense")
    if sense not in (1, -1):
        raise SystemExit("which way does the winding grow? (--sense 1: clockwise in a slice, -1: the other way)")
    flat = bool(meta.get("flat"))
    on = (lambda g: tifxyz.scaled(g, scale)) if scale else (lambda g: tifxyz.scaled(tifxyz.own(g, meta), by))
    sheets, step = _load(folders, scale or by / meta.get("mesh_scale", 1), on, sense, wraps, z, log, flat)
    ends = min(np.nanmin(q[1]) for q in sheets), max(np.nanmax(q[1]) for q in sheets)
    turn, far = _length(sheets, step, flat)
    long = float(np.ptp(np.interp(ends, turn, far)))
    high = max(np.nanmax(q[0][..., 0]) for q in sheets) - min(np.nanmin(q[0][..., 0]) for q in sheets)
    most = rows or max(1.0, np.sqrt(long / high))                     # no more rows than this
    P, T, node = table(sheets, step, sense, int(np.clip(long / most / width / 2 / step, 1, 4)), log, flat)
    del sheets
    if flat:
        P, T, rows = _whole(P, T, node, far[BINS], width, rows)
    rows = rows or _rows(np.isfinite(T), node, width)
    long, high = P.shape[1] * node, P.shape[0] * node
    pixel = max(long / rows / width, 1.0)
    log(f"  {len(folders)} surfaces on one table: {long:.0f} x {high:.0f} voxels, {time.time() - t0:.0f} s; {rows} rows, a pixel of the picture is {pixel:.1f} voxels")
    volume, by = _open(scan, pixel)
    I, some = read(P, node, volume, pixel, by, log)
    I, n, at = paint(I, some), int(np.ceil(I.shape[1] / rows)), []
    y = TOP
    for k in range(rows):  # every row is as high as its papyrus
        q = np.flatnonzero((some[:, k * n:(k + 1) * n] > 0).any(1))
        lo, hi = (q[0], q[-1] + 1) if len(q) else (0, 1)
        at.append((int(lo), int(hi), y))
        y += hi - lo + GAP
    F = np.full((y + FOOT, n + 2 * EDGES, 3), PAPER, np.uint8)
    for k, (lo, hi, y) in enumerate(at):
        q = I[lo:hi, k * n:(k + 1) * n]
        F[y:y + len(q), EDGES:EDGES + q.shape[1]] = q
    free, turn, there = 0, np.full(T.shape[1], np.nan), np.isfinite(T).any(0)
    turn[there] = np.nanmedian(T[:, there], 0)
    for w in range(int(np.nanmax(T)), int(np.ceil(np.nanmin(T))) - 1, -1):  # the number of every wrap above the middle of its turn, where there is room for it
        near = np.abs(turn - w)
        if not np.nanmin(near) < 0.1:
            continue
        x = np.nanargmin(near) * node / pixel
        if x >= free:
            _write(F, str(w), EDGES + x % n, at[int(x // n)][2] - 10)
            free = x + 14 * (len(str(w)) + 1)
    y = len(F) - 24
    cv2.putText(F, "the layers of the piece, one after the other" if flat else "top left: the outer end of the scroll; bottom right: its core", (EDGES, y), cv2.FONT_HERSHEY_SIMPLEX, 0.6, INK, 1, cv2.LINE_AA)
    um = re.search(r"-([\d.]+)um-.*/(\d)$", str(scan).replace("\\", "/").rstrip("/"))
    if um:
        um = float(um[1]) * 2 ** int(um[2]) * pixel
        cm = next((q for q in (10, 5, 2, 1, 0.5, 0.2, 0.1) if q * 1e4 / um < 0.2 * n), 0.1)
        w = int(cm * 1e4 / um)
        F[y - 8:y - 3, n + EDGES - w:n + EDGES] = INK
        _write(F, f"{cm:g} cm", n + EDGES - w - 40, y)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    if not cv2.imwrite(str(out), F[..., ::-1]):
        raise SystemExit(f"{out}: this picture could not be written")
    log(f"{out}: {F.shape[1]} x {F.shape[0]} pixels, {time.time() - t0:.0f} s")
    return P, T, pixel, [(lo, y) for lo, _, y in at]
