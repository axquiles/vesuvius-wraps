"""Whole sheets, one per wrap, from the wrap numbers.

Seen from the axis every point has an angle, a height and a distance to the axis. For each wrap we fill a table (height x angle) with the
distance at which its line is seen. Entries that do not fit their neighbours are dropped. Where a wrap has no line, the gap is filled with
the shape of the wraps inside and outside it, joined without a step to what is seen around the gap. Each table is then flattened with as
little distortion as possible (ARAP) and written as a tifxyz surface.

Limits: a sheet has one distance per angle and height, so tight folds and strongly crushed scrolls (sheets that run along the radius) are
only partly represented."""
from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit, prange
from scipy import ndimage as nd

from . import region, tifxyz
from .axis import Axis
from .patches import BLOCK, CELL, cell_of, key

DA, DZ = 0.004, 5.0  # table entry: angle (rad), height (voxels)


@njit(cache=True, fastmath=True)
def _collect(L, lo, ex, ey, a0, z0, nz, na):
    """For every patch of a block: the table entries it covers, voxels in each, sum of distance and of squared distance."""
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
                                ia = int((np.arctan2(dx, -dy) - a0) / DA)
                                if ia < 0 or ia >= na or iz >= nz:
                                    continue
                                k = where[iz, ia]
                                if k < first:
                                    if m >= len(out):
                                        return out[:m]
                                    k = where[iz, ia] = m
                                    m += 1
                                    out[k, 0], out[k, 1], out[k, 2] = ((a * 8 + b) * 8 + c) * 256 + l, iz, ia
                                r = np.sqrt(dx * dx + dy * dy)
                                out[k, 3] += 1
                                out[k, 4] += r
                                out[k, 5] += (r - lo[3]) ** 2
                    if not more:
                        break
    return out[:m]


def _start(path, threshold, axis):
    region._start(path, threshold, None)
    region._worker["axis"] = axis


def _entries(o):
    """Table entries of one block: patch keys, then per entry patch, height, angle, voxels, mean distance, variance."""
    w = region._worker
    L = region.labels(w["volume"], o, w["threshold"])
    if not L.any():
        return None
    ex, ey = w["axis"](o[0] + np.arange(BLOCK))
    q = np.array([np.arctan2(o[2] + dx - ex[k], -(o[1] + dy - ey[k])) for dx in range(0, 257, 64) for dy in range(0, 257, 64) for k in (0, 128, 255)])
    if np.ptp(q) > 3.5:
        q = np.array([-np.pi, np.pi])
    a0 = np.floor(q.min() / DA) * DA
    na = int(np.ceil((q.max() - a0) / DA)) + 1
    z0 = np.floor(o[0] / DZ) * DZ
    r0 = float(np.hypot(o[2] + 128 - ex[128], o[1] + 128 - ey[128]))
    s = _collect(L, np.array([*o, r0], np.float64), ex, ey, a0, z0, int(BLOCK / DZ) + 2, na)
    k = s[:, 0].astype(np.int64)
    c = k >> 8
    K, p = np.unique(key(o[0] // CELL + (c >> 6), o[1] // CELL + (c >> 3 & 7), o[2] // CELL + (c & 7), k & 255), return_inverse=True)
    r = s[:, 4].astype(np.float64) / s[:, 3]
    v = np.maximum(s[:, 5] / s[:, 3] - (r - r0) ** 2, 0)
    return K, p.astype(np.int32), s[:, 1].astype(np.int32) + int(round(z0 / DZ)), s[:, 2].astype(np.int32) + int(round(a0 / DA)), s[:, 3].astype(np.int32), r.astype(np.float32), v.astype(np.float32)


@njit(cache=True)
def _add(count, sr, srr, num, p, i, a, c, r, v, n0, i0, a0):
    for k in range(len(p)):
        n, y, x = num[p[k]] - n0, i[k] - i0, a[k] - a0
        if 0 <= n < count.shape[0] and 0 <= y < count.shape[1] and 0 <= x < count.shape[2]:
            count[n, y, x] += c[k]
            sr[n, y, x] += c[k] * r[k]
            srr[n, y, x] += c[k] * (v[k] + np.float64(r[k]) ** 2)


def local_plane(R, w, sigma, least=1.0):
    """Value of every entry on the best plane through its neighbours (Gaussian window)."""
    k = np.arange(-int(3 * sigma + 1), int(3 * sigma + 1) + 1)
    g = [np.exp(-0.5 * (k / sigma) ** 2) * k**p for p in range(3)]
    f = lambda q, a, b: nd.correlate1d(nd.correlate1d(q, g[a], 0, mode="constant"), g[b], 1, mode="constant")
    W = w.astype(np.float64)
    R0 = np.where(W > 0, R, 0)
    m = [f(W, 0, 0), f(W, 1, 0), f(W, 0, 1), f(W, 2, 0), f(W, 1, 1), f(W, 0, 2)]
    t = [f(W * R0, 0, 0), f(W * R0, 1, 0), f(W * R0, 0, 1)]
    A = np.stack([np.stack([m[0], m[1], m[2]], -1), np.stack([m[1], m[3] + 1e-3 * m[0], m[4]], -1), np.stack([m[2], m[4], m[5] + 1e-3 * m[0]], -1)], -2)
    ok = m[0] > least
    out = np.full(R.shape, np.nan)
    out[ok] = np.linalg.solve(A[ok], np.stack(t, -1)[ok][..., None])[:, 0, 0]
    return out


def _clean(R, count, sd):
    """The entries that fit their neighbours."""
    full = 3 * DZ * DA * np.maximum(R, 1)  # voxels of a complete entry: a line is about three voxels thick
    v = (count >= np.minimum(12, 0.35 * full)) & (sd < 4)
    for sigma, tol in ((3.0, 7), (2.5, 4), (2.0, 3)):
        p = local_plane(R, v * np.minimum(count / np.minimum(60, full), 1), sigma)
        v &= np.abs(R - np.nan_to_num(p, nan=1e9)) < tol
    l, k = nd.label(v, np.ones((3, 3)))
    if k:
        v &= np.bincount(l.ravel())[l] >= 60
    return v


@njit(cache=True, parallel=True, fastmath=True)
def _fill(R, V, usable, sweeps):
    """Unseen entries: same shape as the wraps next to them, joined to what is seen (red-black over-relaxation)."""
    nn, nz, na = R.shape
    for it in range(sweeps):
        for color in range(2):
            for i in prange(nz):
                for j in range(na):
                    for n in range(nn):
                        if V[n, i, j] or not usable[i, j] or (i + j + n) % 2 != color:
                            continue
                        s = w = 0.0
                        for k in range(4):
                            a, b = i + (k == 0) - (k == 1), j + (k == 2) - (k == 3)
                            if a < 0 or b < 0 or a >= nz or b >= na or not usable[a, b]:
                                continue
                            s += 0.05 * R[n, a, b]
                            w += 0.05
                            for m in (n - 1, n + 1):
                                if 0 <= m < nn:
                                    s += R[n, a, b] + R[m, i, j] - R[m, a, b]
                                    w += 1.0
                        if 0 < n < nn - 1:
                            s += 0.01 * (R[n - 1, i, j] + R[n + 1, i, j])
                            w += 0.02
                        if w > 0:
                            R[n, i, j] += 1.6 * (s / w - R[n, i, j])
    return R


def _first_guess(R, V, pitch):
    """Unseen entries start evenly spaced between the nearest seen wraps inside and outside. Where no wrap at all is seen, they start
    from the nearest place that has some, up to 80 entries away; further than that nothing is filled (second result: False)."""
    nn = len(R)
    n = np.arange(nn)[:, None, None]
    a = np.maximum.accumulate(np.where(V, n, -1), 0)
    b = np.minimum.accumulate(np.where(V, n, nn)[::-1], 0)[::-1]
    ra, rb = np.take_along_axis(R, np.maximum(a, 0), 0), np.take_along_axis(R, np.minimum(b, nn - 1), 0)
    t = (n - a) / np.maximum(b - a, 1)
    r = np.where((a >= 0) & (b < nn), ra + (rb - ra) * t, np.where(a >= 0, ra + pitch * (n - a), rb - pitch * (b - n)))
    r, some = np.where(V, R, r), V.any(0)
    if some.all():
        return r, some
    d, (i, j) = nd.distance_transform_edt(~some, return_indices=True)
    for k in range(nn):
        q = r[k][i, j]
        r[k] = np.where(some, q, nd.gaussian_filter(q, 6))
    return r, d <= 80


def _triangles(shape, use):
    q = np.arange(shape[0] * shape[1]).reshape(shape)
    a, b, c, d = (k.ravel() for k in (q[:-1, :-1], q[:-1, 1:], q[1:, :-1], q[1:, 1:]))
    T = np.concatenate([np.stack([a, b, d], 1), np.stack([a, d, c], 1)])
    return T[use.ravel()[T].all(1)]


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


def _grid(X, U, seen, use, step):
    """The sheet with one point every ``step`` voxels, recto towards the axis: rows go down in z, columns towards smaller angles."""
    T = _triangles(U.shape, use)
    p = np.stack([-U.real.ravel(), -U.imag.ravel()], 1) / step
    used = np.unique(T)
    p -= np.floor(p[used].min(0))
    W, H = (np.ceil(p[used].max(0)) + 1).astype(int)
    r = _raster(p, T, np.concatenate([X.reshape(-1, 3), seen.reshape(-1, 1)], 1).astype(np.float64), H, W)
    return r[..., :3].astype(np.float32), np.nan_to_num(r[..., 3]).astype(np.float32)


def _sheet(job):
    """One wrap, from its table to the disk."""
    out, name, wrap, R, seen, usable, ex, ey, zc, ac, step, support, least = job
    s = local_plane(R, np.where(seen, 1.0, 0.3), 1.0, 0.05)
    X = np.stack([ex[:, None] + s * np.sin(ac), ey[:, None] - s * np.cos(ac), np.repeat(zc[:, None], len(ac), 1)], -1)
    keep = nd.uniform_filter(seen.astype(np.float32), 61, mode="constant") > support
    keep = nd.binary_opening(np.pad(keep & usable, 12), np.ones((21, 21)))[12:-12, 12:-12]
    l, k = nd.label(keep)
    n = np.bincount(l.ravel())
    n[0] = 0
    done = []
    for i, q in enumerate(q for q in np.argsort(-n)[:4] if n[q] >= least):
        piece = nd.binary_fill_holes(l == q) & usable
        fi, co = np.flatnonzero(piece.any(1)), np.flatnonzero(piece.any(0))
        w = (slice(fi[0], fi[-1] + 1, 2), slice(co[0], co[-1] + 1, 2))
        U, stretch = flatten(X[w], piece[w])
        G, v = _grid(X[w], U, nd.uniform_filter(seen.astype(np.float32), 3)[w], piece[w], step)
        ok = np.isfinite(G[..., 0])
        full = f"{name}{'' if i == 0 else 'abcd'[i]}"
        tifxyz.write(Path(out) / full, G, step, wrap=int(wrap), seen=round(float(v[ok].mean()), 3), stretch=[round(float(c), 4) for c in stretch])
        np.savez_compressed(Path(out) / full / "seen.npz", seen=(v * 255).astype(np.uint8))
        done.append(f"  {full}: {G.shape[0]} x {G.shape[1]} points, {ok.sum() * step * step / 1e6:.1f} Mvoxel, {v[ok].mean():.0%} on the prediction, stretch {np.round(stretch, 3).tolist()}")
    return "\n".join(done) or f"  {name}: hardly seen, skipped"


def build(wraps, out, which=None, z=None, angle=(-180.0, 180.0), step=10, least_confidence=0.5, processes=6, at_once=3, support=0.3, prefix="w", offset=0, log=print):
    """Write one tifxyz surface per wrap number in ``which`` (default: all). ``offset`` is added to the number in the folder name."""
    t0 = time.time()
    lo, hi = wraps.box
    zr = z or (int(lo[0]), int(hi[0]))
    ok = wraps.main & (wraps.confidence >= least_confidence)
    K, num = wraps.K[ok], wraps.wrap[ok].astype(np.int64)
    which = sorted(which) if which else list(range(int(num.min()), int(num.max()) + 1))
    n0, n1 = min(which) - 3, max(which) + 4  # three more on each side guide the filling
    iz0, iz1 = int(zr[0] / DZ), int(zr[1] / DZ) + 1
    ia0, ia1 = int(np.floor(np.radians(angle[0]) / DA)), int(np.ceil(np.radians(angle[1]) / DA)) + 1
    shape = (n1 - n0, iz1 - iz0, ia1 - ia0)
    count, sr, srr = np.zeros(shape, np.int32), np.zeros(shape, np.float32), np.zeros(shape, np.float64)
    blocks = [tuple(int(v) for v in o) for o in np.unique(cell_of(K) * CELL // BLOCK * BLOCK, axis=0) if o[0] + BLOCK > zr[0] and o[0] < zr[1]]

    def collect(it):
        for d in it:
            if d is not None:
                i = np.minimum(np.searchsorted(K, d[0]), len(K) - 1)
                _add(count, sr, srr, np.where(K[i] == d[0], num[i], -99999), *d[1:], n0, iz0, ia0)
    if processes <= 1 or not wraps.path:
        region._worker.update(volume=wraps.volume, axis=wraps.axis, threshold=wraps.threshold)
        collect(map(_entries, blocks))
    else:
        with ProcessPoolExecutor(processes, initializer=_start, initargs=(wraps.path, wraps.threshold, wraps.axis)) as ex:
            collect(ex.map(_entries, blocks, chunksize=2))
    with np.errstate(all="ignore"):
        R = (sr / count).astype(np.float64)
        sd = np.sqrt(np.maximum(srr / count - R**2, 0))
    R[count == 0] = 0
    del sr, srr
    with ThreadPoolExecutor(processes) as ex:
        V = np.stack(list(ex.map(_clean, R, count, sd)))
    with np.errstate(all="ignore"):
        d = np.where(V[1:] & V[:-1], R[1:] - R[:-1], np.nan)
        pitch = float(np.nanmedian(d)) if np.isfinite(d).any() else 14.0
    log(f"  table of {shape[0]} wraps x {shape[1]} heights x {shape[2]} angles, {V.mean():.0%} seen, {pitch:.1f} voxels from wrap to wrap, {time.time() - t0:.0f} s")
    R, usable = _first_guess(R, V, pitch)
    R = _fill(np.ascontiguousarray(R), V, usable, 400)
    log(f"  gaps filled, {time.time() - t0:.0f} s")
    zc, ac = (np.arange(iz0, iz1) + 0.5) * DZ, (np.arange(ia0, ia1) + 0.5) * DA
    ex_, ey_ = wraps.axis(zc)
    os.makedirs(out, exist_ok=True)
    jobs = [(str(out), f"{prefix}{v + offset:03d}", v + offset, R[v - n0].copy(), V[v - n0].copy(), usable, ex_, ey_, zc, ac, step, support, 5000) for v in which if V[v - n0].sum() > 5000]
    del R, V
    if at_once <= 1:
        for j in jobs:
            log(f"{_sheet(j)}; {time.time() - t0:.0f} s")
    else:
        with ProcessPoolExecutor(at_once, max_tasks_per_child=1) as ex:
            for m in ex.map(_sheet, jobs):
                log(f"{m}; {time.time() - t0:.0f} s")
    return [Path(out) / j[1] for j in jobs]
