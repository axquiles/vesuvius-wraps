"""Where the sheet of every wrap passes, asked of a network where its line was not seen.

What ``sheets`` puts in a gap comes from the wraps inside and outside of it and from some scraps. The winding surface model (``turns.py``) sees more there: it gives every voxel
of a cube a number that is whole on the written face of a sheet and one more on that of the next, also where the papyrus is torn or two sheets touch. In 1,111 places of PHerc.
332 that the team marked by hand, all of them where the sheets had been filled in, it has the sheet within 4 voxels of the mark in 69.5 %; what had been filled in, in 55.9 %.

It counts from anywhere, so it does not know which number is which. The lines that are seen in the same cube tell: its counts are set right by a whole number wherever the
lines within some ``AROUND`` voxels agree on one, and as many of them as agree, so much is it believed there. Then, going inwards and outwards from a place that was filled in, up
to ``FAR`` voxels: where does the count pass through the number of that wrap? That is one more line of it, for ``gaps.pull``.

It finds lines with a wrong number too. One that is a turn off for some millimetres hardly shows in anything else. Where a line is seen but the network, believed, has no sheet of
that number within ``OFF`` voxels of it, and has one further away, the line is let go, and the place is filled in like the gaps are.
"""
from __future__ import annotations

import time
import zlib
from pathlib import Path

import numpy as np
from numba import njit, prange
from scipy import ndimage as nd

from . import turns
from .gaps import FULL, _outwards
from .volume import Volume, open_volume

ZOOM, EDGE = 1.5, 4      # how many times the scan is enlarged; what is nearer than EDGE voxels to a face of a cube is left to the next cube
SEEN, FREE = 80, 32      # a cube is asked when so many places in it are seen, and so many are not
CELLS, MOST = 8, 3       # its counts are set right in so many cells along each side, by MOST turns at the most
AROUND = 50.0            # lines this far away, in voxels, still have a good part of the say in it
FAR, STEP, OFF = 36.0, 1.5, 3.0  # voxels: how far from its place in the table a sheet is looked for, in what steps, and how far from it a line can be
HALF, ALL, SURE = 0.5, 0.8, 0.6  # with HALF of the lines or fewer on its side it does not count, with ALL as much as a whole line; SURE: enough to let a line go


@njit(inline="always")
def _read(F, k, size, z, y, x):
    """The count in cube ``k`` at a place given in voxels of the scan, from its first corner."""
    n = F.shape[1]
    f = n / size
    z, y, x = min(max((z + 0.5) * f - 0.5, 0.0), n - 1.001), min(max((y + 0.5) * f - 0.5, 0.0), n - 1.001), min(max((x + 0.5) * f - 0.5, 0.0), n - 1.001)
    a, b, c = int(z), int(y), int(x)
    z, y, x, G = z - a, y - b, x - c, F[k]
    return (((G[a, b, c] * (1 - x) + G[a, b, c + 1] * x) * (1 - y) + (G[a, b + 1, c] * (1 - x) + G[a, b + 1, c + 1] * x) * y) * (1 - z)
            + ((G[a + 1, b, c] * (1 - x) + G[a + 1, b, c + 1] * x) * (1 - y) + (G[a + 1, b + 1, c] * (1 - x) + G[a + 1, b + 1, c + 1] * x) * y) * z)


@njit(inline="always")
def _number(n, along, x, y, sense, centre):
    """The number of wrap ``n`` at (x, y), seen from the axis, as it goes on in a cube at the angle ``centre``: without the jump at half a turn (all angles in turns)."""
    a = np.arctan2(x, -y) / (2 * np.pi)
    b = centre + (a - centre + 0.5) % 1.0 - 0.5
    return np.round(n + sense * (np.round(along - a) + a - b))


@njit(inline="always")
def _cell(q, size):
    return min(max(int(q / size * CELLS), 0), CELLS - 1)


@njit(parallel=True, cache=True)
def _tally(F, size, corner, centre, X, Y, at, start, along, Z, ex, ey, sense):
    """In every cube, from the places ``at`` that are seen in it: which way it counts, from where, and in every cell of it how many of them ask for each whole number more; the
    last one: how many there are."""
    m, (nz, na) = len(F), X.shape[1:]
    up, first, tally = np.zeros(m, np.float32), np.zeros(m, np.float32), np.zeros((m, 2 * MOST + 2, CELLS, CELLS, CELLS), np.float32)
    for k in prange(m):
        some = at[start[k]:start[k + 1]]
        if len(some) == 0:
            continue
        t, u, cell, best = np.empty(len(some), np.float32), np.empty(len(some), np.float32), np.empty((len(some), 3), np.int64), 0.0
        for e in range(len(some)):
            n, i, j = some[e] // (nz * na), some[e] // na % nz, some[e] % na
            z, y, x = Z[i], Y[n, i, j] + ey[i] - corner[k, 0], X[n, i, j] + ex[i] - corner[k, 1]
            t[e], u[e] = _read(F, k, size, z, y, x), _number(n, along[j], X[n, i, j], Y[n, i, j], sense, centre[k])
            cell[e, 0], cell[e, 1], cell[e, 2] = _cell(z, size), _cell(y, size), _cell(x, size)
        for way in (1, -1):
            d = t - way * u
            low = d.min() - 0.1
            h = np.zeros(int((d.max() - low) / 0.1) + 2, np.int64)
            for q in d:
                h[int((q - low) / 0.1)] += 1
            f = low + 0.1 * (h.argmax() + 0.5)  # what most of them say
            for _ in range(3):
                near = d[np.abs(d - f) < 0.3]
                if len(near):
                    f = np.median(near)
            agree = np.mean(np.abs(d - f) < 0.3)
            if agree > best:
                best, up[k], first[k] = agree, way, f
        for e in range(len(some)):
            d = up[k] * (t[e] - first[k]) - u[e]
            q, (a, b, c) = np.round(d), cell[e]
            tally[k, -1, a, b, c] += 1
            if abs(d - q) < 0.3 and abs(q) <= MOST:
                tally[k, int(q) + MOST, a, b, c] += 1
    return up, first, tally


@njit(inline="always")
def _walk(F, size, step, grid, low, corner, centre, up, first, add, sure, n, along, x, y, ox, oy, z, ex, ey, sense, far, out, how):
    """Where, up to ``far`` voxels inwards and outwards of (x, y), the count passes through wrap ``n``: into ``out``, how sure it is there into ``how``, and how many times."""
    m, before, was, there, h = 0, 0.0, 0.0, False, int(far / STEP)
    for e in range(-h, h + 1):
        u, v = x + e * STEP * ox, y + e * STEP * oy
        a, b = int(np.floor((v + ey - EDGE) / step)) - low[0], int(np.floor((u + ex - EDGE) / step)) - low[1]
        k = grid[a, b] if 0 <= a < grid.shape[0] and 0 <= b < grid.shape[1] else -1
        if k < 0 or up[k] == 0:
            there = False
            continue
        p, q = v + ey - corner[k, 0], u + ex - corner[k, 1]
        c = (_cell(z, size), _cell(p, size), _cell(q, size))
        t = up[k] * (_read(F, k, size, z, p, q) - first[k]) - add[k, c[0], c[1], c[2]] - _number(n, along, u, v, sense, centre[k])
        now = sure[k, c[0], c[1], c[2]]
        if there and before < 0 <= t and t - before < 0.6 and min(was, now) > 0.3 and m < len(out):
            out[m], how[m] = (e - t / max(t - before, 1e-6)) * STEP, min(was, now)
            m += 1
        before, was, there = t, now, True
    return m


@njit(parallel=True, cache=True)
def _cross(F, size, step, grid, low, corner, centre, up, first, add, sure, X, Y, at, seen, along, Z, ex, ey, sense, many=4):
    """For every one of the places ``at``: where the network has the sheet of its wrap, in voxels outwards, and how sure it is there. Nothing for a line that is seen where it has it."""
    out, how, way = np.full((len(at), many), np.nan, np.float32), np.zeros((len(at), many), np.float32), np.empty((len(at), 2), np.float32)
    nz, na = X.shape[1:]
    for p in prange(len(at)):
        n, i, j = at[p] // (nz * na), at[p] // na % nz, at[p] % na
        way[p, 0], way[p, 1] = _outwards(X, Y, n, i, j)
        far, found = OFF if seen[p] else FAR, 0
        while far and not found:
            found = _walk(F, size, step, grid, low, corner, centre, up, first, add, sure, n, along[j], X[n, i, j], Y[n, i, j], way[p, 0], way[p, 1], Z[i], ex[i], ey[i], sense, far, out[p], how[p])
            if found and far == OFF:
                out[p], how[p] = np.nan, 0
            far = FAR if far == OFF else 0.0
    return out, how, way


def ask(R, V, usable, wraps, n0, zc, along, scan, folder, net=None, log=print, field=None):
    """What the network has where nothing was seen, as lines for ``gaps.pull``: place in the table, voxels, x and y seen from the axis; and the places whose line is let go.
    ``n0``, ``zc``, ``along``: the first wrap of the table, the height of every row and the angle of every column; ``scan``: the level of the scan that the lines are measured in
    (path, URL or array). What was found is kept in the ``folder``, one file for each layer of cubes, and is not looked for again, as long as the angle is the same: ``field``, that of
    ``frame.follow``."""
    from .turnnet import TurnNet
    t0, (nn, nz, na), folder, side = time.time(), V.shape, Path(folder), (net or TurnNet).side
    volume = open_volume(scan) if isinstance(scan, np.ndarray) else Volume(scan, cache=None)
    size = round(side / ZOOM)
    step, along, (ex, ey) = size - 3 * EDGE, (along / (2 * np.pi)).astype(np.float32), (q.astype(np.float32) for q in wraps.axis(zc))
    folder.mkdir(parents=True, exist_ok=True)
    about = np.array([n0, nn, nz, na, zc[0], along[0], zlib.crc32(np.ascontiguousarray(wraps.K)), zlib.crc32(np.ascontiguousarray(wraps.wrap)),
                      0 if field is None else np.round(np.abs(field).sum())])
    if (folder / "about.npy").exists() and not np.array_equal(np.load(folder / "about.npy"), about):
        raise SystemExit(f"{folder} has the answers for other wraps, another region or other numbers, or from an older version: delete it, or give the name of a new folder")
    np.save(folder / "about.npy", about)
    layer, ours = np.floor((zc - EDGE) / step).astype(int), V.any((1, 2))
    # the lines within AROUND voxels say which number is which, the nearer ones more
    near = np.exp(-(np.arange(-CELLS, CELLS + 1) * size / CELLS / AROUND) ** 2 / 2).astype(np.float32)
    got = []
    for c in np.unique(layer[usable.any(1)]):
        file = folder / f"{c:04d}.npz"
        if not file.exists():
            i0, i1 = np.searchsorted(layer, (c, c + 1))
            at = np.flatnonzero((ours[:, None, None] & usable[i0:i1]).ravel())
            n, i, j = at // ((i1 - i0) * na), at // na % (i1 - i0) + i0, at % na
            at, k = (n * nz + i) * na + j, np.floor((np.stack([R[1][n, i, j] + ey[i], R[0][n, i, j] + ex[i]], 1) - EDGE) / step).astype(int)
            seen, low = V[n, i, j], k.min(0)
            shape = k.max(0) - low + 1
            k = (k - low) @ (shape[1], 1)
            some = np.flatnonzero((np.bincount(k, seen, shape.prod()) >= SEEN) & (np.bincount(k, ~seen, shape.prod()) >= FREE))
            grid = np.full(shape, -1, np.int32)
            grid.ravel()[some] = np.arange(len(some))
            corner = (np.stack(np.unravel_index(some, shape), 1) + low) * step
            F = np.empty((len(some), *[side // 2] * 3), np.float32)
            net = net or turns.network(log=log)
            for q, t in enumerate(turns.look(net, volume, np.column_stack([np.full(len(some), c * step), corner]), ZOOM, log)):
                F[q] = np.nan_to_num(t[0, 0].float().cpu().numpy(), posinf=0, neginf=0)
            m = min(int(np.searchsorted(zc, c * step + size / 2)), nz - 1)
            centre = (np.arctan2(corner[:, 1] + size / 2 - ex[m], ey[m] - corner[:, 0] - size / 2) / (2 * np.pi)).astype(np.float32)
            k, Z = grid.ravel()[k], (zc - c * step).astype(np.float32)
            told = np.flatnonzero(seen & (k >= 0))
            told = told[np.argsort(k[told], kind="stable")]
            up, first, tally = _tally(F, size, corner, centre, *R, at[told], np.searchsorted(k[told], np.arange(len(some) + 1)), along, Z, ex, ey, wraps.sense)
            for axis in (2, 3, 4):
                tally = nd.convolve1d(tally, near, axis=axis, mode="constant")
            add = tally[:, :-1].argmax(1)
            sure = np.take_along_axis(tally[:, :-1], add[:, None], 1)[:, 0] / (tally[:, -1] + 1)
            out, how, way = _cross(F, size, step, grid, low, corner, centre, up, first, (add - MOST).astype(np.float32), sure, *R, at, seen, along, Z, ex, ey, wraps.sense)
            wrong = seen & (how > SURE).any(1)
            p, q = np.nonzero((how > HALF) & (wrong | ~seen)[:, None])
            np.savez(folder / "part.npz", at=at[p], c=(FULL * np.clip((how[p, q] - HALF) / (ALL - HALF), 0, 1)).astype(np.float32), wrong=at[wrong],
                     **{name: r.ravel()[at[p]] + out[p, q] * way[p, o] for o, (name, r) in enumerate(zip("uw", R))})
            (folder / "part.npz").replace(file)
            log(f"  heights {zc[i0]:.0f} to {zc[i1 - 1]:.0f}: {len(some)} cubes, {time.time() - t0:.0f} s")
        with np.load(file) as f:
            got.append([f[q] for q in ("at", "c", "u", "w", "wrong")])
    if net is not None:  # what comes next takes long, and does not need the card
        import torch
        net = None
        torch.cuda.empty_cache()
    *lines, wrong = (np.concatenate(q) for q in zip(*got))
    free = np.count_nonzero(~V[ours] & usable)
    log(f"  the winding surface model has the sheet in {len(np.unique(lines[0])) / max(free + len(wrong), 1):.0%} of the gaps, and {len(wrong) / max(np.count_nonzero(V), 1):.1%} of the lines that are seen somewhere else, {time.time() - t0:.0f} s")
    return *lines, wrong
