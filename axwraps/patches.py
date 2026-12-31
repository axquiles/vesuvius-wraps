"""From a binary surface prediction to small flat patches and the local relations between them.

The volume is cut into cells of 32 voxels. Inside a cell every connected piece of the surface prediction is a *patch*: a small,
nearly flat bit of one papyrus sheet. (If a piece is too thick to be one sheet, the cell is cut again into cells of 16.)
Two kinds of relation are measured:

* **contact**: two patches touch across the face of a cell. Almost always the same sheet, so the same wrap number.
* **next line**: leaving a patch along its normal, the first line met on either side. Almost always another sheet, usually the very
  next wrap; one or more wraps further when the prediction misses a sheet in between.
"""
from __future__ import annotations

import numpy as np
from numba import njit

CELL = 32          # side of a cell, voxels
BLOCK = 256        # side of the blocks the volume is processed in
MARGIN = 64        # context read around a block
REACH = 45         # how far to look for the next line, voxels
MAX_LABELS = 250
MIN_SIZE = 40      # smaller pieces are ignored


@njit(cache=True)
def _flood(mask, label, z0, y0, x0, side, n, stack, only):
    """Label the 26-connected pieces inside a cube. ``only`` > 0 re-labels just the voxels that carry that label."""
    for z in range(z0, z0 + side):
        for y in range(y0, y0 + side):
            for x in range(x0, x0 + side):
                if (label[z, y, x] != only) if only else (not mask[z, y, x] or label[z, y, x]):
                    continue
                if n >= MAX_LABELS:
                    return n
                n += 1
                t = 0
                stack[0] = z * 16777216 + y * 4096 + x
                label[z, y, x] = n
                while t >= 0:
                    v = stack[t]
                    t -= 1
                    a, b, c = v // 16777216, (v // 4096) % 4096, v % 4096
                    for i in range(max(z0, a - 1), min(z0 + side, a + 2)):
                        for j in range(max(y0, b - 1), min(y0 + side, b + 2)):
                            for k in range(max(x0, c - 1), min(x0 + side, c + 2)):
                                if (label[i, j, k] == only) if only else (mask[i, j, k] and not label[i, j, k]):
                                    label[i, j, k] = n
                                    t += 1
                                    stack[t] = i * 16777216 + j * 4096 + k
    return n


@njit(cache=True)
def _shape(label, z0, y0, x0, n):
    """Per label of a cell: voxel count, centre, normal (thinnest direction) and thickness (std along the normal)."""
    s = np.zeros((n + 1, 10))
    for z in range(CELL):
        for y in range(CELL):
            for x in range(CELL):
                l = label[z0 + z, y0 + y, x0 + x]
                if l:
                    q = s[l]
                    q[0] += 1
                    q[1] += z
                    q[2] += y
                    q[3] += x
                    q[4] += z * z
                    q[5] += y * y
                    q[6] += x * x
                    q[7] += z * y
                    q[8] += z * x
                    q[9] += y * x
    r = np.zeros((n + 1, 8), np.float32)
    for l in range(1, n + 1):
        q = s[l]
        if q[0] < 1:
            continue
        a, b, c = q[1] / q[0], q[2] / q[0], q[3] / q[0]
        K = np.zeros((3, 3))
        K[0, 0], K[1, 1], K[2, 2] = q[4] / q[0] - a * a, q[5] / q[0] - b * b, q[6] / q[0] - c * c
        K[0, 1] = K[1, 0] = q[7] / q[0] - a * b
        K[0, 2] = K[2, 0] = q[8] / q[0] - a * c
        K[1, 2] = K[2, 1] = q[9] / q[0] - b * c
        w, v = np.linalg.eigh(K)
        r[l, 0], r[l, 1], r[l, 2], r[l, 3] = q[0], z0 + a, y0 + b, x0 + c
        r[l, 4], r[l, 5], r[l, 6], r[l, 7] = v[0, 0], v[1, 0], v[2, 0], np.sqrt(max(w[0], 0))
    return r


@njit(cache=True)
def split(mask, label):
    """Label every cell of a block (``label`` is filled in place). Rows: cell z y x, label, size, centre z y x, normal z y x.
    The size is negative when the patch is still too thick to be a single sheet (such patches are trusted less)."""
    stack = np.zeros(CELL**3 + 1, np.int64)
    nz, ny, nx = mask.shape[0] // CELL, mask.shape[1] // CELL, mask.shape[2] // CELL
    out = np.zeros((nz * ny * nx * 12, 11), np.float32)
    m = 0
    for a in range(nz):
        for b in range(ny):
            for c in range(nx):
                z0, y0, x0 = a * CELL, b * CELL, c * CELL
                n = _flood(mask, label, z0, y0, x0, CELL, 0, stack, 0)
                if not n:
                    continue
                r = _shape(label, z0, y0, x0, n)
                thick = 0
                for l in range(1, n + 1):
                    if r[l, 7] > 2.2 and r[l, 0] > 150:  # two sheets glued together, or a fold
                        thick += 1
                        for i in range(2):
                            for j in range(2):
                                for k in range(2):
                                    n2 = _flood(mask, label, z0 + i * 16, y0 + j * 16, x0 + k * 16, 16, n, stack, l)
                                    n = n2
                if thick:
                    r = _shape(label, z0, y0, x0, n)
                for l in range(1, n + 1):
                    if r[l, 0] >= MIN_SIZE and m < len(out):
                        out[m, 0], out[m, 1], out[m, 2] = a, b, c
                        out[m, 3] = l
                        out[m, 4:11] = r[l, :7]
                        out[m, 4] = r[l, 0] if r[l, 7] <= 2.2 else -r[l, 0]
                        m += 1
    return out[:m]


@njit(cache=True)
def contacts(label, g, s):
    """Pairs of patches that touch across a cell face, for the cells of the inner block: cell z y x, label, axis, other label, voxels."""
    out = np.zeros((200000, 7), np.int32)
    m = 0
    count = np.zeros((MAX_LABELS + 1, MAX_LABELS + 1), np.int32)
    for a in range(g // CELL, (g + s) // CELL):
        for b in range(g // CELL, (g + s) // CELL):
            for c in range(g // CELL, (g + s) // CELL):
                for e in range(3):
                    seen = 0
                    pairs = np.zeros((600, 2), np.int32)
                    for u in range(CELL):
                        for v in range(CELL):
                            if e == 0:
                                z, y, x = a * CELL + CELL - 1, b * CELL + u, c * CELL + v
                                p, q = label[z, y, x], label[z + 1, y, x]
                            elif e == 1:
                                z, y, x = a * CELL + u, b * CELL + CELL - 1, c * CELL + v
                                p, q = label[z, y, x], label[z, y + 1, x]
                            else:
                                z, y, x = a * CELL + u, b * CELL + v, c * CELL + CELL - 1
                                p, q = label[z, y, x], label[z, y, x + 1]
                            if p and q:
                                if count[p, q] == 0:
                                    if seen == len(pairs):
                                        continue
                                    pairs[seen, 0], pairs[seen, 1] = p, q
                                    seen += 1
                                count[p, q] += 1
                    for k in range(seen):
                        p, q = pairs[k]
                        if m < len(out):
                            out[m, 0], out[m, 1], out[m, 2], out[m, 3], out[m, 4], out[m, 5], out[m, 6] = a, b, c, p, e, q, count[p, q]
                            m += 1
                        count[p, q] = 0
    return out[:m]


@njit(cache=True, fastmath=True)
def next_lines(mask, label, P, g, s, rays=10):
    """From every patch of the inner block, along its normal both ways, up to the next line: patch, side (+1 along the stored normal),
    cell of the other, its label, distance."""
    out = np.zeros((len(P) * rays * 2, 7), np.float32)
    m = 0
    for i in range(len(P)):
        a, b, c, l = int(P[i, 0]), int(P[i, 1]), int(P[i, 2]), int(P[i, 3])
        if not (g // CELL <= a < (g + s) // CELL and g // CELL <= b < (g + s) // CELL and g // CELL <= c < (g + s) // CELL) or P[i, 4] < 60:
            continue
        nz, ny, nx = P[i, 8], P[i, 9], P[i, 10]
        every = max(1, int(P[i, 4]) // rays)
        k = every // 2
        for z in range(a * CELL, a * CELL + CELL):
            for y in range(b * CELL, b * CELL + CELL):
                for x in range(c * CELL, c * CELL + CELL):
                    if label[z, y, x] != l:
                        continue
                    k += 1
                    if k % every:
                        continue
                    for side in (1, -1):
                        empty = 0
                        for t in range(1, REACH):
                            u, v, w = int(round(z + side * t * nz)), int(round(y + side * t * ny)), int(round(x + side * t * nx))
                            if not mask[u, v, w]:
                                empty += 1
                            elif empty >= 2:
                                if m < len(out):
                                    q = out[m]
                                    q[0], q[1], q[2], q[3], q[4], q[5], q[6] = i, side, u // CELL, v // CELL, w // CELL, label[u, v, w], t
                                    m += 1
                                break
    return out[:m]


def key(z, y, x, label):
    """One integer per patch: its cell (z, y, x; up to 1024 cells per axis) and its label inside the cell."""
    return ((np.asarray(z).astype(np.int64) * 1024 + y) * 1024 + x) * 256 + label


def cell_of(k):
    """The inverse of :func:`key`: cell indices z, y, x."""
    return np.stack([k >> 28, (k >> 18) & 1023, (k >> 8) & 1023], -1)


def in_solid(cells, size):
    """Patches that belong to a solid block. Published predictions are full of ones in many places outside the scroll mask, and where
    the mask cuts such a block it leaves plates that look like sheets. No papyrus fills a whole cell, so a full cell gives them away:
    everything in it and in the 26 cells around it is discarded. ``cells`` are the cell indices (n x 3), ``size`` the patch sizes."""
    step = np.array([1 << 40, 1 << 20, 1])
    k = (np.asarray(cells).astype(np.int64) + 1) @ step
    u, inv = np.unique(k, return_inverse=True)
    full = u[np.bincount(inv.ravel(), np.abs(size)) > 0.98 * CELL**3]
    if not len(full):
        return np.zeros(len(k), bool)
    around = np.stack(np.meshgrid(*[[-1, 0, 1]] * 3, indexing="ij"), -1).reshape(-1, 3) @ step
    return np.isin(k, np.unique(full[:, None] + around))


def block(volume, origin, threshold=0):
    """All patches of one block of 256 voxels and their relations; None when the block is empty.

    Returns a dict: ``K`` keys, ``centre`` (z, y, x), ``size``, ``normal``; contacts ``ca cb cn``; next lines ``na nb`` (keys),
    ``side`` (+1: along the stored normal of ``na``), ``rays`` (how many agree) and ``dist``."""
    lo, hi = np.array(origin) - MARGIN, np.array(origin) + BLOCK + MARGIN
    mask = (volume.box(lo, hi) > threshold).astype(np.uint8)
    if not mask.any():
        return None
    label = np.zeros(mask.shape, np.uint8)
    P = split(mask, label)
    if not len(P):
        return None
    co = contacts(label, MARGIN, BLOCK).astype(np.int64)
    ra = next_lines(mask, label, P, MARGIN, BLOCK)
    b0 = lo // CELL
    I = P[:, :4].astype(np.int64)
    K = key(I[:, 0] + b0[0], I[:, 1] + b0[1], I[:, 2] + b0[2], I[:, 3])
    step = np.eye(3, dtype=np.int64)[co[:, 4]]
    ca = key(co[:, 0] + b0[0], co[:, 1] + b0[1], co[:, 2] + b0[2], co[:, 3])
    cb = key(co[:, 0] + b0[0] + step[:, 0], co[:, 1] + b0[1] + step[:, 1], co[:, 2] + b0[2] + step[:, 2], co[:, 5])
    r = ra[:, :6].astype(np.int64)
    pairs = np.stack([K[r[:, 0]], key(r[:, 2] + b0[0], r[:, 3] + b0[1], r[:, 4] + b0[2], r[:, 5]), r[:, 1]], 1)
    u, inv, n = np.unique(pairs, axis=0, return_inverse=True, return_counts=True)
    dist = np.bincount(inv.ravel(), ra[:, 6], len(u)) / n
    inner = np.all((I[:, :3] >= MARGIN // CELL) & (I[:, :3] < (MARGIN + BLOCK) // CELL), 1)
    return dict(K=K[inner], centre=(P[inner, 5:8] + lo).astype(np.float32), size=P[inner, 4], normal=P[inner, 8:11],
                ca=ca, cb=cb, cn=co[:, 6].astype(np.int32),
                na=u[:, 0], nb=u[:, 1], side=u[:, 2].astype(np.int8), rays=n.astype(np.int32), dist=dist.astype(np.float32))
