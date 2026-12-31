"""Where along its wrap every point is: an angle that follows the sheets.

The angle seen from the axis is a good ruler only where the sheets go round it. In a crushed scroll they also run towards the axis or
fold back, and there one angle runs along a sheet or meets it several times. Here that angle is bent, smoothly, until it stays the same
across a stack of sheets and grows evenly along them:

    angle along the wrap = angle seen from the axis + correction(z, y, x)

The correction is a smooth field, found height by height by linear least squares from the direction of every numbered line. It is single
valued, so going once round the scroll is still 360 degrees."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import ndimage as nd

from .region import angle_of

STEP, EVERY = 24.0, 64.0  # distance between the nodes of the field, voxels: in a slice, from slice to slice
ALONG = 2.0               # growing evenly along a sheet counts for this, against staying the same across the stack
SPLIT = 3.0               # how freely the angle jumps where the two sides of the core meet
STIFF = 0.001             # where nothing is seen the correction is as smooth as it can be


class Frame:
    """The angle along the wrap (radians) of points (z, y, x). It is continuous except on the half plane below the axis, like the angle
    seen from the axis, and can go beyond +-pi: there the point belongs to the next wrap."""

    def __init__(self, axis, z=None, lo=(0.0, 0.0), field=None):
        self.axis, self.z, self.lo, self.field = axis, z, lo, field

    def correction(self, p):
        if self.field is None:
            return np.zeros(len(p))
        n, h, w = self.field.shape
        out = np.zeros(len(p))
        a = np.clip((p[:, 0] - self.z[0]) / EVERY, 0, n - 1)
        b, c = np.clip((p[:, 1] - self.lo[0]) / STEP, 0, h - 1.001), np.clip((p[:, 2] - self.lo[1]) / STEP, 0, w - 1.001)
        i, j, k = np.minimum(a.astype(int), max(n - 2, 0)), b.astype(int), c.astype(int)
        a, b, c = a - i, b - j, c - k
        for di in range(2 if n > 1 else 1):
            for dj in (0, 1):
                for dk in (0, 1):
                    out += self.field[i + di, j + dj, k + dk] * (a if di else 1 - a) * (b if dj else 1 - b) * (c if dk else 1 - c)
        return out

    def __call__(self, p):
        p = np.asarray(p, float)
        return angle_of(p, self.axis) + self.correction(p)


def _level(shape, cell, w, n, t, G, g, flat=False):
    """One height: the correction at the nodes of a grid of ``shape``, from lines in ``cell`` with weight ``w``, direction across ``n`` and
    along ``t``, gradient of the angle seen from the axis ``G`` and expected growth along the sheet ``g`` (up to a factor; in a ``flat`` piece,
    which no line goes round, there is nothing that would tell the factor, and it is 1)."""
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu
    h, v = shape
    m = (h - 1) * (v - 1)
    add = lambda q: np.bincount(cell, q, m)
    W = add(w)
    full = W > 0
    # an angle is worth more far out: errors are counted in voxels along the sheet. Where the two sides of the core meet, back to back, the
    # angle jumps: the more the directions of a cell cancel out, the less it counts
    size = np.where(full, add(w / g) / np.maximum(W, 1e-9), 0).reshape(h - 1, v - 1)
    size = size[tuple(nd.distance_transform_edt(~full.reshape(h - 1, v - 1), return_distances=False, return_indices=True))].ravel()
    size = (size / np.median(size[full])) ** 2
    agree = (add(w * n[:, 0]) ** 2 + add(w * n[:, 1]) ** 2) / np.maximum(W, 1e-9) ** 2
    norm = size * agree**SPLIT / (W + 0.05 * np.median(W[full]))  # a cell counts for one, however many lines cross it
    a2 = ALONG**2
    A = [add(w * (n[:, i] * n[:, j] + a2 * t[:, i] * t[:, j])) * norm + (STIFF * size if i == j else 0) for i, j in ((0, 0), (0, 1), (1, 1))]
    across, along = (n * G).sum(1), (t * G).sum(1)
    fixed = [-add(w * (n[:, i] * across + a2 * t[:, i] * along)) * norm for i in (0, 1)]
    grown = [add(w * a2 * t[:, i] * g) * norm for i in (0, 1)]
    # gradient in the middle of a cell from its four corners, and the pattern that has none
    q = (np.arange(h - 1)[:, None] * v + np.arange(v - 1)).ravel()
    node = np.stack([q, q + 1, q + v, q + v + 1], 1)
    dy, dx, hour = np.array([-1, -1, 1, 1]) / (2 * STEP), np.array([-1, 1, -1, 1]) / (2 * STEP), np.array([1, -1, -1, 1]) / STEP
    I, J, V = [], [], []
    for a in range(4):
        for b in range(4):
            I.append(node[:, a]), J.append(node[:, b])
            V.append(A[0] * dy[a] * dy[b] + A[1] * (dy[a] * dx[b] + dx[a] * dy[b]) + A[2] * dx[a] * dx[b] + 0.05 * size * hour[a] * hour[b])
    N = h * v
    M = csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(N, N)) + csc_matrix((np.full(N, 1e-9), (range(N), range(N))), shape=(N, N))
    lu = splu(M)
    right = lambda f: sum(np.bincount(node[:, a], f[0] * dy[a] + f[1] * dx[a], N) for a in range(4))
    d = [lu.solve(right(f)) for f in (fixed, grown)]
    slope = lambda u: ((t[:, 0] * (u[node] @ dy)[cell]) + t[:, 1] * (u[node] @ dx)[cell])
    # the factor of ``g`` for which the lines, on average, are neither stretched nor squeezed
    k = w * norm[cell] * g
    c = 1.0 if flat else float((k * (slope(d[0]) + along)).sum() / max((k * (g - slope(d[1]))).sum(), 1e-12))
    u = d[0] + c * d[1]
    return u.reshape(shape), W.reshape(h - 1, v - 1), float(np.average(slope(u) + along > 0, weights=w)), c


def follow(wraps, z0, z1, threads=6, log=print) -> Frame:
    """The angle that follows the numbered lines between two heights."""
    s = np.flatnonzero(wraps.main & (wraps.confidence >= 0.5) & (wraps.size > 0) & (wraps.centre[:, 0] > z0 - EVERY) & (wraps.centre[:, 0] < z1 + EVERY))
    n = wraps.normal[s, 1:].astype(float)
    flat = np.linalg.norm(n, axis=1)
    s, n, flat = s[flat > 0.5], n[flat > 0.5], flat[flat > 0.5]
    n /= flat[:, None]
    p = wraps.centre[s].astype(float)
    x, y = wraps.axis(p[:, 0])
    d = np.stack([p[:, 1] - y, p[:, 2] - x], 1)
    r = np.maximum(np.linalg.norm(d, axis=1), 1.0)
    G = np.stack([d[:, 1], -d[:, 0]], 1) / r[:, None] ** 2
    t = np.stack([n[:, 1], -n[:, 0]], 1)
    num = wraps.wrap[s].astype(int) - int(wraps.wrap[s].min())
    w = wraps.size[s] * flat * np.minimum(r / 100, 1) ** 2
    q = np.bincount(num, w)
    around = np.bincount(num, w * r) / np.maximum(q, 1e-9)  # about how far from the axis each wrap goes
    g = 1 / np.maximum(around[num], 10)
    lo = p[:, 1:].min(0) - 2 * STEP
    shape = tuple(int(v) for v in np.ceil((p[:, 1:].max(0) + 2 * STEP - lo) / STEP) + 1)
    i = ((p[:, 1:] - lo) / STEP).astype(int)
    cell = i[:, 0] * (shape[1] - 1) + i[:, 1]
    zs = np.arange(z0, z1 + EVERY, EVERY)
    order = np.argsort(p[:, 0], kind="stable")
    zo = p[order, 0]

    def one(z):
        k = order[np.searchsorted(zo, z - 1.5 * EVERY):np.searchsorted(zo, z + 1.5 * EVERY)]
        if len(k) < 100:
            return None
        return _level(shape, cell[k], w[k] * (1 - np.abs(p[k, 0] - z) / (1.5 * EVERY)), n[k], t[k], G[k], g[k], wraps.flat)
    with ThreadPoolExecutor(threads) as ex:
        R = list(ex.map(one, zs))
    good = [k for k, v in enumerate(R) if v is not None]
    if not good:
        return Frame(wraps.axis)
    field = np.zeros((len(zs), *shape))
    yy, xx = lo[0] + STEP * np.arange(shape[0]), lo[1] + STEP * np.arange(shape[1])
    grid = np.stack(np.meshgrid(yy, xx, indexing="ij"), -1).reshape(-1, 2)
    before = None
    for k in good:  # every height is known up to a constant: the same place keeps its angle from one to the next
        u, W, _, _ = R[k]
        seen = np.zeros(shape, bool)
        seen[:-1, :-1] = W > 0
        if before is None:
            u = u - np.median(u[seen])
            base = u
        else:
            both = seen & before[1]
            here = angle_of(np.concatenate([np.full((len(grid), 1), zs[k]), grid], 1), wraps.axis).reshape(shape)
            e = here + u - before[2] - before[0]
            u = u - np.angle(np.exp(1j * e[both]).mean())
        here = angle_of(np.concatenate([np.full((len(grid), 1), zs[k]), grid], 1), wraps.axis).reshape(shape)
        before = (u, seen, here)
        field[k] = u
    for k in range(len(zs)):
        if R[k] is None:
            field[k] = field[good[int(np.abs(np.array(good) - k).argmin())]]
    field -= np.median(np.concatenate([field[k][:-1, :-1][R[k][1] > 0] for k in good]))
    forward = np.mean([R[k][2] for k in good])
    size = np.percentile(np.abs(np.concatenate([field[k][:-1, :-1][R[k][1] > 0] for k in good])), [50, 95])
    log(f"  angle along the wraps: {len(good)} heights, it grows along {forward:.1%} of the lines; corrected by {np.degrees(size[0]):.0f} degrees (median), {np.degrees(size[1]):.0f} (95 %)")
    return Frame(wraps.axis, zs, lo, field)
