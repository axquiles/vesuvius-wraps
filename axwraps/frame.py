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
TIE = 0.004               # how much a corner that is broken off counts, wrap by wrap (``_tips``)
BIN, FAR = np.radians(0.5), 20.0  # there a wrap is met twice at one angle: so far apart, voxels
ROUNDS = 3                # in which such corners are looked for,
CORNER, MANY = 150.0, 20  # the ends of the wraps that come to one corner are closer than so many voxels; and of so many corners at one height, the largest,
BETTER = 0.998            # those are taken that leave this part or less of the lines that are off the place of their wrap,
OFF = 4.0                 # by so many voxels (``off``)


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


def _corners(p, lo, shape):
    """The four nodes around points of a slice (y, x), and the weight of each."""
    b, c = np.clip((p[:, 0] - lo[0]) / STEP, 0, shape[0] - 1.001), np.clip((p[:, 1] - lo[1]) / STEP, 0, shape[1] - 1.001)
    j, k = b.astype(int), c.astype(int)
    b, c, q = b - j, c - k, j * shape[1] + k
    return np.stack([q, q + 1, q + shape[1], q + shape[1] + 1], 1), np.stack([(1 - b) * (1 - c), (1 - b) * c, b * (1 - c), b * c], 1)


def _tips(p, n, w, q, r):
    """Where a sheet turns back at a corner that is broken off, nothing says how far it is from one end to the other: all the lines run towards the corner or away from it, and the two sides, back to
    back, get the same angles. Then a wrap is met twice over a stretch of the angle, with its faces the other way round. Going along the wrap the side comes first that is there alone before that
    stretch; the other one begins where the first ends. ``q``: the angle that every line has now, counted on from wrap to wrap; ``r``: how far from the axis its wrap goes.
    Returns the two ends of every such break (y, x), what is there now between their angles, and what should be: their distance, as an angle; and how much it counts."""
    b = np.floor(q / BIN).astype(np.int64)
    first = b.min() - 20
    b -= first
    m = int(b.max()) + 21
    S = lambda v: np.bincount(b, w * v, m)
    W = np.maximum(np.bincount(b, w, m), 1e-9)
    y, x = S(p[:, 0]) / W, S(p[:, 1]) / W
    wide = np.sqrt(np.maximum(S((p[:, 0] - y[b]) ** 2 + (p[:, 1] - x[b]) ** 2) / W, 0))
    N = np.stack([S(n[:, 0]), S(n[:, 1])], 1)
    twice = nd.binary_closing(np.pad((wide > FAR) & (np.linalg.norm(N, axis=1) < 0.7 * W), 8), np.ones(9))[8:-8]
    l, k = nd.label(twice)
    order = np.argsort(b, kind="stable")
    bo, out = b[order], []
    for (s,) in nd.find_objects(l):
        if s.stop - s.start < 5 or s.start < 10 or s.stop + 10 > m:
            continue
        before, after = N[s.start - 10:s.start].sum(0), N[s.stop:s.stop + 10].sum(0)
        u, v = np.linalg.norm(before), np.linalg.norm(after)
        if min(u, v) < 0.02 * W[s].sum() or before @ after > -0.2 * u * v:
            continue
        i = order[np.searchsorted(bo, s.start - 4):np.searchsorted(bo, s.stop + 4)]
        one = n[i] @ before / u > n[i] @ after / v
        a, c = i[one], i[~one]
        if min(w[a].sum(), w[c].sum()) < 0.1 * w[i].sum():
            continue
        a, c = a[q[a] >= np.quantile(q[a], 0.9)], c[q[c] <= np.quantile(q[c], 0.1)]
        ends = [np.average(p[e], axis=0, weights=w[e]) for e in (a, c)]
        now = np.average(q[c], weights=w[c]) - np.average(q[a], weights=w[a])
        out.append((*ends[0], *ends[1], now, np.linalg.norm(ends[1] - ends[0]) / np.average(r[i], weights=w[i]), 1.0))
    return np.array(out, float).reshape(-1, 7)


def _apart(t):
    """The breaks that ``_tips`` found in a slice, corner by corner, the largest first."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    if not len(t):
        return []
    near = np.maximum(*(np.linalg.norm(t[:, None, a:a + 2] - t[None, :, a:a + 2], axis=2) for a in (0, 2))) < CORNER
    k, l = connected_components(csr_matrix(near), directed=False)
    return sorted((t[l == a] for a in range(k)), key=len, reverse=True)[:MANY]


def _level(shape, cell, w, n, t, G, g, flat=False, lo=None, ties=()):
    """One height: what gives the correction at the nodes of a grid of ``shape``, from lines in ``cell`` with weight ``w``, direction across ``n`` and
    along ``t``, gradient of the angle seen from the axis ``G`` and expected growth along the sheet ``g`` (up to a factor; in a ``flat`` piece,
    which no line goes round, there is nothing that would tell the factor, and it is 1). ``ties``: the broken corners that ``_tips`` found.
    What comes back takes more of them, to try them out, and need not solve all of it again for that."""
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

    def pulls(ties):
        """The nodes at the two ends of every break, how they share in the difference between them, and how much it counts."""
        (i0, w0), (i1, w1) = (_corners(ties[:, q], lo, shape) for q in (slice(0, 2), slice(2, 4)))
        at = np.concatenate([i0, i1], 1)
        return at, np.concatenate([-w0, w1], 1), TIE * ties[:, 6] * size[at[:, 0] // v * (v - 1) + np.minimum(at[:, 0] % v, v - 2)]
    more = [0.0, 0.0]
    if len(ties):
        at, by, heavy = pulls(ties)
        I += [np.repeat(at, 8, 1).ravel()]
        J += [np.tile(at, (1, 8)).ravel()]
        V += [((heavy[:, None] * by)[:, :, None] * by[:, None, :]).ravel()]
        more = [np.bincount(at.ravel(), ((heavy * q)[:, None] * by).ravel(), N) for q in (-ties[:, 4], ties[:, 5])]
    M = csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(N, N)) + csc_matrix((np.full(N, 1e-9), (range(N), range(N))), shape=(N, N))
    lu = splu(M)
    right = lambda f: sum(np.bincount(node[:, a], f[0] * dy[a] + f[1] * dx[a], N) for a in range(4))
    free, moves = np.stack([lu.solve(right(f) + e) for f, e in zip((fixed, grown), more)], 1), {}
    slope = lambda u: ((t[:, 0] * (u[node] @ dy)[cell]) + t[:, 1] * (u[node] @ dx)[cell])

    def solve(ties=()):
        d = free
        if len(ties):  # how the nodes move when the two ends of a break are drawn apart is found once, and the pulls are such that all of them hold together
            at, by, heavy = pulls(ties)
            for i, b, key in zip(at, by, map(bytes, ties[:, :4])):
                if key not in moves:
                    moves[key] = lu.solve(np.bincount(i, b, N))
            Z = np.stack([moves[key] for key in map(bytes, ties[:, :4])], 1)
            apart = lambda q: (q[at] * by[:, :, None]).sum(1)
            d = free + Z @ np.linalg.solve(apart(Z) + np.diag(1 / heavy), np.stack([-ties[:, 4], ties[:, 5]], 1) - apart(free))
        # the factor of ``g`` for which the lines, on average, are neither stretched nor squeezed
        k = w * norm[cell] * g
        c = 1.0 if flat else float((k * (slope(d[:, 0]) + along)).sum() / max((k * (g - slope(d[:, 1]))).sum(), 1e-12))
        u = d[:, 0] + c * d[:, 1]
        return u.reshape(shape), W.reshape(h - 1, v - 1), float(np.average(slope(u) + along > 0, weights=w)), c
    return solve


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

    def level(z, ties=()):
        k = order[np.searchsorted(zo, z - 1.5 * EVERY):np.searchsorted(zo, z + 1.5 * EVERY)]
        if len(k) < 100:
            return lambda ties=(): None
        return _level(shape, cell[k], w[k] * (1 - np.abs(p[k, 0] - z) / (1.5 * EVERY)), n[k], t[k], G[k], g[k], wraps.flat, lo, ties)

    def tips(z, found):
        k = order[np.searchsorted(zo, z - 0.75 * EVERY):np.searchsorted(zo, z + 0.75 * EVERY)]
        if found is None or len(k) < 100:
            return np.zeros((0, 7))
        at = lambda q: (lambda i, b: (found[0].ravel()[i] * b).sum(1))(*_corners(q, lo, shape))
        q = _tips(p[k, 1:], n[k], w[k], angle_of(p[k], wraps.axis) + at(p[k, 1:]) + 2 * np.pi * wraps.sense * num[k], around[num[k]])
        q[:, 4] -= at(q[:, 2:4]) - at(q[:, :2])  # the part of the difference that the correction cannot change
        return q

    def off(z, found):
        """The part of the lines of a height that are not where the others of their wrap are at their angle: a wrap that is met twice, or an angle that does not follow it."""
        k = order[np.searchsorted(zo, z - EVERY / 2):np.searchsorted(zo, z + EVERY / 2)]
        if found is None or len(k) < 100:
            return 0.0
        i, b = _corners(p[k, 1:], lo, shape)
        q = angle_of(p[k], wraps.axis) + (found[0].ravel()[i] * b).sum(1) + 2 * np.pi * wraps.sense * num[k]
        q = np.floor(q / (BIN / 2)).astype(np.int64) * 100 + ((p[k, 0] - z + EVERY) // 16).astype(np.int64)
        i = np.unique(q, return_inverse=True)[1]
        W = np.bincount(i, w[k])
        d = p[k, 1:] - np.stack([np.bincount(i, w[k] * p[k, a]) / W for a in (1, 2)], 1)[i]
        return float(w[k][np.abs((d * n[k]).sum(1)) > OFF].sum() / w[k].sum())

    def beside(T):
        half = [q * np.array([1, 1, 1, 1, 1, 1, 0.5]) for q in T]  # those of the heights above and below count half, so that the angle does not jump from one height to the next
        return [np.concatenate([half[k - 1] if k else T[k][:0], T[k], half[k + 1] if k + 1 < len(T) else T[k][:0]]) for k in range(len(T))]

    def choose(z, found, have):
        """Of the corners found at one height, those that bring its lines to the place of their wrap. In a crumpled scroll much looks like a corner that is none."""
        out, left, new = np.zeros((0, 7)), off(z, found), _apart(tips(z, found))
        solve = level(z, have) if new else None
        for q in new:
            e = off(z, solve(np.concatenate([out, q])))
            if e < BETTER * left:
                out, left = np.concatenate([out, q]), e
        return out
    score = lambda R: np.convolve(np.pad(list(ex.map(off, zs, R)), 1, mode="edge"), [0.25, 0.5, 0.25], "valid")  # each height with those next to it
    with ThreadPoolExecutor(threads) as ex:
        one = lambda z, ties: level(z, ties)()
        T = [np.zeros((0, 7))] * len(zs)
        R = list(ex.map(one, zs, T))
        left = first = np.zeros(len(zs)) if wraps.flat else score(R)
        for _ in range(0 if wraps.flat else ROUNDS):
            new = list(ex.map(choose, zs, R, beside(T)))
            if not sum(map(len, new)):
                break
            both = [np.concatenate(q) for q in zip(T, new)]
            R = list(ex.map(one, zs, beside(both)))
            good = score(R) < left  # seen together with the heights above and below
            back = np.array([len(q) > 0 for q in new]) & ~good
            T = [t if b else q for t, q, b in zip(T, both, back)]
            again = np.flatnonzero(nd.binary_dilation(back))
            for k, q in zip(again, ex.map(one, zs[again], [beside(T)[k] for k in again])):
                R[k] = q
            left = score(R)
        broken = sum(map(len, T))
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
    log(f"  angle along the wraps: {len(good)} heights, it grows along {forward:.1%} of the lines; corrected by {np.degrees(size[0]):.0f} degrees (median), {np.degrees(size[1]):.0f} (95 %)"
        + (f"; {broken / len(good):.0f} wraps in every slice come to a corner that is broken off: with that {np.mean(left):.1%} of the lines are off the place of their wrap, {np.mean(first):.1%} without" if broken else ""))
    return Frame(wraps.axis, zs, lo, field)
