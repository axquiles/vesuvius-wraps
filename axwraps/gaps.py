"""Filling the gaps of the sheets along the grain.

Where the line of a wrap is not seen, its sheet still has to follow the layers of the papyrus, and the scan shows which way they run
(``grain.Directions``). The tables of the wraps, one after the other, are a single long strip: the sheet as if it were unrolled. Every node of the
strip may move across the wraps, by ``s`` voxels. We look for the ``s`` for which

* the nodes where a line is seen stay where they are, and
* every step from one node to the next, along the wrap or down, is perpendicular to the direction across the layers there,

by linear least squares, with conjugate gradients. Where no direction is known, a step keeps the shape that the wraps next to it gave it.

In a gap there are usually some scraps of the line left, too small or too loose to count as seen. ``pull``, at the very end, draws the sheet to them."""
from __future__ import annotations

import time

import numpy as np
from numba import njit, prange
from scipy import ndimage as nd

from .grain import SLAB, Directions, _across

STEP = 0.3        # an error of one voxel in a step counts for this, against 1 for the place of a line that is seen
SAME = 0.003      # and a change in the shape of the first guess, for this
AT_ONCE = 16      # wraps in one strip
FULL = 60         # voxels of a line that fills its place in the table
ASIDE = 0.05      # strength with which a place follows each of the two wraps next to it, against 1 for each of the four places around
# The strength of a line that fills its place, and how far (voxels) from where the places around would have the sheet it is down to a quarter: nearer and
# nearer, to settle on one line; and looser in the end, so as not to jump from line to line
PULL = (300, 16), (300, 10), (300, 6), (30, 6)
SWEEPS = 40       # over the whole table, for each of these


@njit(parallel=True, cache=True)
def _read(X, Y, scale, origin, z, y, x, uy, ux, out):
    """The direction across the layers at every point, to the side of ``u``, and how much the maps agree on it (0-1)."""
    for k in prange(len(z)):
        out[k] = _across(X, Y, (z[k] + 0.5) / scale - 0.5 - origin[0], (y[k] + 0.5) / scale - 0.5 - origin[1], (x[k] + 0.5) / scale - 0.5 - origin[2], 0.0, uy[k], ux[k])


@njit(inline="always")
def _step(P, u, N, ok, i, j, k, l, out):
    """The equation of the step from a node to the next one, (k, l): ``b * s[next] - a * s[here] = c``."""
    if not (ok[i, j] and ok[k, l]) or min(N[i, j, 3], N[k, l, 3]) <= 0.5:
        return
    n0, n1, n2 = N[i, j, 0] + N[k, l, 0], N[i, j, 1] + N[k, l, 1], N[i, j, 2] + N[k, l, 2]
    h = np.sqrt(n0 * n0 + n1 * n1 + n2 * n2) + 1e-9
    a, b = (n1 * u[0, i, j] + n2 * u[1, i, j]) / h, (n1 * u[0, k, l] + n2 * u[1, k, l]) / h
    if min(a, b) > 0.5:
        w = np.sqrt(STEP)
        out[0, i, j], out[1, i, j] = w * a, w * b
        out[2, i, j] = w * (n0 * (P[0, i, j] - P[0, k, l]) + n1 * (P[1, i, j] - P[1, k, l]) + n2 * (P[2, i, j] - P[2, k, l])) / h


@njit(parallel=True, cache=True)
def _steps(P, u, N, ok, right, down):
    """All the steps, along the strip and down: a, b and c of each."""
    f, c = ok.shape
    for i in prange(f):
        for j in range(c):
            if j + 1 < c:
                _step(P, u, N, ok, i, j, i, j + 1, right)
            if i + 1 < f:
                _step(P, u, N, ok, i, j, i + 1, j, down)


@njit(parallel=True, cache=True, fastmath=True)
def _apply(s, out, seen, right, down):
    f, c = s.shape
    for i in prange(f):
        for j in range(c):
            t = seen[i, j] * s[i, j]
            if j + 1 < c:
                t -= right[0, i, j] * (right[1, i, j] * s[i, j + 1] - right[0, i, j] * s[i, j]) + SAME * (s[i, j + 1] - s[i, j])
            if j:
                t += right[1, i, j - 1] * (right[1, i, j - 1] * s[i, j] - right[0, i, j - 1] * s[i, j - 1]) + SAME * (s[i, j] - s[i, j - 1])
            if i + 1 < f:
                t -= down[0, i, j] * (down[1, i, j] * s[i + 1, j] - down[0, i, j] * s[i, j]) + SAME * (s[i + 1, j] - s[i, j])
            if i:
                t += down[1, i - 1, j] * (down[1, i - 1, j] * s[i, j] - down[0, i - 1, j] * s[i - 1, j]) + SAME * (s[i, j] - s[i - 1, j])
            out[i, j] = t


@njit(parallel=True, cache=True, fastmath=True)
def _dot(a, b):
    t = 0.0
    for i in prange(a.shape[0]):
        q = 0.0
        for j in range(a.shape[1]):
            q += np.float64(a[i, j]) * b[i, j]
        t += q
    return t


@njit(parallel=True, cache=True, fastmath=True)
def _move(s, r, p, q, k):
    for i in prange(s.shape[0]):
        for j in range(s.shape[1]):
            s[i, j] += k * p[i, j]
            r[i, j] -= k * q[i, j]


@njit(parallel=True, cache=True, fastmath=True)
def _turn(p, r, diag, k):
    for i in prange(p.shape[0]):
        for j in range(p.shape[1]):
            p[i, j] = r[i, j] / diag[i, j] + k * p[i, j]


def _solve(seen, right, down, steps=400):
    r, diag = np.zeros(seen.shape, np.float32), seen + 1e-6
    for q, here, there in ((right, np.s_[:, :-1], np.s_[:, 1:]), (down, np.s_[:-1], np.s_[1:])):
        a, b, c = (v[here] for v in q)
        r[here] -= a * c
        r[there] += b * c
        diag[here] += a * a + SAME
        diag[there] += b * b + SAME
    s, q, p = np.zeros_like(r), np.zeros_like(r), r / diag
    e = _dot(r, p)
    least = 1e-6 * e
    for _ in range(steps):
        if e <= least:
            break
        _apply(p, q, seen, right, down)
        _move(s, r, p, q, np.float32(e / _dot(p, q)))
        new = _dot(r, r / diag)
        _turn(p, r, diag, np.float32(new / e))
        e = new
    return s


def _strip(A, sense):
    """wrap x height x angle -> height x length: past the last angle of a wrap comes the next one."""
    return np.ascontiguousarray((A[::-1] if sense < 0 else A).transpose(1, 0, 2).reshape(A.shape[1], -1))


def fill(R, V, usable, wraps, zc, directions, whole=True, log=print):
    """Move the nodes of the tables ``R`` (x and y seen from the axis: wrap x height x angle, already filled with a first guess) in place. ``V``: where a line
    is seen; ``usable``: height x angle; ``zc``: the heights; ``whole``: the tables hold the whole turn (else every wrap is a strip of its own)."""
    t0, sense = time.time(), wraps.sense
    ex, ey = (q[:, None] for q in wraps.axis(zc))
    n, moved, m = len(V), [], AT_ONCE if whole else 1
    for k in range(0, n, m):
        s = slice(k, min(k + m, n))
        near = slice(max(k - 1, 0), min(k + m + 1, n))
        # across the wraps: from the one inside to the one outside
        u = np.stack([np.gradient(q[near], axis=0)[s.start - near.start:][:s.stop - s.start] for q in R[::-1]])
        for q in u.reshape(-1, *u.shape[2:]):
            nd.gaussian_filter(q, 3, output=q, mode="nearest")
        u /= np.hypot(*u) + 1e-9
        u = np.stack([_strip(q, sense) for q in u]).astype(np.float32)
        x, y = (_strip(q[s], sense) for q in R)
        P = np.stack([np.repeat(zc[:, None], x.shape[1], 1), y + ey, x + ex]).astype(np.float32)
        N = np.zeros((*x.shape, 4), np.float32)
        for z, X, Y, origin in directions.slabs(directions.across, P.min((1, 2)), P.max((1, 2)), 8):
            i = np.flatnonzero((zc >= z) & (zc < z + SLAB))
            if len(i):
                i = slice(i[0], i[-1] + 1)
                _read(X, Y, directions.scale, origin, *(q[i].ravel() for q in P), *(q[i].ravel() for q in u), N[i].reshape(-1, 4))
        right, down = (np.zeros((3, *x.shape), np.float32) for _ in range(2))
        ok, seen = np.tile(usable, (1, s.stop - s.start)), _strip(V[s], sense)
        _steps(P, u, N, ok, right, down)
        t = _solve(seen.astype(np.float32), right, down)
        moved.append(np.abs(t[ok & ~seen]))
        for q, d in zip(R, u[::-1]):
            d = (t * d).reshape(len(zc), s.stop - s.start, -1).transpose(1, 0, 2)
            q[s] += d[::-1] if sense < 0 else d
    moved = np.concatenate(moved)
    if len(moved):
        log(f"  the gaps follow the direction of the layers: moved by {np.median(moved):.0f} voxels (median), {np.percentile(moved, 95):.0f} (95 %), {time.time() - t0:.0f} s")
    return R


@njit(inline="always")
def _outwards(X, Y, n, i, j):
    """Unit vector (x, y) from the wrap inside to the one outside."""
    a, b = max(n - 1, 0), min(n + 1, X.shape[0] - 1)
    x, y = X[b, i, j] - X[a, i, j], Y[b, i, j] - Y[a, i, j]
    h = np.sqrt(x * x + y * y)
    if h < 1:
        x, y = X[n, i, j], Y[n, i, j]
        h = np.sqrt(x * x + y * y) + 1e-6
    return x / h, y / h


@njit(parallel=True, cache=True)
def _beside(X, Y, at, u, w):
    """How far out every line is from the sheet of its wrap."""
    nz, na = X.shape[1:]
    s = np.empty(len(at), np.float32)
    for k in prange(len(at)):
        n, i, j = at[k] // (nz * na), at[k] // na % nz, at[k] % na
        x, y = _outwards(X, Y, n, i, j)
        s[k] = (u[k] - X[n, i, j]) * x + (w[k] - Y[n, i, j]) * y
    return s


@njit(parallel=True, cache=True, fastmath=True)
def _draw(D, free, at, s, strength, rows, reach, sense):
    """Every free place goes to the mean of the places around it, of the wraps next to it and of the lines of its own wrap, which count less the
    farther they are from the mean of the others (red and black). ``D``: how far out each place moves; ``s``: how far out the lines are; ``rows``:
    where the lines of every row of the table begin; ``sense``: past the last angle of a wrap comes the next one (0: nothing does)."""
    nn, nz, na = D.shape
    for it in range(2 * SWEEPS):
        for n in prange(nn):
            before, after = n - sense, n + sense
            for i in range(nz):
                row = n * nz + i
                e, end, first = rows[row], rows[row + 1], row * na
                for j in range((n + i + it) % 2, na, 2):
                    if not free[n, i, j]:
                        continue
                    t = m = 0.0
                    if i > 0:
                        t += D[n, i - 1, j]
                        m += 1
                    if i < nz - 1:
                        t += D[n, i + 1, j]
                        m += 1
                    if j > 0:
                        t += D[n, i, j - 1]
                        m += 1
                    elif sense and 0 <= before < nn:
                        t += D[before, i, na - 1]
                        m += 1
                    if j < na - 1:
                        t += D[n, i, j + 1]
                        m += 1
                    elif sense and 0 <= after < nn:
                        t += D[after, i, 0]
                        m += 1
                    if n > 0:
                        t += ASIDE * D[n - 1, i, j]
                        m += ASIDE
                    if n < nn - 1:
                        t += ASIDE * D[n + 1, i, j]
                        m += ASIDE
                    while e < end and at[e] < first + j:
                        e += 1
                    ahead, near = 1.5, t / m
                    while e < end and at[e] == first + j:
                        r = (s[e] - near) / reach
                        k = strength[e] / (1 + r * r) ** 2
                        t += k * s[e]
                        m += k
                        ahead = 1.0
                        e += 1
                    D[n, i, j] += ahead * (t / m - D[n, i, j])


@njit(parallel=True, cache=True)
def _shift(X, Y, D):
    nn, nz, na = D.shape
    for i in prange(nz):
        x, y = np.zeros((nn, na), np.float32), np.zeros((nn, na), np.float32)
        for n in range(nn):
            for j in range(na):
                if D[n, i, j] != 0:
                    x[n, j], y[n, j] = _outwards(X, Y, n, i, j)
        for n in range(nn):
            for j in range(na):
                X[n, i, j] += D[n, i, j] * x[n, j]
                Y[n, i, j] += D[n, i, j] * y[n, j]


def pull(R, V, usable, *lines, sense=0, log=print):
    """Draw what was filled in to the lines of its own wrap that pass close to it, in place. ``lines``: one group or more of them, each with ``at``, ``c``, ``u`` and ``w``: their place
    in the table, their voxels, and where they are seen from the axis; ``sense``: see ``_draw``."""
    t0, (nn, nz, na), free, some = time.time(), V.shape, ~V & usable, []
    for at, c, u, w in lines:
        k = np.flatnonzero(free.ravel()[at])
        some.append((at[k].astype(np.int64), np.minimum(c[k], FULL).astype(np.float32) / FULL, _beside(*R, at[k], u[k], w[k])))
    at, much, s = (np.concatenate(q) for q in zip(*some))
    k = np.argsort(at, kind="stable")
    at, much, s = at[k], much[k], s[k]
    rows = np.searchsorted(at, np.arange(nn * nz + 1, dtype=np.int64) * na)
    D = np.zeros(V.shape, np.float32)
    for strength, reach in PULL:
        _draw(D, free, at, s, strength * much, rows, float(reach), sense)
    _shift(*R, D)
    if len(at):
        log(f"  the gaps are drawn to the scraps of their lines: moved by {np.percentile(np.abs(D[free]), 95):.0f} voxels (95 %), {time.time() - t0:.0f} s")
    return R
