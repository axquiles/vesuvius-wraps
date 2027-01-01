"""The least absolute deviations of ``solve.py``, for millions of patches at once.

Every round is a set of linear equations, in which a patch only knows its neighbours. Conjugate gradients pass on what is known from neighbour to neighbour, one step at a
time, and a sheet is thousands of patches long: in a large scroll they stop before what is known at one end has reached the other, and whole stretches of many sheets keep a
number that is off by one, though the right one costs less. So the patches are put together, those that are tied the most first, two or three at a time, the groups into larger
ones, and so on, until about a thousand are left that are solved at once; what comes out is handed back down, level by level (aggregation multigrid, with two steps of
conjugate gradients on every level: Notay, "An aggregation-based algebraic multigrid method", 2010). Ten steps are enough then, however large the scroll."""
from __future__ import annotations

import numpy as np
from numba import get_num_threads, njit, prange
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from .solve_cpu import _relations_of, _state

ROUNDS = 24                       # of the least absolute deviations
JOIN, SMALL, MOST, ONCE = 1, 1500, 6000, 20000  # times that the patches are joined, two or three at a time, for the next level; the last level has so many; never more than this; and levels
                                                # smaller than the last number are gone through once and not twice
ALONE = 0.1                       # nobody is joined with a neighbour that ties it less than this part of what the one that ties it most does
FIRST, SECOND = 1 / (1.25 + 0.5303), 1 / (1.25 - 0.5303)  # two steps of Chebyshev's, for what changes from neighbour to neighbour
TOLERANCE, STEPS, AGAIN = 1e-5, 60, 4  # of the equations of a round; and the groups are chosen again after so many rounds
NARROWER, MARGIN = 0.7, 0.0005    # see ``least_absolute``
PULL = 0.03                       # of every relation, towards what it prefers
KEPT, HALF, LEAST = 4.0, 0.5, 1e-7  # see ``whole``: relations kept to within so many margins tie two patches for good; the margin gets smaller by this much in every round, down to this;
BETWEEN, TIMES, CUTS = 5, 3, 48     # so many rounds before they are joined again; so many times; and the places tried when rounding


@njit(cache=True)
def _mix(a, b):
    """A number that looks like any other, but always the same for the same two patches."""
    a, b = (a, b) if a < b else (b, a)
    h = np.uint64(a) * np.uint64(0x9E3779B97F4A7C15) ^ np.uint64(b) * np.uint64(0xC2B2AE3D27D4EB4F)
    h ^= h >> np.uint64(29)
    h *= np.uint64(0xBF58476D1CE4E5B9)
    return h ^ (h >> np.uint64(32))


@njit(parallel=True, cache=True)
def _join(start, other, val):
    """Everyone with the neighbour that ties it most, if that is mutual; who is left over joins the group of its strongest neighbour. The group of each, and how many there are."""
    n = len(start) - 1
    mate, best, most = np.full(n, -1, np.int32), np.empty(n, np.int32), np.empty(n, np.float32)
    for u in prange(n):
        m = np.float32(0)
        for q in range(start[u], start[u + 1]):
            m = max(m, val[q])
        most[u] = m
    for _ in range(5):
        for u in prange(n):
            best[u] = -1
            if mate[u] >= 0:
                continue
            top, at, h = np.float32(0), -1, np.uint64(0)
            for q in range(start[u], start[u + 1]):
                t = other[q]
                if mate[t] >= 0 or val[q] < top or val[q] < ALONE * most[u] or val[q] < ALONE * most[t] or t == u or val[q] <= 0:
                    continue
                k = _mix(u, t)
                if val[q] > top or k > h:
                    top, at, h = val[q], t, k
            best[u] = at
        for u in prange(n):
            if mate[u] < 0 and best[u] >= 0 and best[best[u]] == u:
                mate[u] = best[u]
    for u in prange(n):
        best[u] = -1
        if mate[u] < 0:
            top = np.float32(0)
            for q in range(start[u], start[u + 1]):
                t = other[q]
                if t != u and mate[t] >= 0 and val[q] > top and val[q] >= ALONE * most[u]:
                    top, best[u] = val[q], t
    group, k = np.empty(n, np.int32), 0
    for u in range(n):
        if mate[u] > u or mate[u] < 0 and best[u] < 0:
            group[u] = k
            k += 1
    for u in range(n):
        if 0 <= mate[u] < u:
            group[u] = group[mate[u]]
    for u in range(n):
        if mate[u] < 0 and best[u] >= 0:
            group[u] = group[best[u]]
    return group, k


@njit(cache=True)
def _members(group, k):
    first = np.zeros(k + 1, np.int64)
    for g in group:
        first[g + 1] += 1
    first = np.cumsum(first)
    at, who = first[:-1].copy(), np.empty(len(group), np.int32)
    for u in range(len(group)):
        who[at[group[u]]] = u
        at[group[u]] += 1
    return first, who


@njit(parallel=True, cache=True)
def _between(start, other, val, own, group, first, who, parts):
    """The ties between the groups: the sum of those between their members."""
    k = len(first) - 1
    room, size, mine = np.zeros(k + 1, np.int64), np.zeros(k + 1, np.int64), np.zeros(k, np.float64)
    for g in prange(k):
        s = 0
        for m in range(first[g], first[g + 1]):
            s += start[who[m] + 1] - start[who[m]]
        room[g + 1] = s
    room = np.cumsum(room)
    to, much = np.empty(room[k], np.int32), np.empty(room[k], np.float32)
    for c in prange(parts):
        seen = np.full(k, -1, np.int64)
        for g in range(k * c // parts, k * (c + 1) // parts):
            b = e = room[g]
            for m in range(first[g], first[g + 1]):
                u = who[m]
                mine[g] += own[u]
                for q in range(start[u], start[u + 1]):
                    h = group[other[q]]
                    if h == g:
                        continue
                    p = seen[h]
                    if p < b:
                        seen[h], to[e], much[e] = e, h, val[q]
                        e += 1
                    else:
                        much[p] += val[q]
            size[g + 1] = e - b
    begin = np.cumsum(size)
    o, v = np.empty(begin[k], np.int32), np.empty(begin[k], np.float32)
    for g in prange(k):
        for q in range(size[g + 1]):
            o[begin[g] + q], v[begin[g] + q] = to[room[g] + q], much[room[g] + q]
    return begin, o, v, mine


@njit(parallel=True, cache=True)
def _diagonal(start, val, own):
    d = np.empty(len(own), np.float64)
    for u in prange(len(own)):
        s = own[u]
        for q in range(start[u], start[u + 1]):
            s += np.float64(val[q])
        d[u] = s
    return d


@njit(parallel=True, cache=True)
def _times(start, other, val, diag, x, y):
    """y = A x; returns x . y."""
    s = 0.0
    for u in prange(len(x)):
        a = diag[u] * x[u]
        for q in range(start[u], start[u + 1]):
            a -= val[q] * x[other[q]]
        y[u] = a
        s += a * x[u]
    return s


@njit(parallel=True, cache=True)
def _left(start, other, val, diag, x, b, r):
    """r = b - A x."""
    for u in prange(len(x)):
        a = b[u] - diag[u] * x[u]
        for q in range(start[u], start[u + 1]):
            a += val[q] * x[other[q]]
        r[u] = a


@njit(parallel=True, cache=True)
def _step(x, w, r, diag):
    for u in prange(len(x)):
        x[u] += w * r[u] / diag[u]


@njit(parallel=True, cache=True)
def _dot(x, y):
    s = 0.0
    for u in prange(len(x)):
        s += x[u] * y[u]
    return s


@njit(parallel=True, cache=True)
def _size(r, diag):
    s = 0.0
    for u in prange(len(r)):
        s += r[u] * r[u] / diag[u]
    return np.sqrt(s)


@njit(parallel=True, cache=True)
def _mixed(x, a, p, b, q):
    """x = a p + b q."""
    for u in prange(len(x)):
        x[u] = a * p[u] + b * q[u]


@njit(parallel=True, cache=True)
def _down(first, who, r, b):
    for g in prange(len(b)):
        s = 0.0
        for m in range(first[g], first[g + 1]):
            s += r[who[m]]
        b[g] = s


@njit(parallel=True, cache=True)
def _up(group, e, x):
    for u in prange(len(x)):
        x[u] += e[group[u]]


class Levels:
    """From every patch on its own to a few hundred groups of them."""

    def __init__(self, start, other):
        self.start, self.other, self.groups = start, other, None

    def choose(self, val, own):
        """Which patches go together, by how much they are tied now."""
        self.groups, parts, A = [], 2 * get_num_threads(), (self.start, self.other, val, own)
        tied = lambda A: np.count_nonzero(np.diff(A[0]))  # the others hang together with nothing
        while tied(A) > SMALL:
            n, whole = tied(A), None
            for _ in range(JOIN):
                g, k = _join(*A[:3])
                A = _between(*A, g, *_members(g, k), parts)
                whole = g if whole is None else g[whole]
            self.groups.append((whole, *_members(whole, k)))
            if tied(A) > 0.8 * n:
                break

    def fill(self, val, own):
        """How much they are tied, on every level."""
        self.A, parts = [(self.start, self.other, val, _diagonal(self.start, val, own))], 2 * get_num_threads()
        for group in self.groups:
            *A, own = _between(*self.A[-1][:3], own, *group, parts)
            self.A.append((*A, _diagonal(A[0], A[2], own)))
        start, other, val, diag = self.A[-1]
        self.tied, self.last = np.flatnonzero(np.diff(start)), None
        n = len(self.tied)
        if n <= MOST:
            at = np.zeros(len(diag), np.int64)
            at[self.tied] = np.arange(n)
            rows = at[np.repeat(np.arange(len(diag)), np.diff(start))]
            self.last = np.linalg.inv(np.diag(diag[self.tied]) - csr_matrix((val.astype(np.float64), (rows, at[other])), (n, n)).toarray())  # (two patches can have several relations)

    def cycle(self, k, b):
        """Roughly what solves the equations of level ``k``."""
        A = self.A[k]
        if k == len(self.groups):
            x = b / A[3]
            if self.last is not None:
                x[self.tied] = self.last @ b[self.tied]
            return x
        x, r, (group, first, who) = np.zeros(len(b)), np.empty(len(b)), self.groups[k]
        for w in (FIRST, SECOND):
            _left(*A, x, b, r)
            _step(x, w, r, A[3])
        _left(*A, x, b, r)
        c = np.empty(len(first) - 1)
        _down(first, who, r, c)
        _up(group, self.twice(k + 1, c), x)
        for w in (SECOND, FIRST):
            _left(*A, x, b, r)
            _step(x, w, r, A[3])
        return x

    def twice(self, k, b):
        """Two steps of conjugate gradients on level ``k``, each with all the levels below."""
        p = self.cycle(k, b)
        if len(b) < ONCE:
            return p
        Ap, r = np.empty(len(b)), np.empty(len(b))
        pp, pb = _times(*self.A[k], p, Ap), _dot(p, b)
        if pp <= 0:
            return p
        _mixed(r, 1.0, b, -pb / pp, Ap)
        if _dot(r, r) > 0.0625 * _dot(b, b):
            q = self.cycle(k, r)
            Aq = np.empty(len(b))
            qq, pq, qr = _times(*self.A[k], q, Aq), _dot(q, Ap), _dot(q, r)
            rest = qq - pq * pq / pp
            if rest > 1e-14 * qq:
                _mixed(p, pb / pp - pq * qr / (pp * rest), p, qr / rest, q)
                return p
        _mixed(p, pb / pp, p, 0.0, p)
        return p

    def solve(self, b, x, tolerance=TOLERANCE, most=STEPS):
        """Changes ``x`` until A x = b; returns the steps that it took."""
        A, n = self.A[0], len(b)
        r, Ap, p, zr = np.empty(n), np.empty(n), None, 1.0
        _left(*A, x, b, r)
        end = tolerance * _size(b, A[3]) + 1e-12
        for k in range(most):
            if _size(r, A[3]) < end:
                return k
            z = self.cycle(0, r)
            new = _dot(z, r)
            if p is None:
                p = z
            else:
                _mixed(p, 1.0, z, max(new - _dot(z, old), 0.0) / zr, p)  # (the levels do not do exactly the same every time)
            a, old, zr = _dot(p, r) / max(_times(*A, p, Ap), 1e-300), r.copy(), new
            _mixed(x, 1.0, x, a, p)
            _mixed(r, 1.0, r, -a, Ap)
        return most


@njit(parallel=True, cache=True)
def _fill(start, rel, v, t, val, b):
    for u in prange(len(b)):
        c = 0.0
        for q in range(start[u], start[u + 1]):
            k = rel[q]
            if k >= 0:
                c -= np.float64(v[k]) * t[k]
            else:
                k = ~k
                c += np.float64(v[k]) * t[k]
            val[q] = v[k]
        b[u] = c


@njit(parallel=True, cache=True)
def _weigh(x, i, j, lo, hi, pref, w, v, t, s):
    """Next weights ``v`` and targets ``t`` of the relations, given a solution. Leaving a range costs the same, but for a constant, as half of what it costs to be away from each
    of its two ends: written like that there is nothing to switch on and off at an end, where most of them are."""
    for k in prange(len(i)):
        r = x[j[k]] - x[i[k]]
        a, b, c = 0.5 / np.sqrt((r - lo[k]) ** 2 + s * s), 0.5 / np.sqrt((r - hi[k]) ** 2 + s * s), PULL / np.sqrt((r - pref[k]) ** 2 + s * s)
        v[k], t[k] = w[k] * (a + b + c), (a * lo[k] + b * hi[k] + c * pref[k]) / (a + b + c)


def least_absolute(n, i, j, lo, hi, pref, w, rounds=range(ROUNDS), x=None, log=lambda *_: None):
    """``MARGIN`` is how far from its value a relation still counts as kept, more or less. It has to be much smaller than one over the length of a sheet, in patches: where it is not,
    a wrap that does not fit is spread along thousands of contacts, a little on each, and costs next to nothing; then the rounding cuts it wherever that adds up to a half."""
    i, j, x = i.astype(np.int32), j.astype(np.int32), np.zeros(n) if x is None else x.astype(np.float64)
    lo, hi, pref, w = (np.ascontiguousarray(q).astype(np.float32) for q in (lo, hi, pref, w))
    start, rel, other = _relations_of(n, i, j)
    val, b, own = np.empty(len(rel), np.float32), np.empty(n), np.full(n, 1e-6)
    v, t = np.where(hi - lo < 0.01, w, 0.3 * w).astype(np.float32), pref.astype(np.float64)
    levels, chosen = Levels(start, other), None
    for k in rounds:
        if k:
            _weigh(x, i, j, lo, hi, pref, w, v, t, max(0.7 * NARROWER**k, MARGIN))
        _fill(start, rel, v, t, val, b)
        if chosen is None or k < 4 or k - chosen >= AGAIN:
            levels.choose(val, own)
            chosen = k
        levels.fill(val, own)
        steps = levels.solve(b, x)
        if k % 5 == 0 or k == rounds[-1]:
            log("  round {}: mean violation {:.4f}, broken relations {:.2%}; {} steps".format(k, *_state(x.astype(np.float32), i, j, lo, hi, w), steps))
    return x


def _together(x, i, j, lo, hi, pref, w, margin):
    """The patches (or groups) that a relation holds together by now, as one: where each of them goes, how many turns it is from the first one there, and the relations that are left,
    those that say the same about the same two groups added up."""
    r = x[j] - x[i]
    held = np.minimum(np.abs(r - lo), np.abs(r - hi)) < margin
    k, group = connected_components(csr_matrix((np.ones(held.sum(), np.int8), (i[held], j[held])), (len(x), len(x))), directed=False)
    first = np.full(k, -1, np.int64)
    first[group[::-1]] = np.arange(len(x))[::-1]
    turns = np.round(x - x[first][group]).astype(np.int64)
    a, b = group[i], group[j]
    s = a != b
    t = (turns[j] - turns[i])[s]
    a, b, lo, hi, pref, w = a[s], b[s], np.rint(lo[s] - t).astype(np.int64), np.rint(hi[s] - t).astype(np.int64), np.rint(pref[s] - t).astype(np.int64), w[s]
    back = a > b  # always from the lower number to the higher one
    a, b, lo, hi, pref = np.where(back, b, a), np.where(back, a, b), np.where(back, -hi, lo), np.where(back, -lo, hi), np.where(back, -pref, pref)
    what = (lo + (1 << 20) << 42) + (hi + (1 << 20) << 21) + pref + (1 << 20)
    who = a.astype(np.int64) << 32 | b.astype(np.int64)
    o = np.lexsort((what, who))
    new = np.flatnonzero(np.r_[True, (who[o][1:] != who[o][:-1]) | (what[o][1:] != what[o][:-1])][:len(o)])
    q, w = o[new], np.add.reduceat(w[o].astype(np.float64), new) if len(o) else w
    return group, turns, (a[q].astype(np.int32), b[q].astype(np.int32), *(v[q].astype(np.float32) for v in (lo, hi, pref)), w.astype(np.float32))


def whole(x, i, j, lo, hi, pref, w, cost, log=lambda *_: None):
    """From a real-valued solution to the whole numbers that cost the least, or next to nothing more. (``cost`` is the one of ``solve.py``.)

    Most relations are kept by now, to within a tiny part of a turn. What they tie together stays so: it moves as one, and of a million patches a few tens of thousands of groups are left.
    These are solved again with a smaller margin, which was out of reach for so many patches, joined again, and so on. In the end hardly anything lies between two whole numbers, and it
    does not matter much any more where the halves are cut."""
    group, turns, margin, x = np.arange(len(x)), np.zeros(len(x), np.int64), MARGIN, x.astype(np.float64)
    r = i, j, lo, hi, pref, w
    for _ in range(TIMES):
        g, t, r = _together(x, *r, KEPT * margin)
        x = np.bincount(g, x - t) / np.bincount(g)
        turns += t[group]
        group = g[group]
        i, j, lo, hi, pref, w = r
        if not len(i):
            break
        start, rel, other = _relations_of(len(x), i, j)
        val, b, own = np.empty(len(rel), np.float32), np.empty(len(x)), np.full(len(x), 1e-6)
        v, to, levels = w.copy(), pref.astype(np.float64), Levels(start, other)
        for k in range(BETWEEN):
            margin = max(margin * HALF, LEAST)
            _weigh(x, i, j, lo, hi, pref, w, v, to, margin)
            _fill(start, rel, v, to, val, b)
            if k % 2 == 0:
                levels.choose(val, own)
            levels.fill(val, own)
            levels.solve(b, x, 0.1 * TOLERANCE)
    x -= np.angle(np.exp(2j * np.pi * x) @ np.bincount(group)) / 2 / np.pi  # most of it lies near whole numbers then
    cuts = [np.round(x - k / CUTS).astype(np.int64) for k in range(CUTS)]
    costs = [cost(c, i, j, lo, hi, w, pref) for c in cuts]
    log(f"  {len(group)} patches in {len(x)} groups; the best place to cut costs {min(costs):.0f}, the worst {max(costs):.0f}")
    return cuts[int(np.argmin(costs))][group] + turns
