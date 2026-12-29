"""The two solvers of ``solve.py`` on all the cores of the processor, for computers without a CUDA card: the same equations and the same
steps, but every patch adds up its own relations, so the cores do not get in each other's way (in torch, adding into an array by index
uses a single core)."""
from __future__ import annotations

import numpy as np
from numba import njit, prange


@njit(cache=True)
def _relations_of(n, i, j):
    """For every patch, where its list of relations starts; in the list, the number of each relation (k when the patch is the first of the
    two, ~k when it is the second) and the patch at the other end."""
    start = np.zeros(n + 1, np.int64)
    for k in range(len(i)):
        start[i[k] + 1] += 1
        start[j[k] + 1] += 1
    start = np.cumsum(start)
    pos, rel, other = start[:-1].copy(), np.empty(2 * len(i), np.int32), np.empty(2 * len(i), np.int32)
    for k in range(len(i)):
        a, b = i[k], j[k]
        rel[pos[a]], other[pos[a]] = k, b
        pos[a] += 1
        rel[pos[b]], other[pos[b]] = ~k, a
        pos[b] += 1
    return start, rel, other


@njit(parallel=True, cache=True)
def _conjugate_gradients(start, other, val, diag, b, x, most, tolerance):
    """Solve A x = b, where A has ``diag`` on the diagonal and ``-val`` elsewhere, starting from x (which is overwritten)."""
    n = len(x)
    r, z, p, Ap = np.empty(n, np.float32), np.empty(n, np.float32), np.empty(n, np.float32), np.empty(n, np.float32)
    rz, size = 0.0, 0.0
    for u in prange(n):
        s = np.float64(diag[u]) * x[u]
        for q in range(start[u], start[u + 1]):
            s -= np.float64(val[q]) * x[other[q]]
        r[u] = b[u] - s
        z[u] = r[u] / diag[u]
        p[u] = z[u]
        rz += np.float64(r[u]) * z[u]
        size += np.float64(b[u]) * b[u] / diag[u]
    end = tolerance * (np.sqrt(size) + 1e-12)
    for _ in range(most):
        pAp = 0.0
        for u in prange(n):
            s = np.float64(diag[u]) * p[u]
            for q in range(start[u], start[u + 1]):
                s -= np.float64(val[q]) * p[other[q]]
            Ap[u] = s
            pAp += p[u] * s
        a, new = rz / max(pAp, 1e-30), 0.0
        for u in prange(n):
            x[u] += a * p[u]
            r[u] -= a * Ap[u]
            z[u] = r[u] / diag[u]
            new += np.float64(r[u]) * z[u]
        if np.sqrt(max(new, 0.0)) < end:
            break
        c = new / rz
        for u in prange(n):
            p[u] = z[u] + c * p[u]
        rz = new


@njit(parallel=True, cache=True)
def _signed(start, rel, w, s, vote, pull, val, diag):
    for u in prange(len(diag)):
        d = pull
        for q in range(start[u], start[u + 1]):
            k = rel[q] if rel[q] >= 0 else ~rel[q]
            val[q] = w[k] * s[k]
            d += w[k]
        diag[u] = d


def along_sheets(n, i, j, w, s, vote, pull):
    start, rel, other = _relations_of(n, i, j)
    val, diag, x = np.empty(len(rel), np.float32), np.empty(n, np.float32), vote.astype(np.float32).copy()
    _signed(start, rel, w.astype(np.float32), s.astype(np.float32), vote, pull, val, diag)
    _conjugate_gradients(start, other, val, diag, (pull * vote).astype(np.float32), x, 500, 1e-3)
    return x


@njit(parallel=True, cache=True)
def _weigh(x, i, j, lo, hi, pref, w, v, t, s):
    """Next weights ``v`` and targets ``t`` of the relations, given a solution."""
    for k in prange(len(i)):
        r = x[j[k]] - x[i[k]]
        q = min(max(r, lo[k]), hi[k])
        e = r - q
        if hi[k] - lo[k] >= np.float32(0.01) and abs(e) < np.float32(1e-6):
            v[k], t[k] = max(0.3 * v[k], 0.03 * w[k]), pref[k]
        else:
            v[k], t[k] = w[k] / np.sqrt(e * e + s * s), q


@njit(parallel=True, cache=True)
def _assemble(start, rel, v, t, val, diag, b):
    for u in prange(len(diag)):
        d, c = 1e-6, 0.0
        for q in range(start[u], start[u + 1]):
            k = rel[q]
            if k >= 0:
                c -= np.float64(v[k]) * t[k]
            else:
                k = ~k
                c += np.float64(v[k]) * t[k]
            val[q] = v[k]
            d += v[k]
        diag[u], b[u] = d, c


@njit(parallel=True, cache=True)
def _state(x, i, j, lo, hi, w):
    a, b, c = 0.0, 0.0, 0.0
    for k in prange(len(i)):
        r = x[j[k]] - x[i[k]]
        e = abs(r - min(max(r, lo[k]), hi[k]))
        a += np.float64(e) * w[k]
        b += w[k] if e > 0.5 else 0.0
        c += w[k]
    return a / c, b / c


def least_absolute(n, i, j, lo, hi, pref, w, rounds, x, log):
    i, j = i.astype(np.int32), j.astype(np.int32)
    lo, hi, pref, w = (np.ascontiguousarray(q).astype(np.float32) for q in (lo, hi, pref, w))
    x = np.zeros(n, np.float32) if x is None else x.astype(np.float32)
    start, rel, other = _relations_of(n, i, j)
    val, diag, b = np.empty(len(rel), np.float32), np.empty(n, np.float32), np.empty(n, np.float32)
    v, t = np.where(hi - lo < 0.01, w, 0.3 * w).astype(np.float32), pref.copy()
    for k in rounds:
        if k:
            _weigh(x, i, j, lo, hi, pref, w, v, t, max(0.7 * 0.8**k, 0.01))
        _assemble(start, rel, v, t, val, diag, b)
        _conjugate_gradients(start, other, val, diag, b, x, 3000 if k == 0 else 600, 1e-4)
        if k % 5 == 0 or k == rounds[-1]:
            log("  round {}: mean violation {:.4f}, broken relations {:.2%}".format(k, *_state(x, i, j, lo, hi, w)))
    return x.astype(np.float64)
