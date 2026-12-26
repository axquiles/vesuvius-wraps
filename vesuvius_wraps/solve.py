"""One wrap number per patch, for the whole region at once.

Every relation says something about the difference between the numbers of two patches:

* contact:    ``n[b] - n[a] = 0``
* next line:  ``n[outer] - n[inner]`` is between 1 and 4 (another sheet), preferably exactly 1 (the very next one)

Some relations are wrong (two sheets glued together, a line that ends, a loose fibre layer that looks like a sheet). We look for the
numbers that violate the least total weight: least absolute deviations, solved by iteratively re-weighted least squares with conjugate
gradients on the GPU (or, without one, on all the cores of the processor: ``solve_cpu.py``), then rounded and polished patch by patch.

The angle around the axis makes the number of a spiral jump by one: going round once along the same sheet, you arrive at the next wrap.
The jump is placed at angle +-180 degrees (straight down in an xy slice), and its sign, the direction in which the scroll is wound, is
*measured*: the region is solved with both signs. With the wrong one every sheet that goes round arrives two wraps off, so it has to
break many more relations. (It is also solved without a jump: when that is clearly the best, the piece is not a scroll but a flat stack.)
"""
from __future__ import annotations

import numpy as np
from numba import njit

from . import solve_cpu

SURE, LEAST = 3.5, 0.0025  # the winding direction is clear when the other one costs more by so many standard deviations, and by this share
                           # (the noise averages out with more slices; the bias of lines missing on one side of a crushed core does not)
SIDE, PULL = 0.25, 0.015   # weight of "the next line is another sheet" and "it is exactly the next wrap", against 1 for a contact

# How much to believe a relation given its measurements: log-odds of being right, learnt by logistic regression on hand-traced
# segments of PHerc. 139 (z 4608-5632 only, w023-w038 and w047-w059). Base value, then one additive table per measurement.
TRUST = {
    "contact": (5.24, (("voxels", (4, 8, 16, 24, 32, 48, 64), (-1.41, -1.22, -1.36, -1.04, -0.74, -0.65, -0.67, 0.11)),
                       ("off_plane", (1, 2, 3, 4, 5, 6, 8, 10), (0.15, -1.07, -1.9, -2.83, -3.43, -4.19, -4.32, -4.45, -4.45)),
                       ("cosine", (0.7, 0.85, 0.93, 0.97, 0.99), (-0.4, -0.35, -0.3, -0.3, -0.25, 0.1)),
                       ("thick", (1, 2), (0.0, -1.6, -3.09)))),
    "other": (6.87, (("dist", (5, 6, 7, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 40), (-3.85, -3.85, -3.26, -2.5, -1.66, -0.96, -0.4, -0.1, -0.1, 0.28, 1.07, 1.35, 1.8, 1.8, 1.8)),
                     ("rays", (3, 4, 6, 8, 10), (-0.33, -0.25, 0.06, 0.19, 0.19, 0.19)),
                     ("cosine", (0.8, 0.9, 0.95, 0.98), (-1.08, -1.02, -0.59, -0.49, 0.19)),
                     ("thick", (1, 2), (0.0, -1.3, -2.6)))),
    "next": (2.82, (("dist", (5, 6, 7, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 40), (1.7, 1.7, 1.7, 1.64, 1.25, 0.74, 0.13, -0.29, -0.55, -0.75, -0.75, -0.6, -0.42, -0.39, -0.04)),
                    ("rays", (3, 4, 6, 8, 10), (-0.17, -0.17, -0.12, 0.04, 0.22, 0.31)),
                    ("thick", (1, 2), (0.0, -2.5, -2.8)))),
}


def trust(kind, **m):
    base, tables = TRUST[kind]
    r = np.full(len(next(iter(m.values()))), base, np.float32)
    for name, cuts, t in tables:
        r += np.array(t, np.float32)[np.digitize(m[name], cuts)]
    return np.maximum(r, 0) / base


def contact_weight(d: dict):
    c, N, ok = d["centre"], d["normal"], d["size"] > 0
    a, b = d["ca"], d["cb"]
    p = (N[a] * N[b]).sum(1)
    mean = N[a] + np.where(p < 0, -1, 1)[:, None] * N[b]
    mean /= np.linalg.norm(mean, axis=1, keepdims=True) + 1e-9
    off = np.abs(((c[b] - c[a]) * mean).sum(1))
    return trust("contact", voxels=d["cn"], off_plane=off, cosine=np.abs(p), thick=2 - ok[a].astype(np.int8) - ok[b])


def constraints(d: dict, sense: int):
    """``i, j, lo, hi, pref, w``: lo <= n[j] - n[i] <= hi with weight w and a mild pull towards ``pref``.
    ``sense`` is the jump at +-180 degrees. The contacts come first."""
    N, ok, a, b = d["normal"], d["size"] > 0, d["ca"], d["cb"]
    wc = contact_weight(d)
    q, r, side = d["na"], d["nb"], d["side"]
    m = dict(dist=d["dist"], rays=d["rays"], cosine=np.abs((N[q] * N[r]).sum(1)), thick=2 - ok[q].astype(np.int8) - ok[r])
    wo, wn = trust("other", **m), trust("next", **{k: m[k] for k in ("dist", "rays", "thick")})
    inner, outer = np.where(side > 0, q, r), np.where(side > 0, r, q)
    i, j = np.concatenate([a, inner, inner]).astype(np.int32), np.concatenate([b, outer, outer]).astype(np.int32)
    zero, one = np.zeros(len(a), np.float32), np.ones(len(q), np.float32)
    lo, hi, pref = np.concatenate([zero, one, one]), np.concatenate([zero, 4 * one, one]), np.concatenate([zero, one, one])
    w = np.concatenate([wc, SIDE * wo, PULL * wn]).astype(np.float32)
    keep = w > 0.0005
    da = d["angle"][j] - d["angle"][i]
    jump = np.where(da < -np.pi, 1, np.where(da > np.pi, -1, 0)).astype(np.float32)
    lo, hi, pref = lo + jump * sense, hi + jump * sense, pref + jump * sense
    return i[keep], j[keep], lo[keep], hi[keep], pref[keep], w[keep]


def _device():
    import torch
    return "cuda" if torch.cuda.is_available() else "cpu"


def _conjugate_gradients(A, b, diag, x, most, tolerance=1e-4):
    """Solve A x = b (positive definite) starting from x, with the diagonal as preconditioner."""
    dot = lambda p, q: float((p.double() * q.double()).sum())
    r = b - A(x)
    z = r / diag
    p, rz, r0 = z.clone(), dot(r, z), np.sqrt(dot(b / diag, b)) + 1e-12
    for _ in range(most):
        Ap = A(p)
        a = rz / max(dot(p, Ap), 1e-30)
        x += a * p
        r -= a * Ap
        z = r / diag
        nz = dot(r, z)
        if np.sqrt(max(nz, 0)) < tolerance * r0:
            break
        p = z + nz / rz * p
        rz = nz
    return x


def along_sheets(d: dict, vote, pull=0.01):
    """Which way every stored normal points (+1 outwards, -1 inwards, near 0 unknown): every patch has an uncertain ``vote``, patches in
    contact belong to the same sheet and must agree, taking into account how their stored normals face each other."""
    import torch
    dev = _device()
    T = lambda q, t=torch.float32: torch.as_tensor(np.ascontiguousarray(q), device=dev).to(t)
    a, b, N, n = d["ca"], d["cb"], d["normal"], len(vote)
    c = (N[a] * N[b]).sum(1)
    w, s = contact_weight(d) * np.clip(np.abs(c) * 1.4 - 0.4, 0, 1), np.where(c < 0, -1, 1)
    if dev == "cpu":
        return solve_cpu.along_sheets(n, a, b, w, s, vote, pull)
    I, J, w, s = T(a, torch.int32), T(b, torch.int32), T(w), T(s)
    add = lambda i, v: torch.zeros(n, device=dev).index_add_(0, i, v)

    def A(x):
        e = w * (x[I] - s * x[J])
        return add(I, e) - add(J, s * e) + pull * x
    return _conjugate_gradients(A, pull * T(vote), add(I, w) + add(J, w) + pull, T(vote).clone(), 500, 1e-3).cpu().numpy()


def least_absolute(n, i, j, lo, hi, pref, w, rounds=range(30), x=None, log=lambda *_: None):
    """Real-valued solution of the constraints with the least weighted absolute violation. ``rounds`` and ``x`` continue an earlier one."""
    import torch
    dev = _device()
    if dev == "cpu":
        return solve_cpu.least_absolute(n, i, j, lo, hi, pref, w, rounds, x, log)
    T = lambda q, t=torch.float32: torch.as_tensor(np.ascontiguousarray(q), device=dev).to(t)
    I, J, lo, hi, pref, w = T(i, torch.int32), T(j, torch.int32), T(lo), T(hi), T(pref), T(w)
    x = torch.zeros(n, device=dev) if x is None else T(x)
    diff = lambda y: y[J] - y[I]
    adjoint = lambda v: torch.zeros(n, device=dev).index_add_(0, J, v).index_add_(0, I, -v)
    fixed = hi - lo < 0.01
    v, t = torch.where(fixed, w, 0.3 * w), pref.clone()
    for k in rounds:
        if k:
            r = diff(x)
            t = torch.minimum(torch.maximum(r, lo), hi)
            e = r - t
            s = max(0.7 * 0.8**k, 0.01)
            new = w / torch.sqrt(e * e + s * s)
            inside = ~fixed & (e.abs() < 1e-6)
            new = torch.where(inside, 0.03 * w, new)
            t = torch.where(inside, pref, t)
            v = torch.where(inside, torch.maximum(0.3 * v, new), new)
        diag = torch.zeros(n, device=dev).index_add_(0, J, v).index_add_(0, I, v) + 1e-6
        x = _conjugate_gradients(lambda y: adjoint(v * diff(y)) + 1e-6 * y, adjoint(v * t), diag, x, 3000 if k == 0 else 600)
        if k % 5 == 0 or k == rounds[-1]:
            r = diff(x)
            e = (r - torch.minimum(torch.maximum(r, lo), hi)).abs()
            log(f"  round {k}: mean violation {float((e * w).sum() / w.sum()):.4f}, broken relations {float(((e > 0.5) * w).sum() / w.sum()):.2%}")
    return x.double().cpu().numpy()


def violation(x, i, j, lo, hi, pref, w):
    """What every constraint costs in a solution."""
    r = x[j] - x[i]
    return w * np.maximum(0, np.maximum(lo - r, r - hi))


def certainty(place, first, second):
    """How sure it is that the first solution is cheaper than the second, in standard deviations. The costs, one per relation, are added
    up in blocks of 128 voxels, large enough to be independent of each other: many blocks have to agree, not a few with large sums."""
    k = np.unique((place // 128).astype(np.int64) @ np.array([1 << 40, 1 << 20, 1]), return_inverse=True)[1].ravel()
    d = np.bincount(k, second - first)
    return float(d.sum() / np.sqrt((d**2).sum() + 1e-9))


@njit(cache=True)
def _components(n, i, j):
    p = np.arange(n)
    for k in range(len(i)):
        a, b = i[k], j[k]
        while p[a] != a:
            p[a] = p[p[a]]
            a = p[a]
        while p[b] != b:
            p[b] = p[p[b]]
            b = p[b]
        if a != b:
            p[max(a, b)] = min(a, b)
    for a in range(n):
        b = a
        while p[b] != b:
            b = p[b]
        p[a] = b
    return p


@njit(cache=True)
def _neighbours(n, i, j):
    start = np.zeros(n + 1, np.int64)
    for k in range(len(i)):
        start[i[k] + 1] += 1
        start[j[k] + 1] += 1
    start = np.cumsum(start)
    pos, rel = start[:-1].copy(), np.empty(2 * len(i), np.int32)
    for k in range(len(i)):
        rel[pos[i[k]]] = k
        pos[i[k]] += 1
        rel[pos[j[k]]] = ~k
        pos[j[k]] += 1
    return start, rel


@njit(cache=True)
def _polish(n, start, rel, i, j, lo, hi, w, pref, sweeps):
    """Every patch takes the integer that breaks the least weight given its neighbours, until nothing changes."""
    changes = 0
    for _ in range(sweeps):
        before = changes
        for k in range(len(n)):
            if start[k + 1] - start[k] < 2:
                continue
            best, which = 1e18, n[k]
            for d in (0, -1, 1, -2, 2):
                c = 0.001 * abs(d)
                for q in range(start[k], start[k + 1]):
                    e = rel[q]
                    if e >= 0:
                        r = n[j[e]] - (n[k] + d)
                    else:
                        e = ~e
                        r = (n[k] + d) - n[i[e]]
                    f = lo[e] - r if r < lo[e] else (r - hi[e] if r > hi[e] else 0.0)
                    c += w[e] * (min(f, 3.0) + 0.03 * min(abs(r - pref[e]), 3.0))
                if c < best - 1e-9:
                    best, which = c, n[k] + d
            if which != n[k]:
                n[k] = which
                changes += 1
        if changes == before:
            break
    return changes


def number(d: dict, sense: int | None = None, log=print, more=None):
    """Solve a region. Returns ``wrap`` (int per patch, relative), ``confidence`` (share of its relations that hold, 0-1), ``main``
    (patches of the largest connected piece; the others have no common origin) and ``sense``. ``more``: relations from elsewhere, as
    ``i, j, n[j] - n[i], weight`` (``join.py``)."""
    n = len(d["K"])
    x, first = None, 0
    if sense is None:
        across = np.abs(d["angle"][d["cb"]] - d["angle"][d["ca"]]) > np.pi
        if not across.any():
            sense = 1
            log("  no sheet crosses the +-180 degree line: the winding direction plays no part here")
        else:
            c = {s: constraints(d, s) for s in (1, -1, 0)}
            sol = {s: least_absolute(n, *q, range(12)) for s, q in c.items()}
            cost = {s: violation(sol[s], *q) for s, q in c.items()}
            place = d["centre"][c[0][0]]
            sense = 1 if cost[1].sum() <= cost[-1].sum() else -1
            x, first = sol[sense], 12
            sure, flat = certainty(place, cost[sense], cost[-sense]), certainty(place, cost[0], cost[sense])
            dearer = cost[-sense].sum() / max(cost[sense].sum(), 1e-9) - 1
            log(f"  winding direction: {sense:+d} ({'CW' if sense > 0 else 'ACW'}); the other one costs {dearer:.2%} more, {sure:.1f} sigma")
            if flat > SURE:
                log(f"  WARNING: these sheets do not go round ({flat:.1f} sigma): it looks like a flat piece (--flat)")
            elif sure < SURE or dearer < LEAST:
                log("  WARNING: the direction is not clear here (region too small, or crushed core): use more slices or give it by hand (--sense)")
    i, j, lo, hi, pref, w = constraints(d, sense)
    if more is not None:
        a, b, e, u = more
        i, j, lo, hi, pref, w = (np.concatenate([p, q.astype(p.dtype)]) for p, q in zip((i, j, lo, hi, pref, w), (a, b, e, e, e, u)))
    p = _components(n, i, j)
    main = p == np.bincount(p).argmax()
    x = least_absolute(n, i, j, lo, hi, pref, w, range(first, 30), x, log)
    phase = np.angle(np.exp(2j * np.pi * x[main]).mean()) / 2 / np.pi
    v = np.round(x - phase).astype(np.int64)
    log(f"  largest piece {main.mean():.1%}; close to an integer {np.mean(np.abs(x - phase - v)[main] < 0.15):.1%}")
    start, rel = _neighbours(n, i, j)
    c = _polish(v, start, rel, i, j, lo, hi, w, pref, 30)
    r = v[j] - v[i]
    bad = (r < lo - 0.5) | (r > hi + 0.5)
    lost = np.bincount(i, w * bad, n) + np.bincount(j, w * bad, n)
    total = np.bincount(i, w, n) + np.bincount(j, w, n)
    log(f"  polished {c} patches; broken relations {np.average(bad, weights=w):.2%}; wraps {v[main].min()} to {v[main].max()}")
    return v, (1 - lost / np.maximum(total, 1e-6)).astype(np.float32), main, sense
