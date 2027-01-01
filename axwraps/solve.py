"""One wrap number per patch, for the whole region at once.

Every relation says something about the difference between the numbers of two patches:

* contact:    ``n[b] - n[a] = 0``
* same grain: ``n[b] - n[a] = 0`` as well, for patches that do not touch (``grain.py``)
* next line:  ``n[outer] - n[inner] = 1``. It costs something to give both the same number (it says that they are two layers of one sheet), and something
  else to leave one out (that a sheet is missing between them). Where there is a map of the density of the sheets it can also say the opposite: that
  the two lines are more likely one sheet (0), or that at least one is missing between them (2 or more)

Some relations are wrong (two sheets glued together, a line that ends, a loose fibre layer that looks like a sheet). We look for the whole numbers that violate the least
total weight: least absolute deviations, solved by iteratively re-weighted least squares. (The cost is linear between whole numbers: the best whole numbers cost no more than
the best real ones. So nothing is lost by asking for them.) There are two ways to get there:

* With the marks of ``surface``, all the way: on groups of patches of all sizes, and brought to whole numbers by putting together, step by step, what the relations hold
  together (``levels.py``).
* With the published predictions, as in version 1.2: conjugate gradients on the GPU (or, without one, on all the cores of the processor: ``solve_cpu.py``), then rounded, with the
  halves cut at the one of several places that violates least, and polished patch by patch. In a large scroll that stops somewhat short of the best. We know, and keep it: these
  predictions leave whole sheets out, all the relations around such a place are wrong in the same way, and the numbers that violate the least are not better ones there. (In
  PHerc. 800, 70 of 100 pairs of places come out right with them, and 74 without. With the marks of ``surface`` it is 94, and 92.)

The angle around the axis makes the number of a spiral jump by one: going round once along the same sheet, you arrive at the next wrap.
The jump is placed at angle +-180 degrees (straight down in an xy slice), and its sign, the direction in which the scroll is wound, is
*measured*: the region is solved with both signs. With the wrong one every sheet that goes round arrives two wraps off, so it has to
break many more relations. (It is also solved without a jump: when that is clearly the best, the piece is not a scroll but a flat stack.)
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np
from numba import njit, prange

from . import levels, solve_cpu

ROUNDS, CUTS = 60, 24      # of the least absolute deviations with a published prediction; places tried when rounding
SURE, LEAST = 3.5, 0.0025  # the winding direction is clear when the other one costs more by so many standard deviations, and by this share
                           # (the noise averages out with more slices; the bias of lines missing on one side of a crushed core does not)


class Weights(NamedTuple):
    """What the other relations count for at best, against 1 for a contact. The ones between lines are many and go wrong together, all along a sheet that has come
    apart or is missing, so each of them counts for little."""
    other: float = 0.19  # the next line is another sheet
    next: float = 0.1    # no sheet is missing between a line and the next one
    grain: float = 0.1   # a walk along the layers that leads from one patch to the other, when the walks around it agree (there are several to every patch)


VOTES, BESIDE = 6, 40.0  # a walk counts in full when so many more of the walks around it agree than not; "beside": nearer than so many voxels

# How much to believe a relation given its measurements: log-odds of being right, learnt by logistic regression where people have traced the sheets. Base value
# (the best case), then one additive table per measurement: the cuts, and what it adds in each interval. Two lines that follow each other: ``dist`` is the distance in
# voxels, ``spacing`` the usual distance between the lines around the place, ``ratio`` one divided by the other, ``thick`` how many of the two patches are blobs, and
# ``turns`` how many sheets there are from one to the other going by the map of their density (``grain.between``), averaged over the pairs around: 1 when all is well.
CONTACT = (5.24, (("voxels", (4, 8, 16, 24, 32, 48, 64), (-1.41, -1.22, -1.36, -1.04, -0.74, -0.65, -0.67, 0.11)),
                  ("off_plane", (1, 2, 3, 4, 5, 6, 8, 10), (0.15, -1.07, -1.9, -2.83, -3.43, -4.19, -4.32, -4.45, -4.45)),
                  ("cosine", (0.7, 0.85, 0.93, 0.97, 0.99), (-0.4, -0.35, -0.3, -0.3, -0.25, 0.1)),
                  ("thick", (1, 2), (0.0, -1.6, -3.09))))  # PHerc. 139, z 4608-5632 (w023-w038 and w047-w059)

# A second look at the contacts of the network of ``surface.py``, once they all have a weight. ``shift``: how far one patch lies off the plane of the other, in sheets, where their density is known (in voxels,
# ``off_plane``, where it is not); ``share``: how much of what either of them touches across that face of the cell is the other one, the smaller of the two; ``support``: how many
# squares of contacts around it say the same, each one worth its weakest side. (PHerc. Paris 4, z 8192-8960.)
SEAM = {"shift": (9.66, (("voxels", (4, 8, 16, 32, 64, 96), (-0.26, -0.5, -0.75, -0.72, -0.48, -0.29, 0.0)),
                         ("shift", (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7), (0.0, -0.25, -0.59, -1.49, -2.25, -2.82, -3.38, -4.74)),
                         ("share", (0.1, 0.25, 0.5, 0.75, 0.95), (-1.44, -1.24, -1.07, -1.02, -1.44, 0.0)),
                         ("support", (0.01, 0.2, 0.5, 0.8, 1.1, 1.4), (-2.27, -2.39, -1.84, -1.35, -1.14, -0.65, 0.0)),
                         ("cosine", (0.7, 0.85, 0.93, 0.97, 0.99), (0.0, -0.28, -0.5, -0.57, -0.62, -0.53)),
                         ("thick", (1, 2), (0.0, -0.26, 0.18)))),
        "off_plane": (9.98, (("voxels", (4, 8, 16, 32, 64, 96), (-0.54, -0.66, -0.85, -0.77, -0.53, -0.3, 0.0)),
                             ("off_plane", (0.5, 1, 2, 3, 4, 6), (0.0, -0.16, -0.4, -1.36, -1.9, -3.06, -4.49)),
                             ("share", (0.1, 0.25, 0.5, 0.75, 0.95), (-1.45, -1.28, -1.16, -1.08, -1.61, 0.0)),
                             ("support", (0.01, 0.2, 0.5, 0.8, 1.1, 1.4), (-2.29, -2.43, -1.88, -1.38, -1.17, -0.66, 0.0)),
                             ("cosine", (0.7, 0.85, 0.93, 0.97, 0.99), (0.0, -0.33, -0.7, -1.01, -1.09, -0.99)),
                             ("thick", (1, 2), (0.0, -0.34, 0.15))))}
MOST = 1.5  # what a contact counts for at best after that look

# These depend on the network that drew the lines (PHerc. Paris 4, z 8192-9216). m7, the one of the published predictions, leaves sheets out, above all where they are
# pressed together: there a gap as wide as two sheets is two sheets. The one of ``surface.py`` finds more of them, and draws some twice, where their layers have come apart.
# "density" replaces the others where there is such a map: the distance between two lines says less than how many sheets fit in it.
LINES = {
    "": {"other": (6.4, (("dist", (5, 6, 7, 8, 9, 10, 12, 14, 18, 24, 32), (-3.96, -3.59, -3.25, -3.06, -2.75, -2.57, -2.28, -2.14, -1.63, -1.2, -0.62, 0.0)),
                         ("cosine", (0.8, 0.9, 0.95, 0.98), (-1.57, -1.11, -0.75, -0.44, 0.0)),
                         ("thick", (1, 2), (0.0, -1.21, -2.42)))),
         "next": (9.34, (("spacing", (14, 16), (-4.35, -2.32, 0.0)),
                         ("ratio", (0.7, 0.9, 1.1, 1.3, 1.6, 2.0), (0.0, -1.18, -2.25, -3.15, -3.81, -4.38, -5.0)),
                         ("thick", (1, 2), (0.0, -2.97, -5.94)))),
         "density": {"next": (7.0, (("turns", (1.1, 1.3, 1.5, 1.7, 2.0, 2.5, 3.0), (0.0, -2.36, -4.36, -5.46, -6.46, -7.54, -8.54, -10.55)),
                                    ("thick", (1, 2), (0.0, -1.69, -1.69))))}},
    "atlas-mini-h-3d-ink-prize":
        {"other": (6.14, (("dist", (5, 6, 7, 8, 9, 10, 12, 14, 18, 24, 32), (-5.54, -4.66, -3.58, -2.53, -1.54, -1.15, -0.73, -0.44, -0.4, -0.48, -0.49, 0.0)),
                          ("cosine", (0.8, 0.9, 0.95, 0.98), (-1.7, -1.64, -1.51, -0.93, 0.0)),
                          ("thick", (1, 2), (0.0, -1.85, -3.7)))),
         "next": (8.22, (("spacing", (12, 14), (-2.87, -1.28, 0.0)),
                         ("ratio", (0.7, 0.9, 1.1, 1.3, 1.6, 2.0), (0.0, -1.12, -1.72, -2.09, -2.12, -2.22, -1.63)),
                         ("thick", (1, 2), (0.0, -1.91, -3.82)))),
         "density":
             {"other": (5.9, (("dist", (5, 6, 7, 8, 9, 10, 12, 14, 18, 24, 32), (-3.52, -3.21, -2.51, -1.85, -1.12, -0.85, -0.51, -0.27, -0.28, -0.41, -0.47, 0.0)),
                              ("cosine", (0.8, 0.9, 0.95, 0.98), (-1.28, -1.23, -1.22, -0.81, 0.0)),
                              ("turns", (0.5, 0.7, 0.9), (-5.11, -1.92, -0.26, 0.0)),
                              ("thick", (1, 2), (0.0, -1.77, -1.77)))),
              "next": (5.46, (("turns", (1.1, 1.3, 1.5, 1.8, 2.3), (0.0, -1.56, -2.54, -3.15, -4.28, -4.8)),
                              ("thick", (1, 2), (0.0, -1.51, -1.51))))}},
}


def belief(table, **m):
    """1: as sure as it gets that the relation is right; 0: it may as well be wrong; below 0: it is more likely wrong."""
    base, tables = table
    r = np.full(len(next(iter(m.values()))), base, np.float32)
    for name, cuts, t in tables:
        r += np.array(t, np.float32)[np.digitize(m[name], cuts)]
    return r / base


def trust(table, **m):
    return np.maximum(belief(table, **m), 0)


def _contacts(d: dict):
    """What is measured of every two patches in contact."""
    c, N, ok = d["centre"], d["normal"], d["size"] > 0
    a, b = d["ca"], d["cb"]
    p = (N[a] * N[b]).sum(1)
    mean = N[a] + np.where(p < 0, -1, 1)[:, None] * N[b]
    mean /= np.linalg.norm(mean, axis=1, keepdims=True) + 1e-9
    off = np.abs(((c[b] - c[a]) * mean).sum(1))
    return dict(voxels=d["cn"], off_plane=off, cosine=np.abs(p), thick=2 - ok[a].astype(np.int8) - ok[b])


def contact_weight(d: dict):
    """How much to believe that two patches in contact are one sheet."""
    return d["seam"] if "seam" in d else trust(CONTACT, **_contacts(d))


def seams(d: dict):
    """The same after a second look, at what is around every contact."""
    m, a, b, cell, n = _contacts(d), d["ca"], d["cb"], d["K"] >> 8, len(d["K"])
    way = np.digitize(cell[b] - cell[a], (2, 1 << 11))  # the next cell along x, y or z
    p, q = a.astype(np.int64) * 3 + way, b.astype(np.int64) * 3 + way
    m["share"] = d["cn"] / np.maximum(np.bincount(p, d["cn"])[p], np.bincount(q, d["cn"])[q])
    m["support"] = _support(a, b, *_neighbours(n, a, b), cell, trust(CONTACT, **m).astype(np.float32))
    m["shift"] = m["off_plane"] * d.get("crowd", 0)
    r = {k: belief(t, **m) * (t[0] / CONTACT[0]) for k, t in SEAM.items()}
    return np.clip(np.where(d.get("crowd", 0) > np.float32(0), r["shift"], r["off_plane"]), 0, MOST)


@njit(parallel=True, cache=True)
def _support(ca, cb, cs, cr, cell, w):
    """For every contact, the squares it closes: the two patches, one more beside each of them, and the contact between those two."""
    r = np.zeros(len(ca), np.float32)
    for e in prange(len(ca)):
        a, b = ca[e], cb[e]
        s = 0.0
        for u in range(cs[a], cs[a + 1]):
            k = cr[u]
            x, k = (cb[k], k) if k >= 0 else (ca[~k], ~k)
            if x == b or cell[x] == cell[b] or w[k] <= 0:
                continue
            for v in range(cs[b], cs[b + 1]):
                q = cr[v]
                y, q = (cb[q], q) if q >= 0 else (ca[~q], ~q)
                if y == a or cell[y] == cell[a] or cell[y] == cell[x] or w[q] <= 0:
                    continue
                for i in range(cs[x], cs[x + 1]):
                    j = cr[i]
                    z, j = (cb[j], j) if j >= 0 else (ca[~j], ~j)
                    if z == y:
                        s += min(w[k], w[q], w[j])
                        break
        r[e] = s
    return r


def walk_weight(d: dict):
    """How much to believe the walks along the grain (``grain.py``). One that goes wrong ends on the sheet beside, and says that both are the same: it always
    takes a wrap away, never adds one, so these mistakes do not cancel out. But the walks that start around it seldom go wrong in the same way."""
    n, s = len(d["K"]), contact_weight(d) > 0.5
    touching = _neighbours(n, d["ca"][s], d["cb"][s])
    votes = _votes(d["centre"].astype(np.float32), d["ca"][s], d["cb"][s], *touching, d["ga"], d["gb"], *_neighbours(n, d["ga"], d["gb"]))
    return d["gn"] * np.clip(votes / VOTES, 0, 1).astype(np.float32)


@njit(parallel=True, cache=True)
def _votes(c, ca, cb, cs, cr, ga, gb, gs, gr):
    """For every walk, the ones between the patches around its two ends that arrive at the same line, less those that arrive at another line beside it."""
    votes = np.zeros(len(ga), np.int32)
    for r in prange(len(ga)):
        for a, b in ((ga[r], gb[r]), (gb[r], ga[r])):
            for u in range(cs[a] - 1, cs[a + 1]):  # the patch itself and those in contact with it
                x = a if u < cs[a] else (cb[cr[u]] if cr[u] >= 0 else ca[~cr[u]])
                for e in range(gs[x], gs[x + 1]):
                    k = gr[e]
                    y = gb[k] if k >= 0 else ga[~k]
                    if (k if k >= 0 else ~k) == r:
                        continue
                    same = y == b
                    for v in range(cs[b], cs[b + 1]):
                        if same:
                            break
                        same = (cb[cr[v]] if cr[v] >= 0 else ca[~cr[v]]) == y
                    if same:
                        votes[r] += 1
                    elif (c[y, 0] - c[b, 0]) ** 2 + (c[y, 1] - c[b, 1]) ** 2 + (c[y, 2] - c[b, 2]) ** 2 < BESIDE ** 2:
                        votes[r] -= 1
    return votes


@njit(parallel=True, cache=True)
def _around(ca, cb, cs, cr, na, nb, ns, nr, v, p):
    """For every pair of lines, what is measured (``v``, that counts for ``p``) in the pairs of patches that touch both: the sum and the weight."""
    s, c = np.zeros(len(na), np.float32), np.zeros(len(na), np.float32)
    for r in prange(len(na)):
        a, b = na[r], nb[r]
        for u in range(cs[a] - 1, cs[a + 1]):  # the patch itself and those in contact with it
            x = a if u < cs[a] else (cb[cr[u]] if cr[u] >= 0 else ca[~cr[u]])
            for e in range(ns[x], ns[x + 1]):
                k = nr[e]
                y = nb[k] if k >= 0 else na[~k]
                k = k if k >= 0 else ~k
                same = y == b
                for w in range(cs[b], cs[b + 1]):
                    if same:
                        break
                    same = (cb[cr[w]] if cr[w] >= 0 else ca[~cr[w]]) == y
                if same:
                    s[r] += p[k] * v[k]
                    c[r] += p[k]
    return s, c


def around(d: dict, v, contact, times=2):
    """A measurement of every pair of lines (below 0: not known), averaged with those of the same two lines around the place."""
    n, s = len(d["K"]), contact > 0.5
    ca, cb = d["ca"][s], d["cb"][s]
    touching, next_to = _neighbours(n, ca, cb), _neighbours(n, d["na"], d["nb"])
    v, p = np.maximum(v, 0).astype(np.float32), (v >= 0).astype(np.float32)
    for _ in range(times):
        q, p = _around(ca, cb, *touching, d["na"], d["nb"], *next_to, v, p)
        v = np.where(p > 0, q / np.maximum(p, 1e-6), -1).astype(np.float32)
    return v


def spacing(d: dict, side=64, most=64):
    """The usual distance between neighbouring lines around every pair of them: the median over the cube of ``side`` voxels where it is and the 26 around it."""
    c = np.floor(d["centre"][d["na"]] / side).astype(np.int64)
    if not len(c):
        return np.zeros(0, np.float32)
    c -= c.min(0)
    n = c.max(0) + 1
    dist, r = np.minimum(d["dist"], most - 1).astype(np.int64), np.empty(len(c), np.float32)
    for a in range(0, int(n[0]), 16):  # sixteen layers of cubes at a time
        s = (c[:, 0] >= a - 1) & (c[:, 0] < a + 17)
        q = c[s] - (a - 1, 0, 0)
        h = np.bincount(np.ravel_multi_index((*q.T, dist[s]), (18, n[1], n[2], most)), minlength=18 * n[1] * n[2] * most).reshape(18, n[1], n[2], most).astype(np.float32)
        for k in range(3):
            up, down = (np.zeros_like(h) for _ in range(2))
            at = lambda u, v: (slice(None),) * k + (slice(u, v),)
            up[at(1, None)], down[at(None, -1)] = h[at(None, -1)], h[at(1, None)]
            h = h + up + down
        h = np.cumsum(h, -1)
        half = h[..., -1:] / 2
        k = np.argmax(h >= half, -1)[..., None]
        below = np.where(k > 0, np.take_along_axis(h, np.maximum(k - 1, 0), -1), 0)
        m = (k + (half - below) / np.maximum(np.take_along_axis(h, k, -1) - below, 1))[..., 0]
        s = np.flatnonzero((c[:, 0] >= a) & (c[:, 0] < a + 16))
        r[s] = m[c[s, 0] - a + 1, c[s, 1], c[s, 2]]
    return r


def constraints(d: dict, sense: int, network="", weights: Weights = Weights()):
    """``i, j, lo, hi, pref, w``: lo <= n[j] - n[i] <= hi with weight w and a mild pull towards ``pref``.
    ``sense`` is the jump at +-180 degrees; ``network`` drew the lines. The contacts come first."""
    N, ok, a, b = d["normal"], d["size"] > 0, d["ca"], d["cb"]
    wc = contact_weight(d)
    q, r, side, usual = d["na"], d["nb"], d["side"], spacing(d)
    m = dict(dist=d["dist"], cosine=np.abs((N[q] * N[r]).sum(1)), thick=2 - ok[q].astype(np.int8) - ok[r], spacing=usual, ratio=d["dist"] / usual)
    inner, outer = np.where(side > 0, q, r), np.where(side > 0, r, q)
    i, j = np.concatenate([a, inner, inner]).astype(np.int32), np.concatenate([b, outer, outer]).astype(np.int32)
    zero, one = np.zeros(len(a), np.float32), np.ones(len(q), np.float32)
    tables, known = LINES.get(network, LINES[""]), np.zeros(len(q), bool)
    # what it costs to give both lines the same number, and to leave one out between them: the part that they share is an exact 1, the rest a bound on one side
    same, over = weights.other * belief(tables["other"], **m), weights.next * belief(tables["next"], **m)
    if "turns" in d:
        m["turns"] = around(d, d["turns"], wc)
        known, tables = m["turns"] >= 0, {**tables, **tables["density"]}
        same, over = np.where(known, weights.other * belief(tables["other"], **m), same), np.where(known, weights.next * belief(tables["next"], **m), over)
    # where the density is known, what is less likely than not says the opposite: that both are one sheet, or that there is one more between them
    twice, gap = np.maximum(-same, 0) * known, np.maximum(-over, 0) * known
    same, over = np.maximum(same, 0), np.maximum(over, 0)
    other, gap = same >= over, np.where(gap > twice, gap, 0)
    twice = np.where(gap > 0, 0, twice)
    least, most = np.where(gap > 0, 2, np.where(twice > 0, 0, one)), np.where(gap > 0, 5, np.where(twice > 0, 0, one))
    lo, hi = np.concatenate([zero, np.where(other, one, -2), least]), np.concatenate([zero, np.where(other, 4, one), most])
    pref = np.concatenate([zero, one, least])
    w = np.concatenate([wc, np.abs(same - over), np.where(gap > 0, gap, np.where(twice > 0, twice, np.minimum(same, over)))]).astype(np.float32)
    keep = w > 0.0005
    da = d["angle"][j] - d["angle"][i]
    jump = np.where(da < -np.pi, 1, np.where(da > np.pi, -1, 0)).astype(np.float32)
    lo, hi, pref = lo + jump * sense, hi + jump * sense, pref + jump * sense
    r = i[keep], j[keep], lo[keep], hi[keep], pref[keep], w[keep]
    if "ga" in d:
        w = weights.grain * walk_weight(d)
        s = w > 0.0005
        t = d["gt"][s].astype(np.float32) * sense
        r = tuple(np.concatenate(q) for q in zip(r, (d["ga"][s], d["gb"][s], t, t, t, w[s])))
    return r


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
    # there can be 50 million relations: small types, and nothing that is not needed is kept on the card
    T = lambda q, t=np.float32: torch.as_tensor(np.ascontiguousarray(q, t), device=dev)
    I, J, lo, hi, pref, w = T(i, np.int32), T(j, np.int32), T(lo, np.int16), T(hi, np.int16), T(pref, np.int16), T(w)
    x = torch.zeros(n, device=dev) if x is None else T(x)
    diff = lambda y: y[J].sub_(y[I])
    adjoint = lambda v: torch.zeros(n, device=dev).index_add_(0, J, v).index_add_(0, I, v, alpha=-1)
    fixed = hi == lo
    v, t = torch.where(fixed, w, 0.3 * w), pref.float()
    for k in rounds:
        if k:
            del t
            r = diff(x)
            t = torch.minimum(torch.maximum(r, lo), hi)
            e = r.sub_(t)
            inside = ~fixed & (e.abs() < 1e-6)
            new = w / e.square_().add_(max(0.7 * 0.8**k, 0.01) ** 2).sqrt_()
            del r, e
            new = torch.where(inside, 0.03 * w, new)
            t = torch.where(inside, pref, t)
            v = torch.where(inside, torch.maximum(0.3 * v, new), new)
            del new, inside
        diag = torch.zeros(n, device=dev).index_add_(0, J, v).index_add_(0, I, v) + 1e-6
        x = _conjugate_gradients(lambda y: adjoint(diff(y).mul_(v)).add_(y, alpha=1e-6), adjoint(v * t), diag, x, 3000 if k == 0 else 600)
        if k % 5 == 0 or k == rounds[-1]:
            r = diff(x)
            e = (r - torch.minimum(torch.maximum(r, lo), hi)).abs()
            log(f"  round {k}: mean violation {float((e * w).sum() / w.sum()):.4f}, broken relations {float(((e > 0.5) * w).sum() / w.sum()):.2%}")
            del r, e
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


@njit(parallel=True, cache=True)
def _cost(n, i, j, lo, hi, w, pref):
    """What a solution violates, with the mild pull towards the preferred differences."""
    s = 0.0
    for k in prange(len(i)):
        r = n[j[k]] - n[i[k]]
        s += w[k] * (max(0.0, lo[k] - r, r - hi[k]) + 0.03 * abs(r - pref[k]))
    return s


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


def rounded(x, i, j, lo, hi, w, pref):
    """The whole numbers next to a real-valued solution, with the halves cut at the one of ``CUTS`` places that violates least."""
    return min((np.round(x - k / CUTS).astype(np.int64) for k in range(CUTS)), key=lambda v: _cost(v, i, j, lo, hi, w, pref))


def number(d: dict, sense: int | None = None, log=print, more=None, network=""):
    """Solve a region. Returns ``wrap`` (int per patch, relative), ``confidence`` (share of its relations that hold, 0-1), ``main``
    (patches of the largest connected piece; the others have no common origin) and ``sense``. ``more``: relations from elsewhere, as
    ``i, j, n[j] - n[i], weight`` (``join.py``)."""
    n = len(d["K"])
    x, first, d = None, 0, {**d, "seam": seams(d) if network else contact_weight(d)}
    least = levels.least_absolute if network else least_absolute
    if sense is None:
        across = np.abs(d["angle"][d["cb"]] - d["angle"][d["ca"]]) > np.pi
        if not across.any():
            sense = 1
            log("  no sheet crosses the +-180 degree line: the winding direction plays no part here")
        else:
            c = {s: constraints(d, s, network) for s in (1, -1, 0)}
            sol = {s: least(n, *q, range(12)) for s, q in c.items()}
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
    i, j, lo, hi, pref, w = constraints(d, sense, network)
    if more is not None:
        a, b, e, u = more
        i, j, lo, hi, pref, w = (np.concatenate([p, q.astype(p.dtype)]) for p, q in zip((i, j, lo, hi, pref, w), (a, b, e, e, e, u)))
    p = _components(n, i, j)
    main = p == np.bincount(p).argmax()
    x = least(n, i, j, lo, hi, pref, w, range(first, levels.ROUNDS if network else ROUNDS), x, log)
    if network:
        v, how = levels.whole(x, i, j, lo, hi, pref, w, _cost, log), f"largest piece {main.mean():.1%}"
    else:
        x -= np.angle(np.exp(2j * np.pi * x[main]).mean()) / 2 / np.pi  # most of it lies near whole numbers now
        log(f"  largest piece {main.mean():.1%}; close to an integer {np.mean(np.abs(x - np.round(x))[main] < 0.15):.1%}")
        v = rounded(x, i, j, lo, hi, w, pref)
        start, rel = _neighbours(n, i, j)
        how = f"polished {_polish(v, start, rel, i, j, lo, hi, w, pref, 30)} patches"
    r = v[j] - v[i]
    bad = (r < lo - 0.5) | (r > hi + 0.5)
    lost = np.bincount(i, w * bad, n) + np.bincount(j, w * bad, n)
    total = np.bincount(i, w, n) + np.bincount(j, w, n)
    log(f"  {how}; broken relations {np.average(bad, weights=w):.2%}; wraps {v[main].min()} to {v[main].max()}")
    return v, (1 - lost / np.maximum(total, 1e-6)).astype(np.float32), main, sense
