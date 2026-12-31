"""Solve this count and others together.

Programs that count in different ways lose their way in different places: here two sheets glued together for a long stretch, there a hole in
the prediction. ``join`` writes what another count says as relations between the patches of this one:

* how many wraps lie between two patches that one of its rays crosses one after the other;
* that neighbouring patches which it puts on the same wrap have the same number;

and everything is solved again at once, theirs next to ours. Nothing is taken for granted: where one of them goes wrong, what surrounds the
place outvotes it. The confidence of a patch becomes the share of *all* its relations that hold, so it is low where the counts contradict
each other."""
from __future__ import annotations

import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from . import export
from .axis import bends
from .other import correspond, crossings, is_wraps, place, turn
from .patches import BLOCK
from .region import Wraps, angle_of, orient, relations
from .solve import constraints
from .volume import CACHE, made_of

NEAR, AROUND = 80.0, 6  # a patch is tied to this many others of its wrap, up to so many voxels away


def relations_of(d, wraps, other, scale=1.0, processes=6, log=print):
    """What another count says about the patches ``d`` of a region that is already numbered: ``i, j``, how many wraps further ``j`` is, how sure (0-1)."""
    w, t0 = wraps, time.time()
    if not isinstance(other, Wraps):
        other, scale = place(other, scale)
        log(f"{other}")
    if not isinstance(other, Wraps) and not is_wraps(other):
        c = crossings(other, *w.box, scale)
    else:  # another numbering: with rays through it, as ``export`` draws them
        other = other if isinstance(other, Wraps) else Wraps.load(other)
        with tempfile.TemporaryDirectory() as t:
            export.crossings(export.rays(other, least_confidence=0.5, processes=processes, log=log), Path(t) / "winding_inference")
            c = crossings(t, *w.box, scale)
    if not len(c["p"]):
        raise SystemExit("the other count has nothing inside this region (is it at another resolution? see --scale)")
    everything = Wraps(**{**w.__dict__, "main": np.ones(len(w.K), bool)})
    which = everything.at(c["p"], reach=4, processes=processes)[2]
    k = np.minimum(np.searchsorted(d["K"], w.K), len(d["K"]) - 1)
    k = np.where(d["K"][k] == w.K, k, -1)[which]
    s = (which >= 0) & (k >= 0)
    if not s.any():
        raise SystemExit("none of the crossings of the other count lies on a line of this surface prediction")
    found, main, ours, k = f"{len(s)} crossings of the other count, {s.mean():.1%} of them on a line", w.main[which[s]], w.wrap[which[s]], k[s]
    theirs, sure, angle, here = c["n"][s], c["sure"][s], angle_of(c["at"][s].astype(np.float64), w.axis), d["angle"][k]
    way, start, jump, cut, same = correspond((ours - turn(angle, here, w.sense))[main], theirs[main], angle[main])
    n = way * theirs + start + jump * (angle >= cut) + turn(angle, here, w.sense)  # their number, in our way of counting, at the centre of each patch
    log(f"  {found}, {same / max(1, main.sum()):.1%} with our number, {time.time() - t0:.0f} s")
    # along its rays
    line = np.cumsum(s) - 1
    both = s[c["pairs"][0]] & s[c["pairs"][1]]
    a, b = (line[q[both]] for q in c["pairs"])
    a, b = a[k[a] != k[b]], b[k[a] != k[b]]
    I, J, D, W = [k[a]], [k[b]], [n[b] - n[a]], [np.minimum(sure[a], sure[b])]
    # along the sheets: the number with the most support in each patch, and its neighbours with the same one
    u, at = np.unique(np.stack([k, n], 1), axis=0, return_inverse=True)
    support, times = np.bincount(at.ravel(), sure), np.bincount(at.ravel())
    o = np.lexsort((-support, u[:, 0]))
    o = o[np.r_[True, np.diff(u[o, 0]) != 0]]
    v, m, sure = u[o, 0], u[o, 1], (support / times)[o]
    turns = m + w.sense * d["angle"][v] / (2 * np.pi)  # grows evenly along a sheet, without a jump at +-180 degrees; a whole turn is worth more than ``NEAR``
    P = np.column_stack([d["centre"][v], turns * 4 * NEAR])
    b = cKDTree(P).query(P, k=AROUND + 1, distance_upper_bound=NEAR, workers=processes)[1][:, 1:].ravel()
    a = np.repeat(np.arange(len(v)), AROUND)
    s = (b < len(v)) & (a < b)
    a, b = a[s], b[s]
    s = np.abs((d["normal"][v[a]] * d["normal"][v[b]]).sum(1)) > 0.6
    a, b = a[s], b[s]
    log(f"  it says something about {len(v) / len(d['K']):.1%} of the patches: {len(I[0])} relations along its rays, {len(a)} along the sheets, {time.time() - t0:.0f} s")
    return tuple(np.concatenate(q) for q in zip((I[0], J[0], D[0], W[0]), (v[a], v[b], m[b] - m[a], np.minimum(sure[a], sure[b]))))


def _share(d, sense, i, sure, network):
    """How much the relations of the other count add up to, next to the ones of this one: the usual ratio in blocks of 256 voxels."""
    ours = constraints(d, sense, network)
    block = np.unique((d["centre"] // BLOCK).astype(np.int64) @ np.array([1 << 40, 1 << 20, 1]), return_inverse=True)[1].ravel()
    a, b = (np.bincount(block[q], v, block.max() + 1) for q, v in ((ours[0], ours[-1]), (i, sure)))
    s = (a > 0) & (b > 0)
    return float(np.median(b[s] / a[s]))


def join(wraps: Wraps, others, scale=1.0, weight=0.2, processes=6, cache=CACHE, log=print) -> Wraps:
    """The same region numbered again with everything that ``others`` (stores, ``wraps.npz`` files or ``Wraps``) say about it. ``weight``: what each of
    them counts for, against what is seen in the surface prediction, no matter how many rays it has."""
    w = wraps
    volume = w.path or w.volume
    d, depth = relations(volume, *zip(*(q.tolist() for q in w.box)), processes, w.threshold, cache, not w.flat, log)
    d["bend"] = None if w.flat else bends(d)
    d = orient(d, w.axis, depth, log)
    more = []
    for other in others:
        i, j, n, sure = relations_of(d, w, other, scale, processes, log)
        more.append((i, j, n, sure * weight / _share(d, w.sense, i, sure, made_of(w.path)["network"])))
    r = Wraps.solved(d, w.axis, w.sense, volume, w.threshold, log, tuple(np.concatenate(q) for q in zip(*more)), w.directions)
    r.flat = w.flat
    return r
