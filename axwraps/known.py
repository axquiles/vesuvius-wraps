"""What is known already, next to what is seen.

Somebody has followed a few fibres around the scroll, or counted the sheets along a line. ``number --known FILE`` takes those numbers, as many or as few as there are, and solves everything
again together with them.

There is one thing that cannot be seen from the lines alone: where the papyrus was glued. A roll is made of sheets, and where one ends the next one lies on top of it for a centimetre. Far from
the core that is a small part of a turn, and what is around it says that both layers are one wrap. In the core it can be half a turn; and when the sheet there has come apart into its two layers
over the other half, there is one line more all the way round, from top to bottom, and it is papyrus like any other. Every wrap further in gets a number that is off by one (PHerc. 332, wrap 12).
``--joints`` looks for such places by itself (``joints.py``); marks help where it finds nothing, and wherever else a sheet has been counted twice or not at all.

So a mark must not only speak for the place where it was made: a single place would be corrected, like a dent, and the rest left as it is. It speaks for all of its wrap, up and down the
scroll, as far as the next mark there; softly, so that the lines decide where its word ends."""
from __future__ import annotations

import json
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.spatial import cKDTree

from .other import place, turn
from .region import Wraps, angle_of
from .tifxyz import scaled

MARK, WRAP = 10.0, 0.3    # what a mark counts for at its own place, and in every patch of its wrap that it speaks for; 1 is a contact
NEAR, UP = 5, 3.0         # a patch listens to so many of the marks that are nearest on its wrap; a voxel along the sheet is as far as so many up or down: most of what goes wrong goes wrong at all heights
CLEAR, BESIDE = 0.35, 5   # a number further than this from a whole one is not used; nor one that the marks before and after it on the same fibre, so many to each side, contradict
BACK = 4.0                # voxels: a fibre that stands up is in the back of its sheet, about so far behind the face, where the lines are
TURN = 2 * np.pi


class Known(NamedTuple):
    """Marks: where (z, y, x), the number, whether it is a whole one that holds for the direction of the mark (or grows evenly around the axis), to which line each belongs, which lines
    have the same zero (the others count from wherever they like), and the file, in which all count outwards, or all inwards."""
    p: np.ndarray
    n: np.ndarray
    whole: np.ndarray
    line: np.ndarray
    zero: np.ndarray
    file: np.ndarray


def read(path, scale=1.0) -> Known:
    """Numbers that people gave, from

    * the point collections of VC3D: with a winding at every point, that holds for the collection (relative) or for all of them (absolute); without, all of its points are on one sheet;
    * the anchors of the team's spiral datasets (``anchors_*_records.json``), points on fibres with the winding counted from the core;
    * a text file, one mark to a line: z, y, x and the winding; and after that the name of the line it belongs to, if every line of marks was counted from a zero of its own."""
    path, scale = place(path, scale)
    P, N, W, L, Z = [], [], [], [], []
    if path.suffix.lower() != ".json":
        rows = [q.replace(",", " ").split() for q in (r.split("#")[0] for r in path.read_text(encoding="utf-8").splitlines()) if q.strip()]
        try:
            P, N = np.array([r[:3] for r in rows], float), np.array([r[3] for r in rows], float)
        except (IndexError, ValueError):
            raise SystemExit(f"{path}: every line has to say z, y, x and the winding")
        W = np.full(len(N), bool((N == np.round(N)).all()))
        named = all(len(r) > 4 for r in rows)
        L = np.unique([r[4] for r in rows], return_inverse=True)[1].ravel() if named else np.arange(len(N))
        o = np.argsort(L, kind="stable")
        P, N, L = P[o], N[o], L[o]
        Z = L if named else np.full(len(N), -1)
    else:
        j = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(j, list) and j and "w_cont" in j[0]:
            o = sorted(range(len(j)), key=lambda k: (str(j[k].get("source_fiber", "")), j[k].get("src_index", k)))
            j = [j[k] for k in o]
            P, N, W = np.array([q["p"][::-1] for q in j], float), np.array([q["w_cont"] for q in j], float), np.zeros(len(j), bool)
            L, Z = np.unique([str(q.get("source_fiber", "")) for q in j], return_inverse=True)[1].ravel(), np.full(len(j), -1)
        elif isinstance(j, dict) and "collections" in j:
            for k, c in enumerate(j["collections"].values()):
                q = [c["points"][i] for i in sorted(c["points"], key=lambda i: int(i) if str(i).isdigit() else 0)]
                v = np.array([np.nan if r.get("wind_a") is None else r["wind_a"] for r in q], float)
                s = np.isfinite(v) if np.isfinite(v).any() else np.ones(len(q), bool)  # some with a number and some without: the others are left out, as the spiral fit does
                P += [r["p"][::-1] for r, t in zip(q, s) if t]
                N += v[s].tolist()
                L += [k] * s.sum()
                Z += [-1 if c.get("metadata", {}).get("winding_is_absolute") else k] * s.sum()
            P, N, L, Z = np.array(P, float).reshape(-1, 3), np.array(N, float), np.array(L, int), np.array(Z, int)
            W = np.ones(len(N), bool)
        else:
            raise SystemExit(f"{path}: not a file of marks that I know (point collections of VC3D, anchors of a spiral dataset, or text: z y x winding)")
    if not len(N):
        raise SystemExit(f"{path}: there is no mark in it")
    return Known(scaled(P, scale), N, W, L, Z, np.zeros(len(N), int))


def together(files, scale=1.0) -> Known:
    """Several files; each has a zero of its own."""
    parts, lines, zeros = [read(f, scale) for f in files], 0, 0
    for k, q in enumerate(parts):
        z = np.unique(q.zero, return_inverse=True)[1].ravel()
        parts[k] = q._replace(line=q.line + lines, zero=z + zeros, file=q.file + k)
        lines, zeros = lines + q.line.max() + 1, zeros + z.max() + 1
    return Known(*(np.concatenate(q) for q in zip(*parts)))


def even(w: Wraps, k: Known, which, seam=np.pi):
    """Our number at every mark, in the same way as its own was given; NaN where there is no line. ``which``: the patch at every mark. Numbers that grow evenly around the axis are compared as
    they are. A whole one holds for the direction of its mark, and somewhere around the axis it jumps: along a line with a zero of its own it is followed from mark to mark, and where many
    lines have the same zero they all jump in one direction, ``seam``."""
    here, there = angle_of(k.p, w.axis), angle_of(w.centre[np.maximum(which, 0)].astype(float), w.axis)
    n = np.where(which >= 0, w.wrap[which] + turn(there, here, w.sense), np.nan)
    pairs = np.unique(np.stack([k.zero, k.line], 1), axis=0)
    shared = np.isin(k.zero, [z for z, m in zip(*np.unique(pairs[:, 0], return_counts=True)) if m > 1])
    jump = np.floor((here - seam) / TURN)
    for q in np.split(np.argsort(k.line, kind="stable"), np.flatnonzero(np.diff(np.sort(k.line))) + 1):
        if not shared[q[0]]:
            jump[q] = np.round((here[q] - np.unwrap(here[q])) / TURN)
    return n + w.sense * np.where(k.whole, jump, here / TURN)


def _off(e, zero):
    """What is left of the differences once the shift of every zero is taken out: the one that leaves the fewest half a turn off or more."""
    r = np.full(len(e), np.nan)
    for z in np.unique(zero):
        s = (zero == z) & np.isfinite(e)
        if not s.any():
            continue
        v = e[s]
        c = np.median(v) + np.arange(-8, 8.01, 0.05)
        v = v - c[np.argmin([(np.abs(v - q) >= 0.5).sum() for q in c])]
        r[s] = v - np.median(v[np.abs(v) < 0.5]) if (np.abs(v) < 0.5).any() else v
    return r


def differences(w: Wraps, k: Known, which):
    """By how many turns every mark is off, and the marks that can be used (and the differences as they are, with what is left over)."""
    same, e = ~np.isfinite(k.n), np.full(len(k.n), np.nan)
    seams = {seam: even(w, k, which, seam) for seam in ((np.pi, np.pi / 2, -np.pi / 2, 0) if k.whole.any() else (np.pi,))}  # ours; to the right in a slice, as in the spiral fit; to the left; up
    for f in np.unique(k.file):
        s, best = k.file == f, None
        for n in seams.values():
            for way in (1, -1):
                v = _off((n - way * np.where(same, 0, k.n))[s], k.zero[s])
                wrong = np.nansum(np.abs(v) >= 0.5)
                if best is None or wrong < best[0]:
                    best = wrong, v
        e[s] = best[1]
    whole = np.round(e)
    good = np.isfinite(e) & (np.abs(e - whole) < CLEAR)
    for q in np.split(np.arange(len(e)), np.flatnonzero(np.diff(k.line)) + 1):  # a mark against those beside it on the same fibre, and on the same wrap
        q = q[np.isfinite(e[q])]
        if len(q) < 4:
            continue
        v, m = e[q], np.where(same[q], 0, k.n[q])
        beside = np.stack([np.roll(np.arange(len(q)), s) for s in range(-BESIDE, BESIDE + 1)], 1)
        beside = np.where(np.abs(beside - np.arange(len(q))[:, None]) <= BESIDE, beside, -1)
        near = (beside >= 0) & (np.abs(m[beside] - m[:, None]) < 0.5)
        middle = np.nanmedian(np.where(near, v[beside], np.nan), 1)
        good[q] &= (near.sum(1) < 4) | (np.abs(v - middle) < 0.3)
    return np.where(np.isfinite(e), whole, 0).astype(np.int64), good, e


def along(w: Wraps):
    """A function that tells how far along the scroll, in voxels from the core, a sheet is at a number that grows evenly around the axis."""
    c, s = w.centre, w.main
    x, y = w.axis(c[s, 0])
    v = np.floor(w.wrap[s] + w.sense * angle_of(c[s], w.axis) / TURN).astype(np.int64)
    lo = v.min()
    r, m = np.bincount(v - lo, np.hypot(c[s, 1] - y, c[s, 2] - x)), np.bincount(v - lo)
    ok = m > min(50, m.max() - 1)
    far = np.r_[0, np.cumsum(TURN * np.interp(np.arange(len(m)), np.flatnonzero(ok), (r / np.maximum(m, 1))[ok]))]
    return lambda n: np.interp(n, lo + np.arange(len(far)), far)


def lies_on(w: Wraps, k: Known, processes=1):
    """The patch that every mark lies on, or -1. A line of marks that goes up rather than along follows a fibre of the back of the sheet, and that is often nearer to the next sheet than to the face of its own: so there the
    patch is looked for a little further in."""
    p, (x, y) = k.p.copy(), w.axis(k.p[:, 0])
    out = p[:, 1:] - np.stack([y, x], 1)
    out /= np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-6)
    for q in np.split(np.arange(len(p)), np.flatnonzero(np.diff(k.line)) + 1):
        up, *aside = np.ptp(k.p[q], axis=0)
        if up > sum(aside):
            p[q, 1:] -= BACK * out[q]
    return w.at(p, processes=processes)[2]


def relations(w: Wraps, known: Known, log=print, processes=1):
    """What the marks say about the patches of a region that is numbered already, as relations between them (``solve.number``, ``more``). None when they have nothing to correct."""
    which = lies_on(w, known, processes)
    if not (which >= 0).any():
        raise SystemExit("none of the marks lies on a line of this region (are they at another resolution? FILE*0.25 multiplies their coordinates)")
    off, good, _ = differences(w, known, which)
    log(f"marks: {len(known.n)}, {np.mean(which >= 0):.1%} of them on a line; {good.sum()} can be used, and {np.sum(off[good] != 0)} of these are on another wrap than it says there")
    if not (off[good] != 0).any():
        return None
    use, zeros = np.flatnonzero(good), known.zero[good]
    I, J, D, W = [], [], [], []
    hub, found = {}, {}
    for z in np.unique(zeros):  # all the marks with one zero are tied to one of them, that is right, in the middle of the wraps that they are on
        q = use[zeros == z]
        right = q[off[q] == 0]
        h = right[np.argsort(w.wrap[which[right]], kind="stable")[len(right) // 2]]
        hub[z] = which[h]
        at, first = np.unique(which[q], return_index=True)
        q = q[first]
        found[z] = q
        s = which[q] != hub[z]
        q = q[s]
        I.append(np.full(len(q), hub[z])), J.append(which[q]), D.append(w.wrap[which[q]] - off[q] - w.wrap[hub[z]]), W.append(np.full(len(q), MARK))
    # and all that is on their wraps
    q = np.concatenate(list(found.values()))
    of = np.concatenate([np.full(len(v), z) for z, v in found.items()])
    n, far = w.wrap + w.sense * angle_of(w.centre, w.axis) / TURN, along(w)
    flat = lambda i: np.stack([w.centre[i, 0] / UP, far(n[i])], 1)
    p = np.flatnonzero(w.main)
    dist, k = cKDTree(flat(which[q])).query(flat(p), k=min(NEAR, len(q)), workers=processes)
    dist, k = dist.reshape(len(p), -1), k.reshape(len(p), -1)
    says = np.where(np.abs(n[which[q]][k] - n[p][:, None]) < 0.5, 1 / (dist + 32), 0)
    first = of[k[np.arange(len(p)), says.argmax(1)]]  # the nearest one decides whose zero it is
    says = says * (of[k] == first[:, None])
    values = np.unique(off[q])
    votes = np.stack([(says * (off[q][k] == v)).sum(1) for v in values], 1)
    s = votes.sum(1) > 0
    p, first, move = p[s], first[s], -values[votes[s].argmax(1)]
    h = np.array([hub[z] for z in np.unique(zeros)])[np.searchsorted(np.unique(zeros), first)]
    s = p != h
    I.append(h[s]), J.append(p[s]), D.append((w.wrap[p] + move - w.wrap[h])[s]), W.append(np.full(s.sum(), WRAP))
    log(f"  they speak for {len(p) / w.main.sum():.1%} of the patches, and would move {np.mean(move != 0):.1%} of these")
    return tuple(np.concatenate(v).astype(t) for v, t in zip((I, J, D, W), (np.int32, np.int32, np.float32, np.float32)))


def report(w: Wraps, known: Known, log=print, processes=1, most=12):
    """How many marks are on the wrap that they say, line by line; the lines that are not are named: the mistake can be theirs."""
    which = lies_on(w, known, processes)
    off, good, _ = differences(w, known, which)
    lines = [(np.mean(off[q] != 0), q) for q in (np.flatnonzero(good & (known.line == k)) for k in np.unique(known.line)) if len(q)]
    wrong = sorted((v for v in lines if v[0] > 0.5), key=lambda v: -len(v[1]))
    log(f"marks: {np.mean(off[good] == 0):.1%} of those that can be used are on their wrap now; {len(wrong)} of {len(lines)} lines are on another one for more than half of their length")
    for share, q in wrong[:most]:
        m = q[len(q) // 2]
        log("  the one through z {:.0f}, y {:.0f}, x {:.0f}".format(*known.p[m]) + f": {off[m]:+d} turn{'s' if abs(off[m]) > 1 else ''} in {share:.0%} of its {len(q)} marks")
    return off, good
