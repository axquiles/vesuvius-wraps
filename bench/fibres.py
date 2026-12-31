"""Do the numbers follow the papyrus? A numbering against lines and fibres that people followed by hand, alone or next to the published count of sheetwalk.

    python bench/fibres.py wraps.npz LINES [--level 2 | --transform transform.json] [--sheetwalk PHerc0332] [--also NAME=other.npz ...]
        [--surfaces NAME=FOLDER ...]

* wraps.npz: for example `axwraps number --scroll PHerc0332 --z 1792 4608 -o wraps.npz`
* LINES: a folder with .json files of VC3D, of one of two kinds:
  - the 51 lines with which the team scores its spiral fits of PHerc. 332, each along one sheet for about three turns (z 1870 to 4420):
    https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/slice_lines/
  - the fibres that the annotators followed in PHerc. 332, 139 and 1451: https://dl.ash2txt.org/other/annotators/0332_fibers/ (also 0139_fibers, 1451_fibers)
* --level: the pyramid level of the numbered scan, when the lines were drawn on the same scan (2, as for PHerc. 332 and 1451)
* --transform: when they were drawn on another scan, the transform.json from that scan to the numbered one (for PHerc. 139,
  PHerc0139/transforms/20260102150214-to-20250728140407-r2/fit/transform.json in the bucket)
* --sheetwalk: the folder PHercXXXX of the count that sheetwalk publishes (https://github.com/musicowololo-source/sheetwalk, release scrolls-1.1.0),
  which for these three scrolls is at level 2 of the scan that the lines were drawn on
* --surfaces: a count that comes as one tifxyz surface per turn in voxels of the scan on which the lines were drawn, times what makes them 9.6 um, for example
  scrollturns=pherc332_surfaces/surfaces*0.25 (release v0.1.0 of https://github.com/NikhilGogu/scrollturns)

Such a line stays in one sheet. So its winding coordinate, minus the turns made on the way, has to stay the same from one end to the other. The rule is the
team's own (eval/slice_eval.py in that dataset): a point is right if it lies less than half a winding from the median of its line. The coordinate of a point is
the number that each program gives to the sheet that passes there, read as in paris4.py, plus the turn. The ranges are 90% intervals over the lines, which are
drawn again 4,000 times.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from paris4 import TURN, Ours, Sheetwalk, Surfaces, differences, share

from axwraps.other import place
from axwraps.region import angle_of

EVERY, LEAST = 8.0, 10  # voxels between the points taken along a line, and the fewest points to count it


def at_level(q, n):
    return (q + 0.5) / 2**n - 0.5


def lines(folder, to_ours, box):
    """The stretches of the lines inside the box: points as drawn, points in the numbered volume, which line, and if it goes round the scroll."""
    P, Q, G, H, k = [], [], [], [], 0
    for f in sorted(Path(folder).glob("*.json")):
        j = json.loads(f.read_text())
        kind = j.get("hv_classification") or {}
        kind = kind.get("manual_tag") or kind.get("automatic_tag")
        p = np.array(j.get("line_points") or [], float).reshape(-1, 3)[:, ::-1]
        if kind not in ("H", "V") or len(p) < 2:
            continue
        q = to_ours(p)
        d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]
        t = np.arange(0, d[-1], EVERY)
        p, q = (np.stack([np.interp(t, d, a[:, c]) for c in range(3)], 1) for a in (p, q))
        s = ((q >= box[0]) & (q < box[1])).all(1)
        ends = np.flatnonzero(np.diff(np.r_[0, s.astype(int), 0]))
        for a, b in zip(ends[::2], ends[1::2]):  # it may leave the box and come back: each stretch counts by itself
            if b - a >= LEAST:
                P.append(p[a:b]); Q.append(q[a:b]); G.append(np.full(b - a, k)); H.append(kind == "H")
                k += 1
    if not k:
        raise SystemExit("no line runs through this region")
    return np.concatenate(P), np.concatenate(Q), np.concatenate(G), np.array(H)


def follow(Q, G, H, axis, names, um):
    k, turn = len(H), angle_of(Q, axis) / TURN
    first = np.r_[np.flatnonzero(np.r_[True, np.diff(G) > 0]), len(G)]
    pieces = list(zip(first[:-1], first[1:]))
    for a, b in pieces:
        turn[a:b] = np.unwrap(turn[a:b], period=1)
    off = {}
    for n, v in names.items():  # which way a program counts is its own choice: the one that explains most, once for the whole scroll
        for way in (1, -1):
            e = v - way * turn
            for a, b in pieces:
                if np.isfinite(e[a:b]).any():
                    e[a:b] -= np.nanmedian(e[a:b])
            if n not in off or (np.abs(e) < 0.5).sum() > (np.abs(off[n]) < 0.5).sum():
                off[n] = e
    per = lambda s, g=G: np.bincount(g[s], minlength=k).astype(float)
    m, has, draws = EVERY * um * 1e-3, {n: np.isfinite(e) for n, e in off.items()}, np.random.default_rng(0).integers(0, k, (4000, k))  # mm
    size, whole = per(G >= 0) * m, np.ones(k, bool)
    around = f", {H.sum()} of them around the scroll ({np.median([np.ptp(turn[a:b]) for (a, b), h in zip(pieces, H) if h]):.1f} turns, {size[H].sum() / 1000:.1f} m)" if H.any() else ""
    print(f"{k} lines, {size.sum() / 1000:.1f} m{around}; with a number: " + ", ".join(f"{n} {h.mean():.1%}" for n, h in has.items()))

    def row(title, less, among, g):
        r = {n: share(per(np.abs(e) < less) * g, per(has[n] if among else G >= 0) * g, draws) for n, e in off.items()}
        print(f"  {title}: " + "; ".join(f"{n} {a}" for n, (a, _) in r.items()) + differences(r))

    row("less than half a winding from the median of its line, of the points with a number", 0.5, True, whole)
    row("  the same, and the points without a number count as wrong", 0.5, False, whole)
    kinds = (("around the scroll", H), ("along the scroll", ~H), ("shorter than 20 mm", size < 20), ("20 to 60 mm", (size >= 20) & (size < 60)), ("60 mm and more", size >= 60))
    for title, g in kinds:
        if g.any() and not g.all():
            row(f"half a winding, the {g.sum()} lines {title}", 0.5, True, g)
    # a full turn along a line: for every point, the first one of its line that is a whole turn further on
    I, J = [], []
    for a, b in pieces:
        for way in (1, -1):
            t = way * (turn[a:b] - turn[a])
            j = np.searchsorted(np.maximum.accumulate(t), t + 1)
            i = np.flatnonzero(j < b - a)
            I.append(a + i); J.append(a + j[i])
    I, J = np.concatenate(I), np.concatenate(J)
    s = np.logical_and.reduce([h[I] & h[J] for h in has.values()])
    I, J = I[s], J[s]
    if len(I):
        r = {n: share(per(np.abs(e[J] - e[I]) < 0.5, G[I]), per(I >= 0, G[I]), draws) for n, e in off.items()}
        print(f"  one full turn along a line is one wrap, {len(I)} places on {len(np.unique(G[I]))} lines: " + "; ".join(f"{n} {a}" for n, (a, _) in r.items()) + differences(r))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps")
    p.add_argument("lines", type=Path)
    p.add_argument("--level", type=int, default=2)
    p.add_argument("--transform", type=Path)
    p.add_argument("--sheetwalk")
    p.add_argument("--also", nargs="+", default=[], metavar="NAME=WRAPS")
    p.add_argument("--surfaces", nargs="+", default=[], metavar="NAME=FOLDER")
    p.add_argument("--um", type=float, default=9.6, help="size of a voxel of the numbered scan")
    a = p.parse_args()
    w = Ours(a.wraps).w
    if a.transform:
        m = np.array(json.loads(a.transform.read_text())["transformation_matrix"])  # x y z
        to_ours = lambda q: (q[:, ::-1] @ m[:3, :3].T + m[:3, 3])[:, ::-1]
    else:
        to_ours = lambda q: at_level(q, a.level)
    P, Q, G, H = lines(a.lines, to_ours, w.box)
    names = {"axwraps": Ours(a.wraps).at(Q)}
    if a.sheetwalk:
        p = at_level(P, 2)
        names["sheetwalk"] = Sheetwalk(a.sheetwalk, p[:, 0].min(), p[:, 0].max()).at(p)
    for n, _, f in (q.partition("=") for q in a.also):
        names[n] = Ours(f).at(Q)
    for n, _, f in (q.partition("=") for q in a.surfaces):
        folder, scale = place(f)
        names[n] = Surfaces(folder, P[:, 0].min() * scale, P[:, 0].max() * scale, scale).at(P * scale)
    follow(Q, G, H, w.axis, names, a.um)


if __name__ == "__main__":
    main()
