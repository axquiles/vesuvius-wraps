"""Was a turn lost, or counted twice, on the way from the core to the edge? A numbering against marks that carry the number of their turn.

    python bench/anchors.py wraps.npz RECORDS.json [...] [--also NAME=other.npz ...] [--surfaces NAME=FOLDER ...] [--sheetwalk PHerc0332]

* wraps.npz: for example `axwraps number --scroll PHerc0332 --z 1792 4608 -o wraps.npz`
* RECORDS.json: anchors_train_records.json (172 fibres) or anchors_held_records.json (22 more) of
  https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/anchors/. They are points on fibres that people followed by hand and tied to
  each other all over the scroll, each with its winding counted from the core (w_cont), in voxels of 9.6 um
* --also, --surfaces, --sheetwalk: other counts to put next to it, as in fibres.py

fibres.py takes one line at a time, so a turn that is missing between two lines goes unnoticed. Here the winding is known everywhere: the number minus the
winding has to be the same all over the scroll. The rule is the one of scrollturns ("The count over the whole roll", evaluation/README.md of its v0.1.0): one
shift for the whole scroll is free, and a point is wrong if it is half a winding off or more. The table under it says, for each stretch of windings, by how
many whole turns the points are off as a rule, and how many of them. The ranges are 90% intervals over the fibres, which are drawn again 4,000 times.

Where two sheets touch, a mark can lie nearer to the line of the next sheet than to that of its own: single points come out one turn off there, with the points
before and after them on the same fibre right. That is not a turn that was lost. The last share leaves it out: every point is taken with the ten around it on its
fibre, the middle value of the eleven.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from paris4 import Ours, Sheetwalk, Surfaces, differences, share

from axwraps.other import place


def off(n, w):
    """How far every number is from the winding, once the shift is taken out that leaves the fewest points half a winding off or more."""
    best = None
    for way in (1, -1):  # inwards or outwards is the choice of each program
        e = n * way - w
        c = np.nanmedian(e) + np.arange(-8, 8.01, 0.05)
        wrong = [np.nansum(np.abs(e - q) >= 0.5) for q in c]
        if best is None or min(wrong) < best[0]:
            best = min(wrong), e - c[np.argmin(wrong)]
    return best[1]


def steady(e, fibre, order, aside=5):
    """The middle value of every point and of the ``aside`` before and after it on its fibre."""
    r, o = np.full(len(e), np.nan), np.lexsort((order, fibre))
    for k in np.split(o, np.flatnonzero(np.diff(fibre[o])) + 1):
        if np.isfinite(e[k]).any():
            r[k] = np.nanmedian(np.lib.stride_tricks.sliding_window_view(np.pad(e[k], aside, constant_values=np.nan), 2 * aside + 1), 1)
    return np.where(np.isfinite(e), r, np.nan)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps")
    p.add_argument("records", type=Path, nargs="+")
    p.add_argument("--also", nargs="+", default=[], metavar="NAME=WRAPS")
    p.add_argument("--surfaces", nargs="+", default=[], metavar="NAME=FOLDER")
    p.add_argument("--sheetwalk")
    p.add_argument("--every", type=int, default=8, help="windings in each column of the table")
    p.add_argument("--without", type=float, nargs=2, metavar=("Z0", "Z1"), help="leave these slices out, for example the ones where something was chosen")
    a = p.parse_args()
    ours, r = Ours(a.wraps), [q for f in a.records for q in json.loads(f.read_text())]
    P, w = np.array([q["p"][::-1] for q in r], float), np.array([q["w_cont"] for q in r])
    G, order = np.unique([q["source_fiber"] for q in r], return_inverse=True)[1], np.array([q["src_index"] for q in r])
    s = ((P >= ours.w.box[0]) & (P < ours.w.box[1])).all(1)
    if a.without:
        s &= (P[:, 0] < a.without[0]) | (P[:, 0] >= a.without[1])
    if not s.any():
        raise SystemExit("no mark lies in this region")
    P, w, G, order = P[s], w[s], np.unique(G[s], return_inverse=True)[1], order[s]
    names, z = {"axwraps": ours}, (P[:, 0].min(), P[:, 0].max())
    if a.sheetwalk:
        names["sheetwalk"] = Sheetwalk(a.sheetwalk, *z)
    for n, _, f in (q.partition("=") for q in a.also):
        names[n] = Ours(f)
    for n, _, f in (q.partition("=") for q in a.surfaces):
        folder, scale = place(f)
        names[n] = Surfaces(folder, *z, scale)
    E = {n: off(f.at(P), w) for n, f in names.items()}
    k = G.max() + 1
    draws, per = np.random.default_rng(0).integers(0, k, (4000, k)), lambda s: np.bincount(G[s], minlength=k).astype(float)
    print(f"{len(P)} points on {k} fibres, windings {w.min():.1f} to {w.max():.1f}; with a number: " + ", ".join(f"{n} {np.isfinite(e).mean():.1%}" for n, e in E.items()))
    for title, among in (("of the points with a number", True), ("of all points", False), ("of the points with a number, from winding 12 outwards", w >= 12)):
        r = {n: share(per(among & ~(np.abs(e) < 0.5) & (np.isfinite(e) if among is not False else True)) if among is not False else per(~(np.abs(e) < 0.5)), per(among & np.isfinite(e)) if among is not False else per(w > -1), draws) for n, e in E.items()}
        print(f"  half a winding off or more, {title}: " + "; ".join(f"{n} {t}" for n, (t, _) in r.items()) + differences(r))
    with np.errstate(all="ignore"):
        S = {n: steady(e, G, order) for n, e in E.items()}
    for title, among in (("with the ten points around it on its fibre", w >= 0), ("with the ten points around it on its fibre, from winding 12 outwards", w >= 12)):
        r = {n: share(per(among & (np.abs(e) >= 0.5)), per(among & np.isfinite(e)), draws) for n, e in S.items()}
        print(f"  half a winding off or more, {title}: " + "; ".join(f"{n} {t}" for n, (t, _) in r.items()) + differences(r))
    first = int(w.min()) // a.every * a.every
    print("  whole turns off, as a rule:" + "".join(f"{f'{b}-{b + a.every - 1}':>14}" for b in range(first, int(w.max()) + 1, a.every)))
    for n, e in E.items():
        t = f"  {n:>26}:"
        for b in range(first, int(w.max()) + 1, a.every):
            q = np.rint(e[(w >= b) & (w < b + a.every) & np.isfinite(e)])
            v, m = np.unique(q, return_counts=True)
            t += f"{f'{v[m.argmax()]:+.0f} ({m.max() / m.sum():.0%})' if len(q) else '-':>14}"
        print(t)


if __name__ == "__main__":
    main()
