"""How many of the sheets are marked? A sheet without a line gets no number and no surface. In cubes picked at random in the papyrus, the steps from one line to the next are counted, in the
published surface prediction and in what `surface` marks in the same cubes, and compared with how many sheets there are over those steps.

    python bench/marked.py wraps.npz [another.npz ...] [--cubes 40] [--seed 30]
    python bench/marked.py wraps.npz [another.npz ...] --by-density [--cubes 10] [--seed 30] [--keep FOLDER]

* The first way takes them from a count: wraps.npz is what `axwraps unroll` (or `number --surface`) wrote for a region that `surface` had marked. It is worth what that count is worth, so
  it is for regions where people's annotations confirm it: see docs/measurements.md. From one line to the next it is no sheet further where the two layers of a sheet have come apart
* The second takes them from the team's own map of their density, and can be asked of any scroll with such a map: wraps.npz is a count that starts from a published prediction, and only says where
  there is papyrus and where the core is, which is left out. It marks the cubes itself, with a graphics card (--keep: a folder for that). One sheet is 1.09 in the map (`grain.SHEET`) where the
  sheets have room; where they are pressed together the map has more for each, and then this way finds too few of them marked. A step over which it has less than 0.6 of a sheet is taken for one
  from layer to layer
"""
import argparse
import tempfile
from pathlib import Path

import numpy as np

from axwraps import Wraps, grain, surface, turns
from axwraps.region import relations
from axwraps.volume import ArrayVolume, level_of, made_of, open_volume, published_surface

SIDE, ROUND, FEWEST = 2 * surface.KEPT, 16, 150  # voxels to a side of a cube, and left empty around it; with fewer sheets on the steps than this a cube does not count
LAYER = 0.6                                      # of a sheet: a shorter step leads from one layer of it to the other


def quiet(*_):
    pass


def steps(cube, lo, maps, count=None):
    """From every line to the next one in a cube that starts at ``lo``: how many steps lead to another sheet, how many sheets there are over all of them by the ``count``, or by the map without one,
    how long they are, how many, and how many sheets the map has."""
    v = np.zeros((SIDE + 2 * ROUND,) * 3, np.uint8)
    v[(slice(ROUND, ROUND + SIDE),) * 3] = cube
    try:
        d, _ = relations(ArrayVolume(v), *[(0, len(v))] * 3, 1, 0, None, False, quiet)
    except SystemExit:  # nothing in it
        return 0, 0.0, 0.0, 0, 0.0
    d["centre"] = d["centre"] + (lo - ROUND)
    t = by_map = grain.between(d, maps, quiet)["turns"] if len(d["na"]) else np.zeros(0)
    if count is None:
        t = t / grain.SHEET
    elif len(t):
        n = count.at(d["centre"], reach=4)[0]
        a, b = n[d["na"]], n[d["nb"]]
        t = np.where((a > -9999) & (b > -9999) & (t >= 0), np.abs(b - a), -1.0)
    k = t >= 0
    return (t >= LAYER).sum(), t[k].sum(), d["dist"][k].sum(), k.sum(), by_map[k].sum()


def measure(w, many, seed, folder, net):
    """One row for every cube: the five numbers of ``steps`` in the published prediction, and in what ``surface`` marks. Without a ``net`` the sheets are those of the count ``w``."""
    c, (z0, z1) = w.centre, (w.box[0][0], w.box[1][0])
    inside = np.flatnonzero(turns.outside(w) & (c[:, 0] > z0 + SIDE) & (c[:, 0] < z1 - SIDE))
    places = np.random.default_rng(seed).choice(inside, many, replace=False)
    places = np.round((c[places] - SIDE / 2) / surface.KEPT).astype(int) * surface.KEPT
    places = places[np.sort(np.unique(places, axis=0, return_index=True)[1])]
    maps, rows, both = grain.Directions(grain.published(w.path), level_of(w.path)), [], (w.path, w.path)
    if net is None:
        q = made_of(w.path)
        both = published_surface(q["scroll"], q["scan"]), w.path
    for lo in places:
        if net is not None:
            both = w.path, surface.mark(surface.scan_for(w.path), folder, *((int(q), int(q) + SIDE) for q in lo), net=net, log=quiet)
        rows.append([q for v in both for q in steps(open_volume(v).box(lo, lo + SIDE), lo, maps, w if net is None else None)])
    return np.array(rows, float)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps", nargs="+")
    p.add_argument("--by-density", action="store_true")
    p.add_argument("--cubes", type=int)
    p.add_argument("--seed", type=int, default=30)
    p.add_argument("--keep")
    a = p.parse_args()
    net, middle = surface.network() if a.by_density else None, lambda v: " to ".join(f"{100 * q:.0f}" for q in np.percentile(v, (25, 75)))
    print(f"sheets that are marked, of every 100 that {'the map of their density has' if a.by_density else 'there are, going by the count'}; in brackets, the middle half of the cubes")
    for f in a.wraps:
        w = Wraps.load(f)
        scroll = made_of(w.path)["scroll"]
        with tempfile.TemporaryDirectory() as t:
            r = measure(w, a.cubes or (10 if a.by_density else 40), a.seed, Path(a.keep or t) / scroll, net)
        r = r[(r[:, 1] > FEWEST) & (r[:, 6] > FEWEST)]
        s = r.sum(0)
        print(f"{scroll}, {len(r)} cubes, {s[2] / s[1]:.1f} voxels from sheet to sheet: published prediction {100 * s[0] / s[1]:.0f} ({middle(r[:, 0] / r[:, 1])}), "
              f"`surface` {100 * s[5] / s[6]:.0f} ({middle(r[:, 5] / r[:, 6])}); lines {100 * s[3] / s[1]:.0f} and {100 * s[8] / s[6]:.0f}"
              + ("" if a.by_density else f"; the map of their density has {(s[4] + s[9]) / (s[1] + s[6]):.2f} for a sheet"), flush=True)


if __name__ == "__main__":
    main()
