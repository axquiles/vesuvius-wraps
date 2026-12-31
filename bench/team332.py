"""The four figures by which the Vesuvius Challenge team judges its spiral fits of PHerc. 332, for the surfaces of any unrolling.

    python bench/team332.py DATA --surfaces ours=sheets [NAME=FOLDER*0.25 ...] [--keep scores.json]

* DATA: a folder for what the team has published (210 MB, fetched the first time from https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/):
  the 51 lines, the numbered points of the 172 fibres that its fits are given and of the 22 that they are not, and the 597 patches that they are not given
* --surfaces: folders of tifxyz with the winding at every point (turn.tif), as for held.py; *0.25 when they are in voxels of the whole scan

  within 1/4, 1/2   of the points of the 51 lines, how many lie within a quarter and half a winding of the median of their line
  patches           of the area of the 597 patches, how much lies within 0.45 windings and 57.6 um of one winding, the one of the middle column of the patch
  fibres            of the points of the 22 fibres, how many lie on a wrong winding: mean of the fibres, and of all points

The team asks the model of a fit, which has a winding everywhere. How to ask surfaces is as TurnLinks does it (src/eval/benchmark_0332.py, MIT), written anew:
between two surfaces the winding of a point follows from the distances to both, along the normal; next to a single one, from the distance to it, up to 123 um;
a point without a surface counts as wrong. One number is free for the whole scroll, as any unrolling may begin to count where it wants, and it comes from the
172 fibres. For the surfaces of scrollturns and of max-unroll this gives what docs/RESULTS.md of TurnLinks has, within a point. The ranges are 90% intervals over
the lines, patches or fibres, which are drawn again 4,000 times.
"""
import argparse
import json
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import held
import numpy as np
import tifffile
from paris4 import TURN, differences, share

from axwraps import tifxyz
from axwraps.other import place
from axwraps.region import angle_of

FROM = "https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/"
UM = 9.596  # a voxel, in which everything is measured here: the scan halved twice
REACH, APART, NEAR = 268.7 / UM, 122.9 / UM, 57.6 / UM  # how far a surface is looked for, from sheet to sheet, and how far from its winding a patch may lie
LINES, PATCHES = "slice_lines/PHerc0332_vcslices.volpkg.json/dj_20261023T141346553_00{}.json", "graph_patches/v1/band_graph_4000/{}/{}.tif"


def fetch(folder):
    """What the team has published, in the folder."""
    def get(name, to):
        f = folder / to
        if not f.exists():
            f.parent.mkdir(parents=True, exist_ok=True)
            with urllib.request.urlopen(FROM + name, timeout=60) as r:
                f.with_suffix(".part").write_bytes(r.read())
            f.with_suffix(".part").replace(f)
        return f
    with ThreadPoolExecutor(3) as pool:
        area = {k: v["frozen_area"] for k, v in json.loads(get("fr20/results/s1/scores_trim.json", "fr20_s1.json").read_text())["held_patches"]["patches"].items()}
        L = list(pool.map(lambda n: get(LINES.format(n), f"lines/{n}.json"), range(1001, 1052)))
        list(pool.map(lambda q: get(PATCHES.format(*q), "held_patches/{}/{}.tif".format(*q)), [(n, c) for n in area for c in "zyx"]))
        given, kept, axis = pool.map(lambda q: get(*q), [(f"anchors/anchors_{q}_records.json", f"anchors_{q}_records.json") for q in ("train", "held")] + [("umbilicus/umbilicus.json",) * 2])
    return L, given, kept, axis, area


def patch(folder):
    """The middle of every cell of a patch, and its row and column."""
    x = np.stack([tifffile.imread(folder / f"{c}.tif").astype(float) for c in "zyx"], -1)
    x[~((x > 0) & np.isfinite(x)).all(-1)] = np.nan
    m = (x[:-1, :-1] + x[:-1, 1:] + x[1:, :-1] + x[1:, 1:]) / 4
    i, j = np.nonzero(np.isfinite(m[..., 0]))
    return m[i, j], i, j


def seam(job):
    """Of the points of one surface: turn, angle and distance from the axis, for the direction in which its numbers grow."""
    folder, scale, axis = job
    g, t = tifxyz.read(folder)[0][..., ::-1].astype(float) * scale + (scale - 1) / 2, tifffile.imread(Path(folder) / "turn.tif").astype(float)
    ok = np.isfinite(g).all(-1) & (g > 0).all(-1) & np.isfinite(t)
    if not ok.any():
        return np.zeros((3, 0))
    a = np.where(ok, angle_of(g.reshape(-1, 3), axis).reshape(ok.shape) / TURN, np.nan)
    along = 0
    for k in (0, 1):
        step, d = np.diff(a, axis=k), np.diff(np.where(ok, t, np.nan), axis=k)
        along += np.nansum(np.sign((step - np.round(step)) * d))
    x, y = axis(g[ok][:, 0])
    return np.stack([t[ok], a[ok], np.hypot(g[ok][:, 1] - y, g[ok][:, 2] - x)])[:, ::50], along


def windings(folder, scale, P, near, axis, pool):
    """For every point its winding with the part between two surfaces, less the turn made along the sheet, so that it is whole on the surfaces and the same all along one;
    and how far the nearest surface is, towards the axis."""
    found = tifxyz.find([folder])
    q, along = zip(*(r for r in pool.map(seam, [(s, scale, axis) for s in found]) if len(r) == 2))
    way, (t, a, r) = np.sign(sum(along)), np.concatenate(q, 1)
    grows = np.sign(np.polyfit(r, t, 1)[0])  # outwards, whatever their own choice
    begin = np.angle(np.exp(1j * TURN * (t - way * a)).mean()) / TURN
    A = angle_of(P, axis) / TURN
    # the nearest surface on the side of the axis and the nearest on the other: distance, winding counted from the cut of the angle, and how much of the normal is outwards
    x, y = np.full((2, 3, len(P)), np.nan)
    x[0], y[0] = np.inf, -np.inf
    for d in pool.map(held.distance, [(s, scale, P, near, axis, REACH) for s in found]):
        if d is not None:
            d = d.astype(float)
            d[1] = np.round(d[1] - way * A - begin) * grows
            s = (d[0] >= 0) & (d[0] < x[0])
            x[:, s] = d[:, s]
            s = (d[0] < 0) & (d[0] > y[0])
            y[:, s] = d[:, s]
    both, first = np.isfinite(x[0]) & np.isfinite(y[0]), x[0] < -y[0]
    d, n, out = np.where(first, x, y)
    with np.errstate(invalid="ignore"):
        between = x[1] + x[0] / (x[0] - y[0]) * (y[1] - x[1])
        turn = np.where(both, np.where(y[1] > x[1], between, n), np.where(np.abs(d) < APART, n + d / APART, np.nan))
    return turn, np.abs(d) / np.maximum(out, 0.2), way * grows * A


def unwrapped(i, j, a):
    """The angle over the cells of a patch without jumps, from its middle; and which cells are its middle column."""
    grid = np.full((i.max() + 1, j.max() + 1), -1)
    grid[i, j] = np.arange(len(i))
    column = np.unique(j)[len(np.unique(j)) // 2]
    rows = np.flatnonzero(grid[:, column] >= 0)
    at = grid[rows[len(rows) // 2], column]
    out, todo = np.full(len(i), np.nan), [at]
    out[at] = a[at]
    for q in todo:
        for y, x in ((i[q], j[q] + 1), (i[q], j[q] - 1), (i[q] + 1, j[q]), (i[q] - 1, j[q])):
            if 0 <= y < grid.shape[0] and 0 <= x < grid.shape[1] and (r := grid[y, x]) >= 0 and np.isnan(out[r]):
                out[r] = out[q] + (a[r] - out[q] + 0.5) % 1 - 0.5
                todo.append(r)
    return out, j == column


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("data", type=Path)
    p.add_argument("--surfaces", nargs="+", required=True, metavar="NAME=FOLDER")
    p.add_argument("--keep", type=Path, help="write what every line, patch and fibre has here")
    a = p.parse_args()
    files, given, kept, axis, area = fetch(a.data)
    axis = held.Axis(axis)
    lines = [(np.array([q["position"] if isinstance(q, dict) else q for q in json.loads(f.read_text())["line_points"]], float)[::8, ::-1] + 0.5) / 4 - 0.5 for f in files]
    given, kept = (json.loads(f.read_text()) for f in (given, kept))
    patches = [patch(a.data / "held_patches" / n) for n in area]
    P = [*lines, *(np.array([q["p"][::-1] for q in r], float) for r in (given, kept)), *(m for m, _, _ in patches)]
    cut, P = np.cumsum([0] + [len(q) for q in P]), np.concatenate(P)
    print(f"{cut[51]} points on 51 lines, {len(given)} and {len(kept)} on the fibres, {cut[-1] - cut[53]} cells of {len(patches)} patches", flush=True)
    c = np.unique(np.floor(P / held.CELL).astype(int), axis=0)
    near = np.zeros(c.max(0) + 4, bool)
    for d in np.ndindex(5, 5, 5):
        q = c + np.array(d) - 2
        near[tuple(q[(q >= 0).all(1)].T)] = True
    number, fibre = np.array([q["w_cont"] for q in given + kept]), np.array([q["source_fiber"] for q in kept])
    scores = {}
    with ProcessPoolExecutor(6) as pool:
        for name, _, f in (q.partition("=") for q in a.surfaces):
            turn, far, A = windings(*place(f), P, near, axis, pool)
            n = []
            for i, j in zip(cut[:51], cut[1:52]):
                t = turn[i:j] + A[i:j] - np.unwrap(A[i:j], period=1)
                d = np.abs(t - np.nanmedian(t)) if np.isfinite(t).any() else t
                n.append(((d < 0.25).sum(), (d < 0.5).sum(), np.isfinite(t).sum(), j - i))
            d = (turn + A)[cut[51]:cut[53]] - number
            s = np.sort(d[:len(given)][np.isfinite(d[:len(given)])])
            many = np.searchsorted(s, s + 1, "right") - np.arange(len(s))
            first = s[many == many.max()]
            wrong = ~(np.abs(d[len(given):] - first[len(first) // 2] - 0.5) <= 0.5 + 1e-9)
            good = []
            for (_, i, j), b, e in zip(patches, cut[53:], cut[54:]):
                along, middle = unwrapped(i, j, A[b:e])
                t = turn[b:e] + A[b:e] - along
                t0 = t[middle & np.isfinite(t)]
                good.append(((np.abs(t - np.round(np.median(t0))) <= 0.45) & (far[b:e] <= NEAR)).mean() if len(t0) else 0)
            n, w = np.array(n, float), np.array(list(area.values()))
            each = np.array([wrong[fibre == q].mean() for q in np.unique(fibre)])
            scores[name] = [(n[:, 0], n[:, 3]), (n[:, 1], n[:, 3]), (n[:, 3] - n[:, 2], n[:, 3]), (good * w, w), (each, np.ones(len(each))), (np.array([wrong[fibre == q].sum() for q in np.unique(fibre)]), np.unique(fibre, return_counts=True)[1])]
            print(f"  {name}: asked", flush=True)
    for k, title in enumerate(("lines, within 1/4 winding", "lines, within 1/2 winding", "lines, no surface", "patches, area on one winding", "fibres, on a wrong winding, mean of the fibres", "fibres, on a wrong winding, of all points")):
        many = len(next(iter(scores.values()))[k][0])
        r = {name: share(*s[k], np.random.default_rng(0).integers(0, many, (4000, many))) for name, s in scores.items()}
        print(f"{title}: " + "; ".join(f"{name} {q}" for name, (q, _) in r.items()) + differences(r))
    if a.keep:
        a.keep.write_text(json.dumps({name: [[np.asarray(q, float).round(5).tolist() for q in r] for r in s] for name, s in scores.items()}))


if __name__ == "__main__":
    main()
