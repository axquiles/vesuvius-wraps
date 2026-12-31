"""How many sheets are there? Weigh the papyrus of a stack, and see which count it agrees with. No marks of people are needed.

    python bench/weight.py wraps.npz AxWraps=sheets NAME=FOLDER*0.25 [...] --bands 200 950 1300 2100 [--z Z0 Z1] [--places 80] [--scan PATH_OR_URL]

* wraps.npz: what `axwraps number` or `unroll` wrote for the region. The places are picked at random in its papyrus, and the axis is taken from it
* NAME=FOLDER: the unrolled sheets of two programs or more, as for bench/layers.py. The first ones are also those that give the direction across the stack
* --bands: from how far to how far from the axis, in voxels, for every band two numbers. A count can be right near the core and wrong further out

A scan is bright where there is papyrus. At every place a straight way leads across the stack, 90 voxels to each side, and what the scan shows around it (40 voxels square) is added up, less the brightness
of air, from the first surface to the last one that all programs have there. Every sheet on the way adds as much as a sheet weighs, and every voxel a little more, because between sheets that are close it
is not as dark as in open air. How much both are is learnt at the places where all programs count the same number of sheets, to within 5%. From that follows how many sheets there are at all the others.

It takes for granted that the programs are right where they all agree, and that a sheet weighs the same everywhere in one scroll. It does so to within some 7%: that is how far the bands of PHerc. 332 are off,
where the marks of people confirm the count. The ranges are 90% intervals over the places, drawn again 1,000 times, those that the two weights are learnt at as well.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor

import layers
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from axwraps import Wraps, surface
from axwraps.volume import Volume

FAR, SIDE, STEP, SAME = 90, 40, 0.5, 0.05  # voxels: how far the way goes to each side, the square around it, one step of it; and how far apart two counts may be to agree


def way(scan, p0, all_):
    """One place: what the scan shows on the way across, how dark it gets there, and for every program where its sheets are and their numbers."""
    p, n, _ = all_[0]
    near = cKDTree(p).query_ball_point(p0, 45.0) if len(p) > 20 else []
    if len(near) < 4:
        return None
    n = n[near].mean(0)
    n /= np.linalg.norm(n)
    u = np.cross(n, [1.0, 0, 0])
    u /= np.linalg.norm(u)
    w = np.cross(u, n)
    e = np.array([a * (SIDE / 2 + 2) * u + b * (SIDE / 2 + 2) * w + c * (FAR + 3) * n for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)])
    lo, hi = np.floor(p0 + e.min(0)).astype(int) - 2, np.ceil(p0 + e.max(0)).astype(int) + 3
    cube, y = scan.box(lo, hi).astype(np.float32), np.arange(-FAR, FAR + STEP, STEP)
    X, Z = np.meshgrid(np.arange(-SIDE / 2, SIDE / 2 + 1, 2.0), np.arange(-SIDE / 2, SIDE / 2 + 1, 2.0))
    g = map_coordinates(cube, np.moveaxis(p0 - lo + y[:, None, None, None] * n + X[..., None] * u + Z[..., None] * w, -1, 0), order=1, mode="nearest")
    sheets = []
    for q in all_:
        d = q[0] - p0
        s = (np.abs(d @ u) < 14) & (np.abs(d @ w) < 14) & (np.abs(d @ n) < FAR)
        if s.sum() < 4:
            return None
        h, v = (d @ n)[s], q[2][s]
        k = np.round(v - v[np.argmin(np.abs(h))]).astype(int)
        sheets.append(np.array(sorted((np.median(h[k == j]), j) for j in np.unique(k))))
    return g.mean((1, 2)), np.percentile(g, 2), sheets


def learn(F):
    """What a sheet weighs, and what a voxel on the way adds, from places where the counts agree."""
    n, w = F[:, 3:].mean(1), 1 / np.sqrt(F[:, 1] * F[:, 2])
    return np.linalg.lstsq(np.c_[n, F[:, 2]] * w[:, None], F[:, 1] * w, rcond=None)[0]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps")
    p.add_argument("sheets", nargs="+", metavar="NAME=FOLDER")
    p.add_argument("--bands", type=float, nargs="+", required=True)
    p.add_argument("--z", type=float, nargs=2)
    p.add_argument("--places", type=int, default=80, help="in every band")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--scan")
    p.add_argument("--keep", help="a .npz for what was measured at every place")
    a = p.parse_args()
    w = Wraps.load(a.wraps)
    c, z = w.centre, a.z or (w.box[0][0] + 110, w.box[1][0] - 110)
    x, y = w.axis(c[:, 0])
    r, rng, bands = np.hypot(c[:, 2] - x, c[:, 1] - y), np.random.default_rng(a.seed), list(zip(a.bands[::2], a.bands[1::2]))
    places = np.concatenate([c[rng.choice(np.flatnonzero((c[:, 0] > z[0]) & (c[:, 0] < z[1]) & (r > r0) & (r < r1)), a.places, replace=False)] for r0, r1 in bands]).astype(float)
    names, near = [q.split("=", 1)[0] for q in a.sheets], []
    for q in a.sheets:
        t = layers.points(q.split("=", 1)[1], w.axis, places)
        near.append([tuple(s[k] for s in t) for k in cKDTree(t[0]).query_ball_point(places, 190.0)])
    scan = Volume(str(surface.scan_for(w.path, a.scan)), cache=None)
    with ThreadPoolExecutor(6) as ex:
        ways = list(ex.map(lambda i: way(scan, places[i], [q[i] for q in near]), range(len(places))))
    dark = np.array([q[1] for q in ways if q])
    air, at, F = np.percentile(dark[dark > 0], 10), np.arange(-FAR, FAR + STEP, STEP), []
    for i, q in enumerate(ways):
        if q is None or min(len(h) for h in q[2]) < 3:
            continue
        lo, hi = max(h[0, 0] for h in q[2]), min(h[-1, 0] for h in q[2])
        if hi - lo >= 50:
            F.append((i // a.places, np.clip(q[0][(at >= lo) & (at <= hi)] - air, 0, None).sum() * STEP, hi - lo, *(abs(float(np.diff(np.interp([lo, hi], *h.T))[0])) for h in q[2])))
    F = np.array(F)
    if a.keep:
        np.savez(a.keep, F=F, names=names)
    same = np.flatnonzero(F[:, 3:].max(1) < F[:, 3:].min(1) * (1 + SAME))
    if len(same) < 20:
        raise SystemExit(f"{' and '.join(names)} agree at only {len(same)} of {len(F)} places: too few to learn what a sheet weighs. More --places, or bands nearer to the core")
    one, gap = learn(F[same])
    print(f"{len(F)} of {len(places)} places; at {len(same)} of them all count the same: a sheet weighs {one:.0f} there, and a voxel of the way {gap:.0f}. Sheets counted for every 100 that are there:")
    for name, s in [(f"{r0:.0f} to {r1:.0f} voxels from the axis", np.flatnonzero(F[:, 0] == b)) for b, (r0, r1) in enumerate(bands)] + [("all of them", np.arange(len(F)))]:
        def has(k, s, one, gap):
            return 100 * F[s, 3 + k].sum() * one / (F[s, 1].sum() - gap * F[s, 2].sum())
        again = [(rng.choice(s, len(s)), *learn(F[rng.choice(same, len(same))])) for _ in range(1000)]
        print(f"  {name}, {len(s)} places: " + "; ".join("{} {:.0f} ({:.0f} to {:.0f})".format(n, has(k, s, one, gap), *np.percentile([has(k, *q) for q in again], (5, 95))) for k, n in enumerate(names)))


if __name__ == "__main__":
    main()
