"""Too many sheets in a count, or too few? The fibres of the papyrus tell, in any scroll, also where nobody has marked anything.

    python bench/layers.py wraps.npz AxWraps=sheets [NAME=FOLDER*0.25 ...] [--places 60] [--from-axis R0 R1] [--seed 30] [--scan PATH_OR_URL]

* wraps.npz: what `axwraps number` or `unroll` wrote for the region. The places are picked at random in its papyrus, outside of the core, and the axis is taken from it
* NAME=FOLDER: the unrolled sheets of a program, tifxyz with the winding at every point (turn.tif): what `axwraps sheets` leaves, and what scrollturns and the spiral fits leave. *0.25 when
  they are in voxels of the whole scan and their meta.json does not say it (`mesh_scale`). The first ones are also those that the papyrus is laid flat by

A sheet of papyrus is two layers of strips, glued one on the other: in one the fibres run along the wrap, in the other along the height of the scroll. So on the way outwards through a stack of sheets
the fibres lie along the wrap once for every sheet. At every place the stack is laid flat, 260 voxels square (2.5 mm) and some ten sheets deep. Every half voxel deeper the scan is asked which way the
fibres run there, and every time that they turn to lie along the wrap counts as a layer. From the first layer of a place to the last one every program is asked how many sheets there are in between, by its numbers.

A count that passes over sheets has more layers for every sheet than one that is right, and a count that takes a sheet for two has fewer. How many a right one has depends on --least and on the scroll: 1.0 in
PHerc. 332 and 1.1 in PHerc. Paris 4. So compare programs with one setting and on one scroll, and near the axis and far from it one at a time (--from-axis): a mean over all of it can come out right for a count
that is not, as it did in Paris 4. bench/weight.py asks the same question in another way. All programs are asked at the same places and for the same layers. The ranges are 90% intervals over the places, drawn again
2,000 times.
"""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates
from scipy.signal import find_peaks
from scipy.spatial import cKDTree

from axwraps import Wraps, surface, tifxyz, turns
from axwraps.volume import Volume

SIDE, DEEP, GRID, STEP, TILES = 260, 75, 16, 0.5, 4  # voxels: the square, how far in and out, from one point of a sheet to the next that is used, and between two depths; tiles on a side of the square


def points(source, axis, places):
    """Points on the sheets of a program near the places (z, y, x), their normals, outwards, and the winding there."""
    name, _, k = str(source).partition("*")
    tree, P, N, V = cKDTree(places), [], [], []
    for f in tifxyz.find([name]):
        g, m = tifxyz.read(f)[0][..., ::-1], float(k or 1 / json.loads((Path(f) / "meta.json").read_text()).get("mesh_scale", 1))
        thin = max(1, round(GRID / max(np.nanmedian(np.linalg.norm(np.diff(g[::7], axis=1), axis=-1)) * m, 1e-3)))  # about as many points on the sheets of everybody
        g = g[::thin, ::thin] * m + (m - 1) / 2
        n = np.cross(np.gradient(g, axis=0), np.gradient(g, axis=1))
        with np.errstate(invalid="ignore", divide="ignore"):
            n /= np.linalg.norm(n, axis=-1, keepdims=True)
        t = tifffile.imread(Path(f) / "turn.tif")[::thin, ::thin].astype(np.float32)
        s = np.isfinite(g).all(-1) & np.isfinite(n).all(-1) & np.isfinite(t)
        s[s] = tree.query(g[s], distance_upper_bound=240.0)[0] < 240.0
        P.append(g[s]), N.append(n[s]), V.append(t[s])
    p, n, v = np.concatenate(P), np.concatenate(N), np.concatenate(V)
    x, y = axis(p[:, 0])
    out = n[:, 1] * (p[:, 1] - y) + n[:, 2] * (p[:, 2] - x) >= 0
    return p, np.where(out[:, None], n, -n), v


def crossing(q, p0, u, w, n):
    """The sheets of a program that cross the square: the number of each, and how high it runs over all of the square, from the inside out."""
    d = q[0] - p0
    x, z, y = d @ u, d @ w, d @ n
    s = (np.abs(x) < SIDE / 2 + 24) & (np.abs(z) < SIDE / 2 + 24) & (np.abs(y) < 2 * DEEP)
    if s.sum() < 20:
        return []
    x, z, y, v = x[s], z[s], y[s], q[2][s]
    k, out = np.round(v - v[np.argmin(x * x + z * z + 0.1 * y * y)]).astype(int), []
    X, Z = np.meshgrid(np.arange(-SIDE / 2, SIDE / 2), np.arange(-SIDE / 2, SIDE / 2))
    for j in np.unique(k):
        m = k == j
        if m.sum() >= 30:
            h = LinearNDInterpolator(np.c_[x[m], z[m]], y[m])(X, Z)
            if np.isfinite(h).mean() > 0.8 and abs(np.nanmedian(h)) < DEEP:
                out.append((j, np.where(np.isfinite(h), h, np.nanmedian(h))))
    return sorted(out, key=lambda h: np.median(h[1]))


def along(g):
    """From -1 to 1: how much more of what is seen in a slice are fibres along the wrap than upright ones, the mean of the tiles."""
    f, k = gaussian_filter(g, 1.0) - gaussian_filter(g, 6.0), SIDE // TILES
    a, b = ((q[:k * TILES, :k * TILES] ** 2).reshape(TILES, k, TILES, k).sum((1, 3)) for q in np.gradient(f))  # it changes upwards across fibres along the wrap, and along the wrap across upright ones
    return ((a - b) / np.maximum(a + b, 1e-9)).mean()


def place(scan, p0, all_, least):
    """One place: for every program the layers from the first to the last where it has sheets, how many sheets it has in between, and how many the first program has there; and for every layer how far it is from a sheet of the first program, 0.5 being halfway to the next."""
    p, n, _ = all_[0]
    near = cKDTree(p).query_ball_point(p0, 45.0)
    if len(near) < 4:
        return [], []
    n = n[near].mean(0)
    n = n / np.linalg.norm(n)
    u = np.cross(n, [1.0, 0, 0])
    u /= np.linalg.norm(u)
    w = np.cross(u, n)  # u along the wrap, w up the scroll
    e = np.array([a * (SIDE / 2 + 2) * u + b * (SIDE / 2 + 2) * w + c * (DEEP + 25) * n for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)])
    lo, hi = np.floor(p0 + e.min(0)).astype(int) - 2, np.ceil(p0 + e.max(0)).astype(int) + 3
    sheets = [crossing(q, p0, u, w, n) for q in all_]
    H = sheets[0]
    run = max(np.split(np.arange(len(H)), np.flatnonzero(np.abs(np.diff([j for j, _ in H])) != 1) + 1), key=len) if H else []  # the longest run of sheets without one missing
    if len(run) < 4:
        return [], []
    cube = scan.box(lo, hi).astype(np.float32)
    if (cube > 0).mean() < 0.6:
        return [], []
    H = [H[i][1] for i in run]
    X, Z = np.meshgrid(np.arange(-SIDE / 2, SIDE / 2), np.arange(-SIDE / 2, SIDE / 2))
    base, y, r = p0 - lo + X[..., None] * u + Z[..., None] * w, [], []
    for a, b in zip(H[:-1], H[1:]):
        k = max(round((np.median(b) - np.median(a)) / STEP), 1)
        for i in range(k + (b is H[-1])):
            h = a + (b - a) * i / k
            r.append(along(map_coordinates(cube, np.moveaxis(base + h[..., None] * n, -1, 0).astype(np.float32), np.float32, order=1, mode="nearest")))
            y.append(np.median(h))
    y = np.array(y)
    layers = y[find_peaks(np.r_[-1, gaussian_filter1d(r, 1.5), -1], prominence=least)[0] - 1]
    own, out = (np.array([np.median(h) for h in H]), np.arange(len(H))), []
    for i, q in enumerate(sheets):
        m = own if i == 0 else tuple(np.array([(np.median(h), j) for j, h in q]).reshape(-1, 2).T)
        k = layers[(layers >= max(m[0][0], own[0][0]) - 2) & (layers <= min(m[0][-1], own[0][-1]) + 2)] if len(m[0]) > 2 else []
        if len(k) > 2:
            count = lambda s: abs(float(np.diff(np.interp([k[0], k[-1]], *s))[0]))  # by the numbers of its sheets, so that one with a hole there counts as well
            out.append((i, len(k) - 1, count(m), count(own)))
    far = np.interp(layers, *own) % 1
    return out, np.minimum(far, 1 - far)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps")
    p.add_argument("sheets", nargs="+", metavar="NAME=FOLDER")
    p.add_argument("--places", type=int, default=60)
    p.add_argument("--from-axis", type=float, nargs=2, metavar=("R0", "R1"), help="only places that are so many voxels from the axis (otherwise everywhere but in the core)")
    p.add_argument("--seed", type=int, default=30)
    p.add_argument("--scan")
    p.add_argument("--least", type=float, default=0.015, help="how much more than on both sides of it the fibres have to lie along the wrap for a layer; from -1, all of them upright, to 1, all of them along the wrap")
    a = p.parse_args()
    w = Wraps.load(a.wraps)
    c, (z0, z1) = w.centre, (w.box[0][0], w.box[1][0])
    x, y = w.axis(c[:, 0])
    r = np.hypot(c[:, 2] - x, c[:, 1] - y)
    inside = np.flatnonzero(((r > a.from_axis[0]) & (r < a.from_axis[1]) if a.from_axis else turns.outside(w)) & (c[:, 0] > z0 + 224) & (c[:, 0] < z1 - 224))
    places = c[np.random.default_rng(a.seed).choice(inside, a.places, replace=False)].astype(float)
    scan = Volume(str(surface.scan_for(w.path, a.scan)), cache=None)
    names = [q.split("=", 1)[0] for q in a.sheets]
    near = []
    for q in a.sheets:
        t = points(q.split("=", 1)[1], w.axis, places)
        near.append([tuple(s[k] for s in t) for k in cKDTree(t[0]).query_ball_point(places, 230.0)])
    with ThreadPoolExecutor(4) as ex:
        found = [r for r in ex.map(lambda i: place(scan, places[i], [q[i] for q in near], a.least) if all(len(q[i][0]) > 50 for q in near) else ([], []), range(len(places))) if r[0]]
    far = np.concatenate([r[1] for r in found])
    print(f"{len(found)} of {len(places)} places; {(far < 0.125).mean():.0%} of the layers are less than an eighth of the way to the next sheet from a sheet of {names[0]} (by chance: 25%)")
    for i, name in enumerate(names):
        x = np.array([q[1:] for r in found for q in r[0] if q[0] == i], float).reshape(-1, 3)
        if len(x) < 5:
            print(f"  {name}: too few places")
            continue
        b = x[np.random.default_rng(0).integers(0, len(x), (2000, len(x)))].sum(1)
        lo, hi = np.percentile(b[:, 0] / b[:, 1], (5, 95))
        print(f"  {name}: {len(x)} places, {x[:, 0].sum():.0f} layers, {x[:, 1].sum():.0f} sheets: {x[:, 0].sum() / x[:, 1].sum():.2f} layers for every sheet ({lo:.2f} to {hi:.2f}); {100 * x[:, 1].sum() / x[:, 2].sum():.0f} sheets for every 100 of {names[0]}")


if __name__ == "__main__":
    main()
