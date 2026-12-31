"""Does a surface stay on its sheet, or does it cut through others? How much of what a program has unrolled runs across the papyrus instead of along it.

    python bench/across.py wraps.npz AxWraps=sheets [NAME=FOLDER*0.25 ...] [--z Z0 Z1] [--own AxWraps]

* wraps.npz: what `axwraps number` or `unroll` wrote for the region. Only its patches are taken from it, the small pieces of marked line and the way that they face, and not their numbers
* NAME=FOLDER: the surfaces of a program, tifxyz; *0.25 when they are in voxels of the whole scan and their meta.json does not say it (`mesh_scale`)
* --own NAME: these are the sheets that were cut out by the numbers of wraps.npz. Then it also says how much of the papyrus that has a number lies on the sheet of its number, less than 6 voxels from it: the rest got lost

Sheets of papyrus lie on each other, and none goes through its neighbours. A surface that does has left its sheet, most often to join two ends that are not neighbours, where a corner of the scroll is broken off.
Unrolled it looks like the grain of wood. So every 20 voxels of a surface the patches that it touches (of the nearest six those less than 3 voxels above or below it) are asked which way they face: the same way,
to within 30 degrees, or another, by more than 40. The part of them that face another way, taken over some 40 voxels around, says how far the surface is across there.

A surface on its own sheet touches a stray line now and then, so little is said by 10%. In PHerc. 332, where people drew lines, the sheets are right in 94% of the places with less than 6%, and in half of those with
more than 22%. A place without patches near it says nothing and is left out. A wrong number is not seen here either: a surface can jump to the next sheet through a gap (`held.py` and `layers.py` ask for the numbers).
"""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree

from axwraps import Wraps, tifxyz

EVERY, SMOOTH, TOUCH, NEAR = 20.0, 10.0, 3.0, 16.0  # voxels: from one place to the next, over how many the direction of a surface is taken, and how far a patch may be off in depth and in all
ALONG, ACROSS, AROUND = 0.87, 0.77, 2.0             # cosines of 30 and 40 degrees; the shares are taken over so many places
MORE = 0.1, 0.3, 0.5


def sheet(folder, scale, z):
    """Places on a surface (z, y, x), the way it faces there, and how far apart they are."""
    meta = json.loads((folder / "meta.json").read_text()) if (folder / "meta.json").exists() else {}
    g, step = tifxyz.read(folder)
    g = tifxyz.scaled(g, float(scale or 1 / meta.get("mesh_scale", 1)))[..., ::-1]
    step *= float(scale or 1 / meta.get("mesh_scale", 1))
    k, ok = max(round(EVERY / step), 1), np.isfinite(g[..., 0])
    if z:
        ok &= (g[..., 0] >= z[0]) & (g[..., 0] < z[1])
    if ok.sum() < 400:
        return None
    w = nd.gaussian_filter(ok.astype(np.float32), SMOOTH / step) + 1e-6
    s = np.stack([nd.gaussian_filter(np.where(ok, g[..., c], 0), SMOOTH / step) / w for c in range(3)], -1)
    n = np.cross(np.gradient(s, axis=0), np.gradient(s, axis=1))
    n /= np.linalg.norm(n, axis=-1, keepdims=True) + 1e-9
    at = np.s_[k // 2::k, k // 2::k]
    return np.where(ok[at][..., None], g[at], np.nan), n[at], step * k


def across(tree, facing, places, normal):
    """At every place, which part of the patches that the surface touches face another way; nan where there are none."""
    ok = np.isfinite(places[..., 0])
    p, n, one, other = places[ok], normal[ok], np.zeros(ok.shape, np.float32), np.zeros(ok.shape, np.float32)
    d, i = tree.query(p, k=6, distance_upper_bound=NEAR)
    same, else_ = np.zeros(len(p), np.float32), np.zeros(len(p), np.float32)
    for k in range(6):
        s = np.flatnonzero(np.isfinite(d[:, k]))
        m = facing[i[s, k]]
        touch, cosine = np.abs(((p[s] - tree.data[i[s, k]]) * m).sum(1)) <= TOUCH, np.abs((n[s] * m).sum(1))
        same[s] += touch & (cosine > ALONG)
        else_[s] += touch & (cosine < ACROSS)
    one[ok], other[ok] = same, else_
    one, other, some = (nd.gaussian_filter(q, AROUND) for q in (one, other, ok.astype(np.float32)))
    return np.where(one + other > 0.15 * some, other / np.maximum(one + other, 1e-6), np.nan)[ok]


def own(w, folders, scale, z):
    """How much of the papyrus with a number lies on the sheet of its number, only on others, and on none."""
    s = np.flatnonzero(w.main & (w.confidence >= 0.5) & (w.size > 0) & (w.centre[:, 0] >= z[0]) & (w.centre[:, 0] < z[1]))
    s = np.random.default_rng(0).choice(s, min(len(s), 400000), replace=False)
    P, W = [], []
    for f in folders:
        meta = json.loads((f / "meta.json").read_text())
        g = tifxyz.scaled(tifxyz.read(f)[0], float(scale or 1 / meta.get("mesh_scale", 1)))[..., ::-1]
        g = g[np.isfinite(g[..., 0]) & (g[..., 0] > z[0] - 8) & (g[..., 0] < z[1] + 8)]
        P.append(g), W.append(np.full(len(g), meta["wrap"]))
    P, W = np.concatenate(P), np.concatenate(W)
    d, i = cKDTree(P).query(w.centre[s], k=24, distance_upper_bound=6, workers=6)
    there, size = np.isfinite(d), w.size[s] / w.size[s].sum()
    mine = (there & (W[np.minimum(i, len(W) - 1)] == w.wrap[s][:, None])).any(1)
    return size[mine].sum(), size[~mine & there.any(1)].sum(), size[~there.any(1)].sum()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps")
    p.add_argument("surfaces", nargs="+", metavar="NAME=FOLDER")
    p.add_argument("--z", type=float, nargs=2)
    p.add_argument("--own", nargs="+", default=[], metavar="NAME")
    a = p.parse_args()
    w = Wraps.load(a.wraps)
    z = a.z or (w.box[0][0], w.box[1][0])
    s = (w.size > 0) & (w.centre[:, 0] > z[0] - 40) & (w.centre[:, 0] < z[1] + 40)
    tree, facing = cKDTree(w.centre[s].astype(np.float32)), w.normal[s].astype(np.float32)
    print(f"{s.sum()} patches in slices {z[0]:.0f} to {z[1]:.0f}; of the surfaces of each program, the part that runs across more than " + ", ".join(f"{q:.0%}" for q in MORE) + " of the patches that it touches:")
    for name, _, where in (q.partition("=") for q in a.surfaces):
        folder, _, scale = where.partition("*")
        folders = tifxyz.find([Path(folder)])
        with ThreadPoolExecutor(6) as ex:
            S = [q for q in ex.map(lambda f: sheet(f, scale, z), folders) if q is not None]
            r = np.concatenate(list(ex.map(lambda q: across(tree, facing, *q[:2]), S)))
        seen = r[np.isfinite(r)]
        print(f"  {name}: " + ", ".join(f"{(seen > q).mean():.1%}" for q in MORE) + f"  ({len(r) * S[0][2]**2 / 1e6:.0f} million square voxels, {len(S)} surfaces; no patch near {1 - len(seen) / len(r):.1%} of them)", flush=True)
        if name in a.own:
            print("    of the papyrus with a number {:.1%} lies on the sheet of its number, {:.1%} on another, {:.1%} on none".format(*own(w, folders, scale, z)), flush=True)


if __name__ == "__main__":
    main()
