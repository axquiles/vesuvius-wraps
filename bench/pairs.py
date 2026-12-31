"""Does a count follow a sheet a long way? Wrap files against the pairs of ATLAS-30K: 587,529 pairs of patches that lie on one continuous sheet, in 35 scrolls, with the distance between them along it.

    python bench/pairs.py ATLAS wraps.npz [another.npz ...] [--sheetwalk FOLDER] [--scroll PHerc0800] [--z 11520 12544] [--apart ATLAS15K]

* ATLAS: the folder of https://huggingface.co/datasets/Qualzz20/ATLAS-30K (Samir Lerognon, MIT; 15 GB, read with pyarrow)
* wraps.npz: what `axwraps number` or `join` wrote; several files of one scroll are asked at the same points
* --sheetwalk: the count that sheetwalk publishes for this scroll (ROLL-count.tar.xz in its release scrolls-1.1.0)
* --apart: the folder `data` of ATLAS-15k. The network of `axwraps surface` learnt from those patches, so a count that starts from it is only
  tested by what is not beside them: pairs whose two patches are both more than 64 voxels away from every point of ATLAS-15k

Walking along one sheet its number only changes where a turn ends, so the numbers of two patches of one sheet differ by the turns between them. How many those
are follows from the distance along the sheet; pairs where it is not clear are left out. Whether its numbers grow or fall with the angle every count says itself;
trying both and taking the better one would be a toss where a scroll has few pairs. In a group of n patches every pair weighs 1 / (n - 1): one large
sheet does not count for all the others. The ranges are 90% intervals over the groups, which are drawn again 4,000 times.
"""
import argparse
from pathlib import Path

import numpy as np

from paris4 import TURN, Ours, Sheetwalk, differences, share
from axwraps.region import angle_of

FAR = 0, 5, 10, 20, 40, 1000  # mm along the sheet
APART = 64  # voxels from any patch that the network of ``surface`` has seen


def patches(folder, scroll, z0, z1, around=48, every=8):
    """The patches with their centre between two heights: names, groups, centres (z, y, x), the voxel in mm, and for every patch the nodes within
    ``around`` voxels of the centre."""
    import pyarrow.parquet as pq
    names, groups, C, um, P, G = [], [], [], [], [], []
    for f in sorted((Path(folder) / "surfaces").glob("*.parquet")):
        t = pq.ParquetFile(f)
        for r in range(t.num_row_groups):
            q = t.read_row_group(r, columns=["id", "scroll", "group_uuid", "centre_xyz", "voxel_um"]).to_pydict()
            k = [i for i, (s, c) in enumerate(zip(q["scroll"], q["centre_xyz"])) if s == scroll and z0 <= c[2] < z1]
            if not k:
                continue
            g = t.read_row_group(r, columns=["x", "y", "z"])
            for i in k:
                x = np.stack([np.stack([np.asarray(v.values, np.float32)[::every] for v in g[a][i].values[::every]]) for a in "zyx"], -1).reshape(-1, 3)
                c = np.array(q["centre_xyz"][i][::-1], float)
                x = x[(x > 0).all(1)].astype(float)
                d = np.linalg.norm(x - c, axis=1)
                if not len(x) or d.min() > around:
                    continue
                c = x[d.argmin()]
                x = x[np.linalg.norm(x - c, axis=1) < around]
                P.append(x)
                G.append(np.full(len(x), len(C)))
                names.append(q["id"][i])
                groups.append(q["group_uuid"][i] or "")
                C.append(c)
                um.append(q["voxel_um"][i])
    if not C:
        raise SystemExit("no patch passes through this region")
    return names, np.array(groups), np.array(C), np.array(um), np.concatenate(P), np.concatenate(G)


def couples(folder, names):
    """The pairs with both patches in ``names``: two indices and the distance along the sheet, mm."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    t = pq.read_table(next((Path(folder) / "pairs").glob("*.parquet")), columns=["surface_a", "surface_b", "distance_mm"])
    known = pa.array(names)
    i, j = pc.index_in(t["surface_a"], known), pc.index_in(t["surface_b"], known)
    s = pc.and_(pc.is_valid(i), pc.is_valid(j))
    return i.filter(s).to_numpy(), j.filter(s).to_numpy(), t["distance_mm"].filter(s).to_numpy()


def apart(folder, scroll, C, pairs):
    """Of the ``pairs`` those with both patches away from every patch of ATLAS-15k."""
    from scipy.spatial import cKDTree

    from atlas import grids
    P = [g[np.isfinite(g[..., 0])] for g in grids(folder, scroll)]
    if not P:
        return pairs
    new = cKDTree(np.concatenate(P)).query(C)[0] > APART
    s = new[pairs[0]] & new[pairs[1]]
    return tuple(q[s] for q in pairs)


def between(C, um, axis, i, j, mm):
    """Turns around the axis from patch i to patch j along their sheet (the sign: which way), nan where the distance does not tell."""
    x, y = axis(C[:, 0])
    r, t = np.hypot(C[:, 1] - y, C[:, 2] - x), angle_of(C, axis) / TURN
    short, d = (t[j] - t[i] + 0.5) % 1 - 0.5, mm / um[i] * 1000
    turns = short[:, None] + np.arange(-6, 7)
    e = np.abs(np.hypot(turns * TURN * ((r[i] + r[j]) / 2)[:, None], (C[j, 0] - C[i, 0])[:, None]) - d[:, None])
    o = np.argsort(e, 1)
    first, second = (np.take_along_axis(e, o[:, k:k + 1], 1)[:, 0] for k in (0, 1))
    best = np.take_along_axis(turns, o[:, :1], 1)[:, 0]
    return np.where((first < 0.2 * d + 40) & (second > 2 * first + 0.1 * d + 40), best, np.nan)


def on_centre(n, G, P, C, axis, way):
    """One number per patch, at its centre: what most of its nodes say (nan when no number has more than half of them)."""
    t, c = angle_of(P, axis) / TURN, angle_of(C, axis) / TURN
    v, out = n - way * ((t - c[G] + 0.5) % 1 - 0.5), np.full(len(C), np.nan)
    first = np.searchsorted(G, np.arange(len(C) + 1))
    for k in range(len(C)):
        q = v[first[k]:first[k + 1]]
        q = q[np.isfinite(q)]
        if len(q) >= 4:
            m = np.median(q - np.floor(q[0]))  # the numbers of one patch differ by whole turns
            u, h = np.unique(np.round(q - np.floor(q[0]) - m).astype(int), return_counts=True)
            if 2 * h.max() > len(q):
                out[k] = np.median(q[np.round(q - np.floor(q[0]) - m).astype(int) == u[h.argmax()]])
    return out


def follow(names, groups, C, um, P, G, pairs, axis, counts, ways, log=print):
    """What every count says of every pair. Returns the group of each pair, its weight, the distance in mm and, per count, by how many wraps it is off
    (nan: no number). ``counts`` = {name: number of every node, changing evenly along a sheet}; ``ways`` = {name: 1 if it grows with the angle, -1 if it falls}."""
    i, j, mm = pairs
    turns = between(C, um, axis, i, j, mm)
    s = np.isfinite(turns)
    i, j, mm, turns = (q[s] for q in (i, j, mm, turns))
    if not len(i):
        raise SystemExit("no pair passes through this region")
    E = {}
    for name, n in counts.items():
        c = on_centre(n, G, P, C, axis, ways[name])
        E[name] = np.round(c[j] - c[i] - ways[name] * turns)
    u, g = np.unique(groups[i], return_inverse=True)
    of = np.array([len(np.unique(np.concatenate([i[g == k], j[g == k]]))) for k in range(len(u))])
    log(f"{len(i)} of {len(s)} pairs, {of.sum()} patches, {len(u)} groups; with a number in both: " + ", ".join(f"{k} {np.isfinite(e).mean():.1%}" for k, e in E.items()))
    return g, 1 / np.maximum(of[g] - 1, 1), mm, E


def table(g, weight, mm, E, log=print):
    """The share of the pairs that have the right difference, by distance; where every count has a number."""
    has, n = np.logical_and.reduce([np.isfinite(e) for e in E.values()]), g.max() + 1
    draws = np.random.default_rng(0).integers(0, n, (4000, n))
    for a, b in list(zip(FAR, FAR[1:])) + [(FAR[0], FAR[-1])]:
        k = has & (mm >= a) & (mm < b)
        if k.sum() < 20:
            continue
        total = np.bincount(g, weight * k, n)
        r = {q: share(np.bincount(g, weight * (k & (e == 0)), n), total, draws) for q, e in E.items()}
        log(f"  {'all' if (a, b) == (FAR[0], FAR[-1]) else f'{a} to {b} mm' if b < FAR[-1] else f'more than {a} mm'}, {k.sum()} pairs: " + "; ".join(f"{q} {t}" for q, (t, _) in r.items()) + differences(r))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("atlas")
    p.add_argument("wraps", nargs="+")
    p.add_argument("--sheetwalk")
    p.add_argument("--scroll", help="name in ATLAS-30K; without it, the one in the path of the surface prediction")
    p.add_argument("--z", type=float, nargs=2, help="only the patches between these heights")
    p.add_argument("--apart", metavar="ATLAS15K", help="only pairs that are not beside a patch of ATLAS-15k, from which the network of `surface` learnt")
    a = p.parse_args()
    ours = {Path(f).stem: Ours(f) for f in a.wraps}
    w = next(iter(ours.values())).w
    scroll = a.scroll or next(k for k in str(w.path).split("/") if k.startswith("PHerc"))
    z0, z1 = a.z or (w.box[0][0] + 24, w.box[1][0] - 24)
    names, groups, C, um, P, G = patches(a.atlas, scroll, z0, z1)
    asked = ours | ({"sheetwalk": Sheetwalk(a.sheetwalk, P[:, 0].min(), P[:, 0].max())} if a.sheetwalk else {})
    counts, ways = {k: f.at(P) for k, f in asked.items()}, {k: f.way for k, f in asked.items()}
    print(f"{scroll}, z {z0:.0f} to {z1:.0f}, {len(C)} patches")
    pairs = couples(a.atlas, names)
    table(*follow(names, groups, C, um, P, G, apart(a.apart, scroll, C, pairs) if a.apart else pairs, w.axis, counts, ways))


if __name__ == "__main__":
    main()
