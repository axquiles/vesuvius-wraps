"""Does a sheet keep its number? Wrap files, and sheets that were written, against ATLAS-15k: 14,678 patches in 28 scrolls, each of them traced on one single sheet.

    python bench/atlas.py ATLAS wraps.npz [another.npz ...] [--sheetwalk FOLDER] [--sheets NAME=FOLDER ...] [--scroll PHerc1447]

* ATLAS: the folder `data` of https://huggingface.co/datasets/Qualzz20/ATLAS-15k (Samir Lerognon, MIT; 8.6 GB, read with pyarrow)
* wraps.npz: what `axwraps number` or `join` wrote; several files of one scroll are asked at the same points
* --sheetwalk: the count that sheetwalk publishes for this scroll (ROLL-count.tar.xz in its release scrolls-1.1.0)
* --sheets: folders with one tifxyz surface per wrap, the number at the end of the name: what `axwraps sheets` or sheetwalk write

The points of one patch should all have one number: the first table is the share of points with the number that most points of their patch have. And
they should all lie on one of the sheets: the second one is the share within 3, 4 and 6 voxels of the sheet that has most of the patch (measured along
the normal of the patch; what all patches are off by, in the middle, is taken away first, because a sheet can be drawn on its face or on its middle).
The ranges are 90% intervals over the patches, which are drawn again 4,000 times. The patches of PHerc. 9B and 1451 were traced on another scan than the
one of the surface prediction, and sheetwalk counted PHerc. 139 and 814 on another scan: those can not be compared like this.
"""
import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from paris4 import TURN, Ours, Sheetwalk, differences, same_sheet, share, unwrap_grid
from axwraps import tifxyz
from axwraps.region import angle_of

NEAR = 3, 4, 6  # voxels


def grids(folder, scroll, every=8):
    """The patches of one scroll as grids of points (z, y, x), one node in 8 of every row and column: 16 voxels. nan where there is nothing."""
    import pyarrow.parquet as pq
    for f in sorted(Path(folder).rglob("*.parquet")):
        t = pq.read_table(f, columns=["x", "y", "z"], filters=[("scroll", "=", scroll)])
        for i in range(len(t)):
            g = np.stack([np.stack([np.asarray(r.values, float)[::every] for r in t[k][i].values[::every]]) for k in "zyx"], -1)
            yield np.where((g > 0).all(-1)[..., None], g, np.nan)


def points(patches, axis, z0, z1, least=60):
    """What lies between two heights: points, patch, the turn around the axis, continuous along every patch, and the normal (nan at the rim)."""
    P, G, T, N = [], [], [], []
    for g in patches:
        ok = np.isfinite(g[..., 0]) & (np.nan_to_num(g[..., 0]) >= z0) & (np.nan_to_num(g[..., 0]) < z1)
        if ok.sum() < least:
            continue
        t = np.zeros(ok.shape)
        t[ok] = angle_of(g[ok], axis) / TURN % 1
        t = unwrap_grid(t, ok)
        s = np.isfinite(t)
        n = np.cross(np.gradient(g, axis=0), np.gradient(g, axis=1))
        with np.errstate(all="ignore"):
            N.append((n / np.linalg.norm(n, axis=-1, keepdims=True))[s])
        P.append(g[s])
        T.append(t[s])
        G.append(np.full(s.sum(), len(G)))
    if not P:
        raise SystemExit("no patch passes through this region")
    return np.concatenate(P), np.concatenate(G), np.concatenate(T), np.concatenate(N)


def surface(folder, z0, z1, fine=4.0):
    """Points (z, y, x) of one surface between two heights, about every 4 voxels, and those of its two ends."""
    g, step = tifxyz.read(folder)
    g = g[..., ::-1].astype(np.float64)
    here = (np.nan_to_num(g[..., 0]) > z0 - 40) & (np.nan_to_num(g[..., 0]) < z1 + 40)
    rows = np.flatnonzero(here.any(1))
    if len(rows) < 2:
        return np.zeros((0, 3)), np.zeros((0, 3))
    g = g[rows[0]:rows[-1] + 1]
    full = np.isfinite(g[..., 0])
    s = full.any(1)
    ends = np.concatenate([g[s, full[s].argmax(1)], g[s, full.shape[1] - 1 - full[s][:, ::-1].argmax(1)]])
    k = max(1, round(step / fine))
    for ax in (0, 1):
        a, b = np.take(g, range(g.shape[ax] - 1), ax), np.take(g, range(1, g.shape[ax]), ax)
        shape = list(a.shape)
        shape[ax] *= k
        g = np.stack([a + (b - a) * (t / k) for t in range(k)], ax + 1).reshape(shape)
    return g[np.isfinite(g).all(-1)], ends


def offsets(folders, P, N, z0, z1, axis, aside=5.0, far=30.0, threads=4):
    """How far every sheet is from every point, along the normal there (nan: it does not pass next to it), the numbers of the sheets, and the direction in which a turn ends."""
    tree = {}

    def one(f):
        q, ends = surface(f, z0, z1)
        e = np.full(len(P), np.nan, np.float32)
        if len(q) > 50:
            d, i = cKDTree(q).query(P, distance_upper_bound=far, workers=2)
            s = np.flatnonzero(np.isfinite(d) & np.isfinite(N).all(1))
            x = ((q[i[s]] - P[s]) * N[s]).sum(1)
            e[s] = np.where(d[s] ** 2 - x**2 < aside**2, x, np.nan)
        return e, angle_of(ends, axis) if len(ends) else np.zeros(0)
    folders = [f for f in folders if re.search(r"-?\d+$", f.name)]
    with ThreadPoolExecutor(threads) as ex:
        r = list(ex.map(one, folders))
    ends = np.concatenate([a for _, a in r])
    count = np.histogram(ends, 72, (-np.pi, np.pi))[0]
    cut = (np.argmax(count + np.roll(count, 1) + np.roll(count, -1)) + 0.5) / 72 - 0.5  # turns
    return np.stack([e for e, _ in r]), np.array([int(re.search(r"-?\d+$", f.name).group()) for f in folders]), cut


def on_one_sheet(folders, P, G, T, N, z0, z1, axis, threads=4):
    """For every limit in NEAR: which points lie on the sheet that has most of their patch. Where a turn ends (within 30 degrees) the patch goes on on the next sheet."""
    E, number, cut = offsets(folders, P, N, z0, z1, axis, threads=threads)
    i = np.where(np.isfinite(E), np.abs(E), 99).argmin(0)
    off = np.median(E[i, np.arange(len(P))][np.nanmin(np.where(np.isfinite(E), np.abs(E), 99), 0) < 8])
    A = np.where(np.isfinite(E), np.abs(E - off), 99)
    i, d = A.argmin(0), A.min(0)
    n, best = number[i], None
    for way in (1, -1):  # the number goes up or down past the end of a turn
        hit = np.zeros((len(NEAR), len(P)), bool)
        for k in np.unique(G):
            s = np.flatnonzero(G == k)
            near = d[s] < NEAR[-1]
            if not near.any():
                continue
            u, c = np.unique(n[s][near], return_counts=True)
            m = n[s] == u[c.argmax()]
            top = (m & near).sum()
            for turn in (np.floor(T[s].min()) + cut % 1 + np.arange(-1, 3)):
                if T[s].min() - 1 / 12 < turn < T[s].max() + 1 / 12:
                    for x in np.linspace(max(turn - 1 / 12, T[s].min()), min(turn + 1 / 12, T[s].max()), 25):
                        q = n[s] - way * (T[s] > x)
                        u, c = np.unique(q[near], return_counts=True)
                        if c.max() > top:
                            top, m = c.max(), q == u[c.argmax()]
            for j, limit in enumerate(NEAR):
                hit[j, s] = m & (d[s] < limit)
        if best is None or hit[-1].sum() > best[-1].sum():
            best = hit
    return best, off


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("atlas")
    p.add_argument("wraps", nargs="+")
    p.add_argument("--sheetwalk")
    p.add_argument("--sheets", nargs="*", default=[], metavar="NAME=FOLDER")
    p.add_argument("--everywhere", action="store_true", help="count the patches that one of the folders does not reach too")
    p.add_argument("--scroll", help="name in ATLAS-15k; without it, the one in the path of the surface prediction")
    p.add_argument("--z", type=float, nargs=2, help="only the patches between these heights")
    a = p.parse_args()
    ours = {Path(f).stem: Ours(f) for f in a.wraps}
    w = next(iter(ours.values())).w
    scroll = a.scroll or next(k for k in str(w.path).split("/") if k.startswith("PHerc"))
    z0, z1 = a.z or (w.box[0][0] + 24, w.box[1][0] - 24)
    P, G, T, N = points(grids(a.atlas, scroll), w.axis, z0, z1)
    names = ours | ({"sheetwalk": Sheetwalk(a.sheetwalk, P[:, 0].min(), P[:, 0].max())} if a.sheetwalk else {})
    k = G[-1] + 1
    same_sheet(f"on {k} patches of {scroll}", P, G, k, T, {q: f.at(P) for q, f in names.items()})
    s = np.isfinite(N).all(1)
    P, G, T, N = P[s], G[s], T[s], N[s]
    draws, total = np.random.default_rng(0).integers(0, k, (4000, k)), np.bincount(G, minlength=k).astype(float)
    hits, passes = {}, []
    for q in a.sheets:
        name, folder = q.split("=", 1)
        hits[name], off = on_one_sheet(tifxyz.find([folder]), P, G, T, N, z0, z1, w.axis)
        passes.append(np.bincount(G, hits[name][-1], k) > 0.1 * total)
        print(f"  {name}: its sheets are {off:+.1f} voxels from the patches, in the middle")
    if len(hits) > 1 and not a.everywhere:  # folders with some of the wraps only: the patches that all of them reach
        total = np.where(np.logical_and.reduce(passes), total, 0)
        hits = {q: h & (total[G] > 0) for q, h in hits.items()}
        print(f"  on the {(total > 0).sum()} patches with a tenth of their points or more on a sheet of every folder:")
    for j, limit in enumerate(NEAR if hits else ()):
        r = {q: share(np.bincount(G, h[j], k), total, draws) for q, h in hits.items()}
        print(f"  within {limit} voxels of the sheet that has most of their patch: " + "; ".join(f"{q} {t}" for q, (t, _) in r.items()) + differences(r))


if __name__ == "__main__":
    main()
