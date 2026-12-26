"""How right are the numbers? A numbering of PHerc. Paris 4 against what people counted and marked by hand, alone or next to the published count of sheetwalk and to the two solved together, at the same points.

    python bench/paris4.py wraps.npz ANNOTATIONS [--patches FOLDER] [--sheetwalk PHercParis4] [--joined joined.npz] [--z 8192 11264]

* wraps.npz: `vesuvius-wraps number --scroll PHercParis4 --z 8192 11264 -o wraps.npz`
* ANNOTATIONS: a folder with relative_windings.json, abs_winding.json and same_windings.json of the spiral dataset of this scroll
  (https://dl.ash2txt.org/datasets/spiral_datasets/PHercParis4/)
* --patches: the folder `verified_patches` of the same dataset, one tifxyz folder per patch
* --sheetwalk: the folder `PHercParis4` of the count that sheetwalk publishes (PHercParis4-count.tar.xz in its release scrolls-1.1.0,
  https://github.com/musicowololo-source/sheetwalk)
* --joined: `vesuvius-wraps join wraps.npz PHercParis4 -o joined.npz`
* --z: more than one range can be given (8192 9216 10240 11264)

Two questions. Of any two points of one hand-counted group: is the number of wraps between them exact? Of the points marked along one single
sheet, and of 40 points on each of 700 patches traced by hand: how many have the number that most of them have? The ranges are 90% intervals over the groups, which are drawn again 4,000 times.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from vesuvius_wraps import Wraps
from vesuvius_wraps.region import angle_of

TURN = 2 * np.pi


class Ours:
    def __init__(self, file):
        self.w = Wraps.load(file)

    def at(self, p):
        """A number that grows evenly along a sheet, wrap + turn, so that two points of one sheet differ by the angle between them."""
        w = self.w
        n, _, k = w.at(p, reach=6, processes=8)
        here, there = angle_of(p, w.axis), angle_of(w.centre[np.maximum(k, 0)].astype(float), w.axis)
        return np.where(n > -9999, n - w.sense * np.round((here - there) / TURN) + w.sense * here / TURN, np.nan)


class Sheetwalk:
    """Its numbered crossings, asked the way its own tests ask: most of the crossings of the sheet through the point (4 voxels in depth, 45 aside) have to agree."""

    def __init__(self, folder, z0, z1):
        folder, parts = Path(folder), []
        u = json.loads((folder / "umbilicus.json").read_text())
        u = np.array([[p["z"], p["y"], p["x"]] for p in u.get("control_points", u)], float)
        self.axis = u[np.argsort(u[:, 0])]
        for f in sorted((folder / "winding_inference").iterdir()):
            if not f.is_dir():
                continue
            o, d, first, t, w, sure = (np.load(f / f"{q}.npy") for q in ("ray_origin_zyx", "ray_step_zyx", "crossing_offsets", "crossing_t", "crossing_winding", "crossing_firmness"))
            r = np.repeat(np.arange(len(o)), np.diff(first))
            s = (o[r, 0] >= z0 - 60) & (o[r, 0] < z1 + 60) & (w != np.iinfo(np.int16).min)
            r = r[s]
            parts.append((o[r] + t[s][:, None] * d[r], d[r] / np.linalg.norm(d[r], axis=1, keepdims=True), w[s].astype(int), sure[s]))
        self.p, self.n, self.w, self.sure = (np.concatenate(q) for q in zip(*parts))
        self.turn, self.tree = self._turn(self.p), cKDTree(self.p)

    def _turn(self, p):
        return np.arctan2(p[:, 1] - np.interp(p[:, 0], self.axis[:, 0], self.axis[:, 1]), p[:, 2] - np.interp(p[:, 0], self.axis[:, 0], self.axis[:, 2])) / TURN % 1

    def at(self, p):
        n, sure, turn = np.full(len(p), np.nan), np.zeros(len(p)), self._turn(p)
        for k, i in enumerate(self.tree.query_ball_point(p, 45.0, workers=8)):
            i = np.array(i, int)
            i = i[np.abs(((self.p[i] - p[k]) * self.n[i]).sum(1)) < 4.0]
            if len(i):
                c = self.w[i] + np.round(self.turn[i] - turn[k]).astype(int)
                v, m = np.unique(c, return_counts=True)
                j = m.argmax()
                if 2 * m[j] > m.sum():
                    n[k], sure[k] = v[j], np.median(self.sure[i][c == v[j]])
        self.last = sure
        return n + turn


def share(hits, total, draws):
    """Share and its 90% interval over the groups."""
    q = hits[draws].sum(1) / np.maximum(total[draws].sum(1), 1)
    return f"{hits.sum() / max(1, total.sum()):.1%} ({np.percentile(q, 5):.1%} to {np.percentile(q, 95):.1%})", q


def apart(n, turn, i, j, sign, way):
    """Wraps from i to j: the numbers minus the turn between the two points by the short way."""
    return np.round(sign * (n[j] - n[i] - way * ((turn[j] - turn[i] + 0.5) % 1 - 0.5))).astype(int)


def inside(z, ranges):
    return np.logical_or.reduce([(z >= a) & (z < b) for a, b in ranges])


def differences(r):
    """The last one minus each of the others, with the 90% interval, from the same drawn groups."""
    *first, last = r
    t = "; difference" if len(first) == 1 else f"; {last} minus" if first else ""
    for k in first:
        q = np.subtract(r[k][1], r[last][1]) * (100 if len(first) == 1 else -100)
        t += f"{'' if len(first) == 1 else ' ' + k} {q.mean():+.1f} ({np.percentile(q, 5):+.1f} to {np.percentile(q, 95):+.1f})" + ("," if k != first[-1] else "")
    return t


def counted(files, names, ranges, turn_of, other):
    P, G, V, g = [], [], [], 0
    for f in files:
        for c in json.loads(f.read_text())["collections"].values():
            for p in c["points"].values():
                P.append(p["p"][::-1])
                G.append(g)
                V.append(p["wind_a"])
            g += 1
    P, G, V = np.array(P, float), np.array(G), np.array(V, float)
    s = inside(P[:, 0], ranges)
    P, G, V = P[s], G[s], V[s]
    N, turn = {k: f.at(P) for k, f in names.items()}, turn_of(P)
    print(f"{len(P)} points counted by hand in {len(np.unique(G))} groups; with a number: " + ", ".join(f"{k} {np.isfinite(n).mean():.1%}" for k, n in N.items()))
    has, groups = np.logical_and.reduce([np.isfinite(n) for n in N.values()]), []
    for g in np.unique(G):
        i = np.flatnonzero((G == g) & has)
        u, v = np.triu_indices(len(i), 1)
        s = V[i[u]] != V[i[v]]
        if s.any():
            groups.append((i[u][s], i[v][s]))
    size = np.array([len(u) for u, _ in groups])
    I, J, W = np.concatenate([u for u, _ in groups]), np.concatenate([v for _, v in groups]), np.repeat(np.arange(len(groups)), size)
    real, draws = (V[J] - V[I]).astype(int), np.random.default_rng(0).integers(0, len(groups), (4000, len(groups)))
    # which way a program counts and turns is its own choice: the one that explains most, once for the whole scroll
    said = {k: max((apart(n, turn, I, J, s, w) for s in (1, -1) for w in (1, -1)), key=lambda d: np.mean(d == real)) for k, n in N.items()}
    per = lambda s: np.bincount(W[s], minlength=len(groups)).astype(float)
    for title, s in (("any two points of a group", real == real), ("neighbouring wraps", abs(real) == 1), ("2 to 3 wraps", (abs(real) > 1) & (abs(real) < 4)), ("4 to 8", (abs(real) > 3) & (abs(real) < 9)), ("9 or more", abs(real) > 8)):
        r = {k: share(per(s & (d == real)), per(s), draws) for k, d in said.items()}
        t = f"  {title}, {s.sum()} pairs: " + "; ".join(f"{k} {a}" for k, (a, _) in r.items()) + differences(r)
        print(t + ("; at most one off " + ", ".join(f"{k} {np.mean(abs(d - real)[s] <= 1):.1%}" for k, d in said.items()) if title.startswith("any") else ""))
    if other is None:
        return
    a, b = said["vesuvius-wraps"], said["sheetwalk"]
    sure = np.minimum(other.last[I], other.last[J]) >= 80
    for title, s in (("both say the same", a == b), ("the same, and sheetwalk is 80% sure of both points", (a == b) & sure), ("they differ", a != b)):
        print(f"  {title}: {s.mean():.1%} of the pairs; right there: " + "; ".join(f"{k} {share(per(s & (d == real)), per(s), draws)[0]}" for k, d in said.items()))


def same_sheet(what, P, G, k, turn, N, draws=4000):
    """Points that lie on k single sheets, with the turn along each of them already continuous: the number minus the turn has to stay the same."""
    has, draws, r = np.logical_and.reduce([np.isfinite(n) for n in N.values()]), np.random.default_rng(0).integers(0, k, (draws, k)), {}
    print(f"{len(P)} points {what}; with a number: " + ", ".join(f"{q} {np.isfinite(n).mean():.1%}" for q, n in N.items()))
    for q, n in N.items():
        best = None
        for way in (1, -1):
            hits, total = np.zeros(k), np.zeros(k)
            for g in range(k):
                i = np.flatnonzero((G == g) & has)
                if len(i):
                    e = n[i] - way * turn[i]
                    e = np.round(e - np.median(e - np.floor(e)) + 1e-6)
                    hits[g], total[g] = np.unique(e, return_counts=True)[1].max(), len(i)
            if best is None or hits.sum() > best[0].sum():
                best = hits, total
        r[q] = share(*best, draws)
    print(f"  on the wrap that most points of their sheet have, {int(best[1].sum())} points: " + "; ".join(f"{q} {a}" for q, (a, _) in r.items()) + differences(r))


def marked(file, names, ranges, turn_of):
    P, G, k = [], [], 0
    for c in json.loads(file.read_text())["collections"].values():
        p = np.array([q["p"][::-1] for q in c["points"].values()], float).reshape(-1, 3)
        p = p[inside(p[:, 0], ranges)]
        if len(p) > 1:
            P.append(p)
            G.append(np.full(len(p), k))
            k += 1
    P, G = np.concatenate(P), np.concatenate(G)
    turn = turn_of(P)
    for g in range(k):
        i = np.flatnonzero(G == g)
        turn[i] = np.unwrap(turn[i], period=1)
    same_sheet(f"marked along {k} sheets", P, G, k, turn, {q: f.at(P) for q, f in names.items()})


def unwrap_grid(a, ok):
    """Turns made continuous over a grid, from neighbour to neighbour, on its largest connected part."""
    from scipy import ndimage
    label, n = ndimage.label(ok)
    if n > 1:
        ok = label == np.bincount(label[ok]).argmax()
    r = np.full(a.shape, np.nan)
    front = [tuple(np.argwhere(ok)[0])]
    r[front[0]] = a[front[0]]
    while front:
        new = []
        for v, u in front:
            for x, y in ((v + 1, u), (v - 1, u), (v, u + 1), (v, u - 1)):
                if 0 <= x < a.shape[0] and 0 <= y < a.shape[1] and ok[x, y] and np.isnan(r[x, y]):
                    r[x, y] = r[v, u] + (a[x, y] - r[v, u] + 0.5) % 1 - 0.5
                    new.append((x, y))
        front = new
    return r


def patches(folder, names, ranges, turn_of, how_many=700, points=40, least=200):
    import tifffile
    rng, P, G, T, k = np.random.default_rng(1), [], [], [], 0
    folders = sorted(f.parent for f in folder.rglob("x.tif"))
    for i in rng.permutation(len(folders)):
        g = np.stack([tifffile.imread(folders[i] / f"{c}.tif") for c in "zyx"], -1).astype(float)
        ok = (g > 0).all(-1)
        here = ok & inside(g[..., 0], ranges)
        if here.sum() < least:
            continue
        turn = np.zeros(ok.shape)
        turn[ok] = turn_of(g[ok])
        turn = unwrap_grid(turn, ok)
        at = np.argwhere(here & np.isfinite(turn))
        if len(at) < least:
            continue
        at = at[rng.permutation(len(at))[:points]]
        P.append(g[at[:, 0], at[:, 1]])
        T.append(turn[at[:, 0], at[:, 1]])
        G.append(np.full(len(at), k))
        k += 1
        if k == how_many:
            break
    P = np.concatenate(P)
    same_sheet(f"on {k} patches traced by hand", P, np.concatenate(G), k, np.concatenate(T), {q: f.at(P) for q, f in names.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("wraps")
    p.add_argument("annotations", type=Path)
    p.add_argument("--patches", type=Path)
    p.add_argument("--sheetwalk")
    p.add_argument("--joined")
    p.add_argument("--z", type=float, nargs="+")
    a = p.parse_args()
    ours = Ours(a.wraps)
    z = a.z or [ours.w.box[0][0], ours.w.box[1][0]]
    ranges = list(zip(z[::2], z[1::2]))
    other = Sheetwalk(a.sheetwalk, min(z), max(z)) if a.sheetwalk else None
    names = {"vesuvius-wraps": ours} | ({"sheetwalk": other} if other else {}) | ({"joined": Ours(a.joined)} if a.joined else {})
    turn_of = lambda q: angle_of(q, ours.w.axis) / TURN % 1
    counted([a.annotations / q for q in ("relative_windings.json", "abs_winding.json")], names, ranges, turn_of, other)
    marked(a.annotations / "same_windings.json", names, ranges, turn_of)
    if a.patches:
        patches(a.patches, names, ranges, turn_of)


if __name__ == "__main__":
    main()
