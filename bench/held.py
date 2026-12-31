"""Does the unwrapped sheet lie where people saw the sheet? How much of a line drawn by hand is held by the surface of its own turn.

    python bench/held.py wraps.npz LINES [...] --surfaces ours=sheets [NAME=FOLDER*0.25 ...] [--level 2] [--z Z0 Z1] [--every 2]

* wraps.npz: any numbering of the scroll, or its umbilicus.json; only the axis is taken from it
* LINES: one or more of
  - a folder with .json files of VC3D, each a line or a fibre along one sheet, in voxels of the whole scan (--level: how many times these were halved to get to
    the voxels of the surfaces, 2 for 9.6 um). The 51 lines of PHerc. 332 are in https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/slice_lines/,
    the 172 and 22 fibres of its anchors in anchors/ next to it, and the fibres of PHerc. Paris 4 in the bucket, under
    PHercParis4/representations/spiral/20260411134726-spiral-dataset-20261019084150/eval_fibers/
  - an anchors_*_records.json of the same dataset, in the voxels of the surfaces
* --surfaces: folders of tifxyz with the winding at every point (turn.tif): what `axwraps sheets` leaves, and what scrollturns and the spiral fits
  leave. *0.25 when they are in voxels of the whole scan

The rule is the one of scrollturns ("A point held by a surface", evaluation/README.md of its v0.1.0), written anew: the median distance between the line and
the surface, along its normal and at most 8 voxels, is taken off the whole line, and a point is held if the surface passes less than 4 voxels (38 um) from it.
The turn of the line is the one whose surface holds most of its points: the winding of the surface minus the turn made along the line. A point without a
surface counts as not held. The ranges are 90% intervals over the lines, which are drawn again 4,000 times.
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import tifffile
from paris4 import TURN, differences, share
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

from axwraps import Wraps, tifxyz
from axwraps.other import place
from axwraps.region import angle_of

FAR, MOST, CELL, WITHIN = 12.0, 8.0, 16, (2, 4, 6)  # voxels: how far a surface is looked for, the most a line may be shifted, the grid, and the limits


class Axis:
    def __init__(self, file):
        self.wraps = Wraps.load(file).axis if str(file).endswith(".npz") else None
        if self.wraps is None:
            j = json.loads(Path(file).read_text())
            q = np.array([[p["z"], p["y"], p["x"]] for p in (j["control_points"] if isinstance(j, dict) else j)], float)
            self.z, self.y, self.x = q[np.argsort(q[:, 0])].T

    def __call__(self, z):
        return self.wraps(z) if self.wraps is not None else (np.interp(z, self.z, self.x), np.interp(z, self.z, self.y))


def lines(path, level, every, z):
    """Points (z, y, x), and which line each belongs to; a line that leaves the slices and comes back counts as two."""
    if path.is_dir():
        L = [np.array(json.loads(f.read_text()).get("line_points") or [], float).reshape(-1, 3)[:, ::-1] for f in sorted(path.glob("*.json"))]
        L = [(p + 0.5) / 2**level - 0.5 for p in L if len(p) > 1]
        for k, p in enumerate(L if every else []):
            d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
            L[k] = np.stack([np.interp(np.arange(0, d[-1], every), d, p[:, c]) for c in range(3)], 1)
    else:
        r = json.loads(path.read_text())
        g = np.unique([q["source_fiber"] for q in r], return_inverse=True)[1]
        p = np.array([q["p"][::-1] for q in r], float)
        L = [p[g == k] for k in range(g.max() + 1)]
    if z:
        cut = []
        for p in L:
            s = np.flatnonzero((p[:, 0] >= z[0]) & (p[:, 0] < z[1]))
            cut += [p[q] for q in np.split(s, np.flatnonzero(np.diff(s) > 1) + 1) if len(q) >= (20 if path.is_dir() else 2)]
        L = cut
    if not L:
        raise SystemExit(f"{path}: no line here")
    return np.concatenate(L), np.repeat(np.arange(len(L)), [len(p) for p in L])


def distance(job):
    """From every point to one surface along its normal, the winding of the surface there, and how much of its normal is outwards; NaN where it does not pass within ``far``."""
    folder, scale, P, near, axis, far = job
    g, t = tifxyz.read(folder)[0][..., ::-1].astype(np.float32), tifffile.imread(Path(folder) / "turn.tif").astype(np.float32)
    g = g * scale + (scale - 1) / 2
    ok = np.isfinite(g).all(-1) & (g > 0).all(-1) & np.isfinite(t)
    if ok.sum() < 20:
        return None
    w = gaussian_filter(ok.astype(np.float32), 1.5) + 1e-6
    s = np.stack([gaussian_filter(np.where(ok, g[..., c], 0), 1.5) / w for c in range(3)], -1)
    n = np.cross(np.gradient(s, axis=0), np.gradient(s, axis=1))
    n /= np.linalg.norm(n, axis=-1, keepdims=True) + 1e-9
    step = np.nanmedian(np.linalg.norm(np.diff(np.where(ok[..., None], g, np.nan), axis=1), axis=-1))
    g, n, t = g[ok], n[ok], t[ok]
    c = np.floor(g / CELL).astype(int)
    s = ((c >= 0) & (c < near.shape)).all(1)
    s[s] = near[tuple(c[s].T)]
    if not s.any():
        return None
    g, n, t = g[s], n[s], t[s]
    x, y = axis(g[:, 0])
    out = (n[:, 1] * (g[:, 1] - y) + n[:, 2] * (g[:, 2] - x)) / (np.hypot(g[:, 1] - y, g[:, 2] - x) + 1e-9)
    n *= np.where(out < 0, -1, 1)[:, None]  # outwards
    d, i = cKDTree(g).query(P, distance_upper_bound=far + step)
    r, u = np.full((3, len(P)), np.nan, np.float32), np.flatnonzero(np.isfinite(d))
    e = P[u] - g[i[u]]
    a = (e * n[i[u]]).sum(1)
    b = (np.sqrt(np.maximum((e**2).sum(1) - a**2, 0)) <= 0.8 * step + 0.5) & (np.abs(a) <= far)
    r[0, u[b]], r[1, u[b]], r[2, u[b]] = a[b], t[i[u[b]]], np.abs(out[i[u[b]]])
    return r if b.any() else None


def held(D, P, G, axis):
    """Of every line: the points held by the surface of its turn within each limit, those within 4 voxels of any surface, and all of them."""
    best, ends = None, np.r_[np.flatnonzero(np.r_[True, np.diff(G) > 0]), len(G)]
    for way in (1, -1):  # which way the surfaces count is their own choice
        r = np.zeros((len(ends) - 1, len(WITHIN) + 2))
        for k, (a, b) in enumerate(zip(ends[:-1], ends[1:])):
            d, w = D[:, 0, a:b], D[:, 1, a:b] - way * np.unwrap(angle_of(P[a:b], axis) / TURN, period=1)  # the same all along one sheet
            r[k, -1] = b - a
            if not np.isfinite(w).any():
                continue
            whole, most = np.round(w - np.angle(np.nanmean(np.exp(2j * np.pi * w))) / TURN), -1
            for v in np.unique(whole[np.isfinite(whole)]):
                z = np.where(whole == v, d, np.nan)
                z = z[np.where(np.isfinite(z), np.abs(z), 99).argmin(0), np.arange(b - a)]
                shift = np.clip(np.nanmedian(z), -MOST, MOST)
                n = [(np.abs(z - shift) <= q).sum() for q in WITHIN]
                if n[1] > most:
                    most, r[k, :-1] = n[1], [*n, (np.abs(d - shift) <= WITHIN[1]).any(0).sum()]
        if best is None or r[:, 1].sum() > best[:, 1].sum():
            best = r
    return best


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("axis")
    p.add_argument("lines", type=Path, nargs="+")
    p.add_argument("--surfaces", nargs="+", required=True, metavar="NAME=FOLDER")
    p.add_argument("--level", type=int, default=2)
    p.add_argument("--z", type=float, nargs=2)
    p.add_argument("--every", type=float, default=2, help="voxels between the points taken along a line of VC3D; 0 takes the points as they are")
    a = p.parse_args()
    axis = Axis(a.axis)
    L = [lines(f, a.level, a.every, a.z) for f in a.lines]
    P, cut = np.concatenate([q for q, _ in L]), np.cumsum([0] + [len(q) for q, _ in L])
    k = np.unique(np.floor(P / CELL).astype(int), axis=0)
    near = np.zeros(k.max(0) + 3, bool)
    for d in np.ndindex(3, 3, 3):
        q = k + np.array(d) - 1
        near[tuple(q[(q >= 0).all(1)].T)] = True
    R = {}
    for name, _, f in (q.partition("=") for q in a.surfaces):
        folder, scale = place(f)
        with ProcessPoolExecutor(6) as pool:
            D = [d for d in pool.map(distance, [(s, scale, P, near, axis, FAR) for s in tifxyz.find([folder])]) if d is not None]
        D = np.stack(D) if D else np.full((1, 3, len(P)), np.nan)
        R[name] = [held(D[..., i:j], q, g, axis) for (q, g), i, j in zip(L, cut, cut[1:])]
    for n, f in enumerate(a.lines):
        k = len(next(iter(R.values()))[n])
        draws = np.random.default_rng(0).integers(0, k, (4000, k))
        print(f"{f.name}: {cut[n + 1] - cut[n]} points on {k} lines")
        for c, title in (*((c, f"held within {q} voxels, on the turn of its line") for c, q in enumerate(WITHIN)), (len(WITHIN), f"within {WITHIN[1]} voxels of any turn")):
            r = {name: share(q[n][:, c], q[n][:, -1], draws) for name, q in R.items()}
            print(f"  {title}: " + "; ".join(f"{name} {t}" for name, (t, _) in r.items()) + differences(r))


if __name__ == "__main__":
    main()
