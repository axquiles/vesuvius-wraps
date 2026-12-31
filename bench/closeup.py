"""Does the line keep to the papyrus? What a map marks and the surfaces of a program, close up, against fibres that people followed in the scan.

    python bench/closeup.py FIBRES --z 13456 14320 --maps published=URL [marked=surface.zarr/0 ...] --surfaces AxWraps=sheets [NAME=FOLDER*0.25 ...]
    ... --scan URL_OF_THE_SCAN --picture places.jpg [--places 4] [--seed 30]    draws the first places in a random order, for the first map and the first surfaces

* FIBRES: a folder with .json files of VC3D, each a fibre in voxels of the whole scan (--level: how many times these were halved to get to the voxels of the map, 2 for
  9.6 um). Those of PHerc. Paris 4 are in the bucket, under PHercParis4/representations/spiral/20260411134726-spiral-dataset-20261019084150/eval_fibers/
* --surfaces: folders of tifxyz; *0.25 when they are in voxels of the whole scan and their meta.json does not say it (`mesh_scale`)

A place is a stretch of 126 voxels of a fibre that goes along the winding and stays within 1.5 voxels of a plane: the one that holds the fibre and the direction across the
sheet. In that plane the marks of a map and the surfaces are lines. Every 2 voxels along the fibre the distance to the nearest line is taken, in a map to the middle of what it
marks, and the median of the place is taken off: a program may put its sheet at any depth of the papyrus, but it should be the same one all along. A point is kept if what is left
is less than 1, 2 or 3 voxels; if there is no line within 9 voxels it is not. Nothing here asks for the number of a winding (`held.py` does), so a published prediction can
be measured as well. The ranges are 90% intervals over the fibres, which are drawn again 4,000 times.
"""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from paris4 import differences, share
from scipy.ndimage import gaussian_filter, map_coordinates

from axwraps import tifxyz
from axwraps.volume import open_volume

LONG, FLAT, SLOPE, EVERY, NEAR = 120.0, 1.5, 0.15, 2.0, 9.0  # voxels: a place, how far its fibre may leave the plane, how steep it may be, between two points, and how far a line is looked for
BLUE, ORANGE, GREEN, DARK, PAPER, INK = (70, 170, 255), (255, 140, 40), (90, 235, 110), (30, 26, 22), (250, 249, 246), (40, 48, 60)


def places(folder, level, z):
    """Every stretch of a fibre that lies in a plane across the sheet: (fibre, centre, along, across, its points), all as z, y, x."""
    out = []
    for f in sorted(Path(folder).glob("*.json")):
        p = (np.array(json.loads(f.read_text()).get("line_points") or [], float).reshape(-1, 3)[:, ::-1] + 0.5) / 2**level - 0.5
        s = np.flatnonzero((p[:, 0] >= z[0]) & (p[:, 0] < z[1]))
        for q in np.split(s, np.flatnonzero(np.diff(s) > 1) + 1):
            if len(q) <= 60:
                continue
            r = p[q]
            d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(r, axis=0), axis=1))]
            for a in np.arange(0, d[-1] - 1.05 * LONG, 1.05 * LONG):
                k = r[(d >= a) & (d < a + 1.05 * LONG)]
                u = k[-1] - k[0]
                n = np.linalg.norm(u)
                if len(k) < 20 or n < 0.945 * LONG or abs(u[0]) > SLOPE * n:
                    continue
                u = u / n
                v = np.cross(u, [1.0, 0, 0])
                v /= np.linalg.norm(v)
                o = (k[0] + k[-1]) / 2
                o = o + v * np.median((k - o) @ v)
                if np.abs((k - o) @ np.cross(u, v)).max() <= FLAT:
                    out.append((f.stem, o, u, v, k))
    return out


def surfaces(folder, scale=None):
    """All the surfaces of a folder, read once: (winding, points, seen or filled in, the lowest and highest corner of every tile of 16 x 32 points, and how far apart two points of one line may be)."""
    def one(f):
        m = json.loads((f / "meta.json").read_text()) if (f / "meta.json").exists() else {}
        k = scale or 1 / m.get("mesh_scale", 1.0)
        g, step = tifxyz.read(f)
        g = tifxyz.scaled(g, k)[..., ::-1]
        seen = np.load(f / "seen.npz")["seen"] > 127 if (f / "seen.npz").exists() else np.ones(g.shape[:2], bool)
        h, w = -(-g.shape[0] // 16), -(-g.shape[1] // 32)
        b = np.full((h * 16, w * 32, 3), np.nan, np.float32)
        b[:g.shape[0], :g.shape[1]] = g
        b = b.reshape(h, 16, w, 32, 3)
        return m.get("wrap", 0), g, seen, np.nanmin(b, (1, 3)), np.nanmax(b, (1, 3)), max(20.0, 2.5 * step * k)
    with ThreadPoolExecutor(8) as ex, np.errstate(invalid="ignore"):
        return list(ex.map(one, tifxyz.find([folder])))


def cut(sheets, o, u, v, wide=0.6 * LONG, deep=60.0):
    """Where the surfaces cross the plane: (winding, points: along, across, 1 where it was seen)."""
    w, out = np.cross(u, v), []
    for name, g, seen, lo, hi, far in sheets:
        with np.errstate(invalid="ignore", divide="ignore"):
            r, c = np.nonzero(((lo < o + wide) & (hi > o - wide)).all(-1))
            if not len(r):
                continue
            q = np.s_[r.min() * 16:r.max() * 16 + 17, c.min() * 32:c.max() * 32 + 33]
            p, s = g[q] - o, seen[q]
            a, b, h = p @ u, p @ v, p @ w
            t = -h[:-1] / (h[1:] - h[:-1])
            A, B = a[:-1] * (1 - t) + a[1:] * t, b[:-1] * (1 - t) + b[1:] * t
            ok = (np.minimum(h[:-1], h[1:]) <= 0) & (np.maximum(h[:-1], h[1:]) > 0) & (np.abs(A) < wide) & (np.abs(B) < deep)
        c = np.flatnonzero(ok.any(0))
        if len(c) > 1:
            r = ok[:, c].argmax(0)
            p = np.c_[A[r, c], B[r, c], s[r, c] & s[np.minimum(r + 1, len(s) - 1), c]]
            stop = np.flatnonzero((np.diff(c) > 1) | (np.hypot(*np.diff(p[:, :2], axis=0).T) > far)) + 1
            out += [(name, k) for k in np.split(p, stop) if len(k) > 1]
    return out


def middles(column):
    """The middle of every run of marks."""
    d = np.diff(np.r_[0, column.astype(np.int8), 0])
    return (np.flatnonzero(d > 0) + np.flatnonzero(d < 0) - 1) / 2


def nearest(what, place):
    """From the fibre to the nearest line of a map or of some surfaces, across the sheet, every 2 voxels along the place; nan: none."""
    _, o, u, v, k = place
    t = np.arange(EVERY, LONG - EVERY, EVERY) - LONG / 2
    i = np.argsort((k - o) @ u)
    deep = np.interp(t, ((k - o) @ u)[i], ((k - o) @ v)[i])
    out = np.full(len(t), np.nan)
    if isinstance(what, list):
        for _, l in cut(what, o, u, v):
            i = np.argsort(l[:, 0])
            e = np.interp(t, l[i, 0], l[i, 1], left=np.nan, right=np.nan) - deep
            best = np.isfinite(e) & (np.abs(e) <= NEAR) & ~(np.abs(out) <= np.abs(e))
            out[best] = e[best]
        return out
    A = np.arange(-NEAR, NEAR + 0.01, 0.25)
    P = o + t[:, None, None] * u + (deep[:, None] + A)[..., None] * v
    lo, hi = np.floor(P.min((0, 1))).astype(int) - 1, np.ceil(P.max((0, 1))).astype(int) + 2
    M = map_coordinates((what.box(lo, hi) > 0).astype(np.float32), np.moveaxis(P - lo, -1, 0), order=1) > 0.5
    for c, m in enumerate(M):
        r = middles(m)
        if len(r):
            r = A[0] + 0.25 * r
            out[c] = r[np.abs(r).argmin()]
    return out


def picture(file, places, scan, map_, sheets, level, tall=62.0, by=10):
    """For every place, the scan at its finest with the lines of the map to the left and the surfaces to the right."""
    import cv2
    from PIL import Image, ImageDraw, ImageFont
    font, fine = ImageFont.load_default, open_volume(f"{str(scan).rstrip('/')}/0")
    w, h, gap, top = int(LONG * by), int(tall * by), 24, 112
    F = Image.new("RGB", (2 * w + 3 * gap, top + len(places) * (h + gap)), PAPER)
    d = ImageDraw.Draw(F)
    for c, (name, text) in enumerate(((map_[0], "blue: the middle of what it marks"), (sheets[0], "orange: its surfaces, with their winding (dashed: filled in)"))):
        d.text((gap + c * (w + gap), 12), name, INK, font(44)), d.text((gap + c * (w + gap), 68), text, INK, font(28))
    X, Y = np.meshgrid((np.arange(w) + 0.5) / by - LONG / 2, (np.arange(h) + 0.5) / by - tall / 2)
    at = lambda p: np.int32(np.round((np.asarray(p) + [LONG / 2, tall / 2]) * by * 8 - 4))
    for n, (_, o, u, v, k) in enumerate(places):
        P = o + X[..., None] * u + Y[..., None] * v
        q = (P + 0.5) * 2**level - 0.5
        lo, hi = np.floor(q.min((0, 1))).astype(int) - 2, np.ceil(q.max((0, 1))).astype(int) + 3
        g = map_coordinates(gaussian_filter(fine.box(lo, hi).astype(np.float32), 0.6), np.moveaxis(q - lo, -1, 0), order=1)
        a, b = np.percentile(g, (1.5, 99.7))
        g = np.uint8(np.clip((g - a) / (b - a), 0, 1) ** 0.9 * 225 + 12)
        lo, hi = np.floor(P.min((0, 1))).astype(int) - 1, np.ceil(P.max((0, 1))).astype(int) + 2
        M = map_coordinates((map_[1].box(lo, hi) > 0).astype(np.float32), np.moveaxis(P - lo, -1, 0), order=1) > 0.5
        for c in (0, 1):
            I = cv2.cvtColor(g, cv2.COLOR_GRAY2RGB)
            if c == 0:
                last = []
                for x in range(w):
                    now = middles(M[:, x])
                    for y in now:
                        for e in last:
                            if abs(y - e) < 0.6 * by:
                                cv2.line(I, (8 * x - 8, int(8 * e)), (8 * x, int(8 * y)), BLUE, 5, cv2.LINE_AA, 3)
                    last = now
            lines = cut(sheets[1], o, u, v, LONG, tall) if c else []
            for _, l in lines:
                s = np.r_[0, np.cumsum(np.hypot(*np.diff(l[:, :2], axis=0).T))]
                t = np.arange(0, s[-1], 0.2)
                i = np.clip(np.searchsorted(s, t, "right"), 1, len(s) - 1)
                p, on = at(np.c_[np.interp(t, s, l[:, 0]), np.interp(t, s, l[:, 1])]), (l[i, 2] * l[i - 1, 2] > 0) | (t % 2.6 < 1.4)
                for i in np.flatnonzero(on[:-1] & on[1:]):
                    cv2.line(I, tuple(map(int, p[i])), tuple(map(int, p[i + 1])), ORANGE, 5, cv2.LINE_AA, 3)
            s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(k, axis=0), axis=1))]
            for t in np.arange(3, s[-1], 6):
                r = np.array([np.interp(t, s, k[:, j]) for j in range(3)]) - o
                p = tuple(map(int, at([r @ u, r @ v])))
                cv2.circle(I, p, 8 * 7, (20, 30, 20), -1, cv2.LINE_AA, 3), cv2.circle(I, p, 8 * 5, GREEN, -1, cv2.LINE_AA, 3)
            x, y = gap + c * (w + gap), top + n * (h + gap)
            F.paste(Image.fromarray(I), (x, y))
            used = []
            for name, l in sorted(lines, key=lambda q: q[1][0][1]):
                l = l[(np.abs(l[:, 0]) < LONG / 2 - 1) & (np.abs(l[:, 1]) < tall / 2 - 2)]
                if len(l) > 3:
                    r = (l[np.abs(l[:, 0] + LONG / 2 - 5).argmin(), :2] + [LONG / 2, tall / 2]) * by
                    if all(abs(r[1] - e) > 30 for e in used):
                        used.append(r[1])
                        d.rounded_rectangle((x + r[0] - 8, y + r[1] - 17, x + r[0] + d.textlength(str(name), font(25)) + 8, y + r[1] + 17), 7, DARK)
                        d.text((x + r[0], y + r[1]), str(name), ORANGE, font(25), anchor="lm")
        d.rounded_rectangle((gap + 12, top + n * (h + gap) + 12, gap + 58, top + n * (h + gap) + 58), 9, DARK)
        d.text((gap + 35, top + n * (h + gap) + 35), str(n + 1), (255, 255, 255), font(32), anchor="mm")
    F.save(file, quality=91)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fibres")
    p.add_argument("--z", type=int, nargs=2, required=True, help="slices of the map")
    p.add_argument("--maps", nargs="+", default=[])
    p.add_argument("--surfaces", nargs="+", default=[])
    p.add_argument("--level", type=int, default=2)
    p.add_argument("--scan")
    p.add_argument("--picture")
    p.add_argument("--places", type=int, default=4)
    p.add_argument("--seed", type=int, default=30)
    a = p.parse_args()
    L, what = places(a.fibres, a.level, a.z), {}
    for q in a.maps:
        k, _, f = q.partition("=")
        what[k] = open_volume(f)
    for q in a.surfaces:
        k, _, f = q.partition("=")
        f, _, s = f.partition("*")
        what[k] = surfaces(f, float(s) if s else None)
    order = np.random.default_rng(a.seed).permutation(len(L))
    if a.picture:
        maps, sheets = ([(k, v) for k, v in what.items() if isinstance(v, list) == t] for t in (False, True))
        picture(a.picture, [L[i] for i in order[:a.places]], a.scan, maps[0], sheets[0], a.level)
        return print(a.picture)
    group = np.unique([q[0] for q in L], return_inverse=True)[1]
    total = np.bincount(group)
    draws = np.random.default_rng(0).integers(0, len(total), (4000, len(total)))
    print(f"{len(L)} places on {len(total)} fibres")
    D = {}
    for k, v in what.items():
        with ThreadPoolExecutor(6) as ex:
            d = np.array(list(ex.map(lambda q: nearest(v, q), L)))
        D[k] = np.abs(d - np.nanmedian(d, 1, keepdims=True))
    for most in (1, 2, 3):
        r = {k: share(np.bincount(group, (d < most).mean(1)), total, draws) for k, d in D.items()}
        print(f"within {most} voxel{'s' * (most > 1)} of its distance to the fibre: " + "; ".join(f"{k} {v[0]}" for k, v in r.items()) + (differences(r) if len(r) > 1 else ""))
    *others, last = D
    for k in others:
        e = (D[last] < 2).mean(1) - (D[k] < 2).mean(1)
        print(f"{last} against {k}, places at 2 voxels: better in {(e > 0.02).sum()}, the same in {(np.abs(e) <= 0.02).sum()}, worse in {(e < -0.02).sum()}")


if __name__ == "__main__":
    main()
