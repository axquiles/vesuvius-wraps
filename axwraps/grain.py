"""Following the grain: patches of the same sheet that do not touch each other.

Where sheets are pressed together the lines of the surface prediction stop, and they start again further on. The scan still shows which way
the layers run there, and the team publishes exactly that for most scrolls: the Lasagna maps hold the direction across the layers every few
voxels (``nx`` and ``ny``; the third component follows). From every patch we walk along the layers, to both sides, up and down, and look
after 48 to 256 voxels which patch we have come to: it should be the same sheet.

These relations are wrong more often than contacts. When they are, a walk has ended one sheet further in or out and says that both are the
same, so its mistakes always take a wrap away. That is why a walk only counts when others around it say the same (``solve.walk_weight``).
"""
from __future__ import annotations

import json
import time

import numpy as np
from numba import njit, prange

from .volume import BUCKET, Volume, fetch, list_files, list_prefixes, made_of

STOPS = np.array([48, 96, 144, 192, 256])  # voxels walked
STEP, CELL = 4.0, 32
NEAR, NEXT, ASIDE = 3.0, 7.0, 20.0  # a stop counts when a patch is nearer than NEAR across the layers and the next sheet farther than NEXT, both within ASIDE along them
SLAB = 256                          # the walks are done in slabs of the region, to keep only a part of the maps in memory
SHEET = 1.09                        # what one sheet is in the map of their density: so much in PHerc. 332 and Paris 4, where people have counted them


def published(surface) -> str:
    """The direction maps of the scan a surface prediction was made on; empty when there are none."""
    q = made_of(surface)
    if not q["scroll"] or not q["scan"]:
        return ""
    for folder in list_prefixes(f"{q['scroll']}/representations/predictions/lasagna/{q['scan']}"):
        for f in list_files(folder + "/"):
            if f.endswith(".lasagna.json"):
                return f"{BUCKET}/{f}"
    return ""


class Directions:
    """The direction across the layers in a scan and how many sheets there are per voxel, from a ``*.lasagna.json`` (path or URL). ``level``: of the
    pyramid of the scan, the one the patches are measured in."""

    def __init__(self, path, level=0):
        path = str(path).replace("\\", "/")
        about = json.loads(fetch(path))
        groups, fine = about["groups"], lambda k: groups[k]["scaledown"]
        self.scale = 2.0 ** (fine("nx") - level)  # voxels per cell of the maps
        open_map = lambda k: Volume(f"{path.rpartition('/')[0]}/{groups[k]['zarr']}", threads=96)  # many small files
        self.across = [open_map(k) for k in ("nx", "ny")]
        self.density = [open_map("grad_mag")] if "grad_mag" in groups and fine("grad_mag") == fine("nx") else []
        self.sheets = about.get("grad_mag_factor", 1.0) / about.get("grad_mag_encode_scale", 1000.0) * 2.0 ** level  # per voxel, for every unit of the map

    def slabs(self, maps, lo, hi, margin):
        """Maps between two corners (z, y, x) piece by piece: the height where every slab starts, each map from ``margin`` below it to
        ``margin`` above its end, and the cell they start at."""
        first = np.maximum(np.floor((np.asarray(lo) - margin) / self.scale).astype(int) - 1, 0)
        last = np.minimum(np.ceil((np.asarray(hi) + margin) / self.scale).astype(int) + 2, maps[0].shape)
        have, kept = first[0], [np.zeros((0, *(last - first)[1:]), np.uint8)] * len(maps)
        for z in range(int(lo[0]) // SLAB * SLAB, int(hi[0]) + 1, SLAB):
            a = max(int((z - margin) / self.scale) - 1, first[0])
            b = max(min(int((z + SLAB + margin) / self.scale) + 2, last[0]), have)
            kept = [np.concatenate([k[len(k) - have + a:], m.box((have, *first[1:]), (b, *last[1:]))]) for k, m in zip(kept, maps)]
            have = b
            yield z, *kept, np.array([a, *first[1:]])


@njit(inline="always")
def _across(X, Y, z, y, x, r0, r1, r2):
    """Direction across the layers at a place given in cells of the maps: the eight cells around it, each turned to the side of r (a direction
    and its opposite are the same thing). The fourth value is 0 where there is nothing."""
    i, j, k = int(np.floor(z)), int(np.floor(y)), int(np.floor(x))
    if not (0 <= i < X.shape[0] - 1 and 0 <= j < X.shape[1] - 1 and 0 <= k < X.shape[2] - 1):
        return 0.0, 0.0, 0.0, 0.0
    fz, fy, fx = z - i, y - j, x - k
    a = b = c = t = 0.0
    for u in range(2):
        for v in range(2):
            for w in range(2):
                p, q = X[i + u, j + v, k + w], Y[i + u, j + v, k + w]
                if p == 0 and q == 0:
                    continue
                g = (fz if u else 1 - fz) * (fy if v else 1 - fy) * (fx if w else 1 - fx)
                nx, ny = (p - 128) / 127.0, (q - 128) / 127.0
                nz = np.sqrt(max(0.0, 1 - nx * nx - ny * ny))
                s = g if nz * r0 + ny * r1 + nx * r2 >= 0 else -g
                a += s * nz
                b += s * ny
                c += s * nx
                t += g
    m = np.sqrt(a * a + b * b + c * c)
    if m < 1e-6 or t < 0.3:
        return 0.0, 0.0, 0.0, 0.0
    return a / m, b / m, c / m, m


@njit(inline="always")
def _turns(y0, x0, y1, x1):
    """What a straight step, seen from the axis, adds to the number of a sheet: +-1 when it crosses the half line at angle +-180 degrees."""
    if (x0 >= 0) == (x1 >= 0) or y0 + (y1 - y0) * x0 / (x0 - x1) <= 0:
        return 0
    return 1 if x0 >= 0 else -1


@njit(cache=True)
def _index(c, who, lo, shape):
    """The patches ``who`` by cell of 32 voxels: their order, and where each cell starts in it."""
    start, cell = np.zeros(shape[0] * shape[1] * shape[2] + 1, np.int64), np.empty(len(who), np.int64)
    for k in range(len(who)):
        p = c[who[k]]
        cell[k] = ((int(p[0] // CELL) - lo[0]) * shape[1] + int(p[1] // CELL) - lo[1]) * shape[2] + int(p[2] // CELL) - lo[2]
        start[cell[k] + 1] += 1
    start = np.cumsum(start)
    at, order = start[:-1].copy(), np.empty(len(who), np.int64)
    for k in range(len(who)):
        order[at[cell[k]]] = who[k]
        at[cell[k]] += 1
    return order, start


@njit(inline="always")
def _off(q0, q1, q2, p, n, r0, r1, r2):
    """How far a place is from a patch across the layers; 1e9 when the patch is too far aside or turned otherwise."""
    if abs(n[0] * r0 + n[1] * r1 + n[2] * r2) < 0.85:
        return 1e9
    d0, d1, d2 = q0 - p[0], q1 - p[1], q2 - p[2]
    off = d0 * n[0] + d1 * n[1] + d2 * n[2]
    return off if d0 * d0 + d1 * d1 + d2 * d2 - off * off <= ASIDE * ASIDE else 1e9


@njit(parallel=True, cache=True)
def _walk(X, Y, scale, origin, c, N, size, who, order, start, lo, shape, stops, cy, cx, z0):
    """Four walks from every patch of ``who`` (to one side, to the other, up, down): the patch come to at every stop (-1: none, or it is not
    clear which) and how many turns were completed on the way. ``cy, cx``: the axis at the heights from ``z0`` on."""
    ns = len(stops)
    out, turns = np.full((4 * len(who), ns), -1, np.int32), np.zeros((4 * len(who), ns), np.int8)
    for k in prange(4 * len(who)):
        a = who[k >> 2]
        if size[a] <= 0:
            continue
        r0, r1, r2 = np.float64(N[a, 0]), np.float64(N[a, 1]), np.float64(N[a, 2])
        t0, t1, t2 = (0.0, r2, -r1) if k & 2 == 0 else (1 - r0 * r0, -r0 * r1, -r0 * r2)
        h = np.sqrt(t0 * t0 + t1 * t1 + t2 * t2)
        if h < 0.3:
            continue
        h = h if k & 1 else -h
        t0, t1, t2 = t0 / h, t1 / h, t2 / h
        q0, q1, q2 = np.float64(c[a, 0]), np.float64(c[a, 1]), np.float64(c[a, 2])
        i = min(max(int(q0) - z0, 0), len(cy) - 1)
        y, x = q1 - cy[i], q2 - cx[i]
        walked, stop, turned = 0.0, 0, 0
        while stop < ns:
            lost, u0, u1, u2 = False, q0, q1, q2
            for half in range(2):  # the direction halfway decides (midpoint rule)
                n0, n1, n2, m = _across(X, Y, (u0 + 0.5) / scale - 0.5 - origin[0], (u1 + 0.5) / scale - 0.5 - origin[1], (u2 + 0.5) / scale - 0.5 - origin[2], r0, r1, r2)
                if m == 0:
                    lost = True
                    break
                r0, r1, r2 = n0, n1, n2
                h = t0 * n0 + t1 * n1 + t2 * n2
                t0, t1, t2 = t0 - h * n0, t1 - h * n1, t2 - h * n2
                h = np.sqrt(t0 * t0 + t1 * t1 + t2 * t2) + 1e-12
                t0, t1, t2 = t0 / h, t1 / h, t2 / h
                u0, u1, u2 = q0 + 0.5 * STEP * t0, q1 + 0.5 * STEP * t1, q2 + 0.5 * STEP * t2
            if lost:
                break
            q0, q1, q2 = q0 + STEP * t0, q1 + STEP * t1, q2 + STEP * t2
            walked += STEP
            i = min(max(int(q0) - z0, 0), len(cy) - 1)
            turned += _turns(y, x, q1 - cy[i], q2 - cx[i])
            y, x = q1 - cy[i], q2 - cx[i]
            if walked < stops[stop]:
                continue
            i, j, l = int(q0 // CELL) - lo[0], int(q1 // CELL) - lo[1], int(q2 // CELL) - lo[2]
            best, second, which = 1e9, 1e9, -1
            for again in range(2):  # the patch we have come to, and then the nearest one that is not on the same sheet as that (a sheet has a patch every 32 voxels: often two are near)
                for di in range(max(i - 1, 0), min(i + 2, shape[0])):
                    for dj in range(max(j - 1, 0), min(j + 2, shape[1])):
                        for dl in range(max(l - 1, 0), min(l + 2, shape[2])):
                            v = (di * shape[1] + dj) * shape[2] + dl
                            for e in range(start[v], start[v + 1]):
                                p = order[e]
                                if size[p] > 0 and p != a:
                                    off = _off(q0, q1, q2, c[p], N[p], r0, r1, r2)
                                    if not again:
                                        if abs(off) < abs(best):
                                            best, which = off, p
                                    elif abs(off - best) >= NEAR and abs(off) < second:
                                        second = abs(off)
                if abs(best) >= NEAR:
                    break
            if abs(best) < NEAR and second >= NEXT:
                i = min(max(int(c[which, 0]) - z0, 0), len(cy) - 1)
                out[k, stop], turns[k, stop] = which, turned + _turns(y, x, c[which, 1] - cy[i], c[which, 2] - cx[i])
            stop += 1
    return out, turns


def relations(d: dict, axis, directions: Directions, log=print) -> dict:
    """``ga, gb``: pairs of patches that are on the same sheet, going by the direction of the layers between them; ``gt``: the turns completed on
    the way from the first to the second, clockwise; ``gn``: how many walks found it (usually one from each end)."""
    t0, c, N, found = time.time(), d["centre"].astype(np.float32), d["normal"].astype(np.float32), []
    z0, reach = int(c[:, 0].min()) - 2 * CELL, int(STOPS[-1]) + 2 * CELL
    cx, cy = axis(np.arange(z0, int(c[:, 0].max()) + 2 * CELL))
    for z, X, Y, origin in directions.slabs(directions.across, c.min(0), c.max(0), reach):
        near = np.flatnonzero((c[:, 0] >= z - reach) & (c[:, 0] < z + SLAB + reach))
        who = near[(c[near, 0] >= z) & (c[near, 0] < z + SLAB)]
        if not len(who):
            continue
        lo = (c[near].min(0) // CELL).astype(np.int64)
        shape = (c[near].max(0) // CELL).astype(np.int64) - lo + 1
        to, turns = _walk(X, Y, directions.scale, origin, c, N, d["size"], who, *_index(c, near, lo, shape), lo, shape, STOPS, cy, cx, z0)
        k, n = np.nonzero(to >= 0)
        found.append((who[k >> 2], to[k, n], turns[k, n]))
    a, b, t = (np.concatenate(q) for q in zip(*found))
    back = a > b
    k, n = np.unique((np.where(back, b, a) * len(c) + np.where(back, a, b)) * 8 + np.where(back, -t, t) + 4, return_counts=True)
    log(f"  {len(k)} pairs of patches on one sheet, going by the direction of the layers between them, {time.time() - t0:.0f} s")
    return dict(ga=(k // 8 // len(c)).astype(np.int32), gb=(k // 8 % len(c)).astype(np.int32), gt=(k % 8 - 4).astype(np.int8), gn=n.astype(np.float32))


@njit(parallel=True, cache=True)
def _density(G, scale, origin, a, b):
    """The mean of a map along every segment, where it has something; -1 when that is less than half of the way."""
    r = np.empty(len(a), np.float32)
    for k in prange(len(a)):
        d0, d1, d2 = b[k, 0] - a[k, 0], b[k, 1] - a[k, 1], b[k, 2] - a[k, 2]
        n = max(2, int(np.sqrt(d0 * d0 + d1 * d1 + d2 * d2)) + 1)
        s, m = 0.0, 0
        for q in range(n):
            f = (q + 0.5) / n
            i, j, l = int((a[k, 0] + f * d0 + 0.5) / scale) - origin[0], int((a[k, 1] + f * d1 + 0.5) / scale) - origin[1], int((a[k, 2] + f * d2 + 0.5) / scale) - origin[2]
            if 0 <= i < G.shape[0] and 0 <= j < G.shape[1] and 0 <= l < G.shape[2] and G[i, j, l]:
                s += G[i, j, l]
                m += 1
        r[k] = s / m if 2 * m >= n else -1.0
    return r


def between(d: dict, directions: Directions, log=print) -> dict:
    """``turns``: how many sheets there are from every line to the next one, going by the map of their density; -1: not known. ``crowd``: the sheets per voxel
    where two patches touch; 0: not known. Nothing without such a map."""
    if not directions.density:
        return {}
    t0, c, r = time.time(), d["centre"].astype(np.float32), np.full(len(d["na"]), -1, np.float32)
    z, m, crowd = c[d["na"], 0], (c[d["ca"]] + c[d["cb"]]) / 2, np.zeros(len(d["ca"]), np.float32)
    for low, G, origin in directions.slabs(directions.density, c.min(0), c.max(0), 2 * CELL):
        s = np.flatnonzero((z >= low) & (z < low + SLAB))
        v = _density(G, directions.scale, origin, c[d["na"][s]], c[d["nb"][s]])
        r[s] = np.where(v >= 0, v * directions.sheets * d["dist"][s], -1)
        s = np.flatnonzero((m[:, 0] >= low) & (m[:, 0] < low + SLAB))
        i = ((m[s] + 0.5) / directions.scale).astype(int) - origin
        inside = ((i >= 0) & (i < G.shape)).all(1)
        crowd[s[inside]] = G[tuple(i[inside].T)] * directions.sheets
    some = marked(dict(turns=r))
    log(f"  density of the sheets: known for {np.mean(r >= 0):.1%} of the next-line relations, {time.time() - t0:.0f} s" + ("" if np.isnan(some) else f"; {100 * some:.0f} lines for every 100 sheets that it has"))
    return dict(turns=r, crowd=crowd)


def marked(d: dict) -> float:
    """How many of the sheets that the map of their density has are marked in a region, 1 being all of them: the steps from a line to the next one, by the sheets that there are in those steps. Nan: not known."""
    t = d.get("turns", np.zeros(0))
    t = t[t >= 0]
    return len(t) * SHEET / t.sum() if t.sum() > 0 else np.nan
