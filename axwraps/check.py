"""Does a surface stay on one sheet? Any tifxyz mesh (hand-made, auto-grown or ours) against the wrap numbers.

A mesh that follows one sheet keeps one number, plus or minus one for every time it goes round the axis. Where the number changes
without that, either the mesh or the numbering has moved to a neighbouring sheet: that is the place to look at."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import ndimage as nd

from . import tifxyz
from .region import angle_of

NONE = -9999


def unwrapped_angle(G, axis):
    """Angle around the axis of every point of a mesh, continuous along the mesh (a mesh may go round several times)."""
    ok = np.isfinite(G).all(-1)
    a = np.full(ok.shape, np.nan)
    a[ok] = angle_of(G[ok][:, ::-1].astype(float), axis)
    out, full = np.full(ok.shape, np.nan), ok.sum(1)
    if not full.any():
        return out
    middle, first = int(full.argmax()), None
    for rows in (range(middle, len(ok)), range(middle - 1, -1, -1)):  # from the fullest row towards both ends
        base = first
        for y in rows:
            if full[y] < 10:
                continue
            r = np.full(ok.shape[1], np.nan)
            r[ok[y]] = np.unwrap(a[y][ok[y]])
            if base is not None:
                d = r - base
                d = np.median(d[np.isfinite(d)]) if np.isfinite(d).any() else 0.0
                r -= 2 * np.pi * np.round(d / 2 / np.pi)
            out[y] = r
            base = r if base is None else np.where(np.isfinite(r), r, base)
            first = base if first is None else first
    return out


def _compare(G, num, dist, which, wraps, name):
    ok = np.isfinite(G).all(-1)
    lo, hi = wraps.box
    P = G[ok][:, ::-1]
    inside = ((P >= lo) & (P < hi)).all(1)
    W = unwrapped_angle(G, wraps.axis)[ok]
    # the number belongs to the patch: whether the +-180 degree line was crossed is decided where the patch is, not where the point is
    c = wraps.centre[np.maximum(which, 0)]
    a = np.where(which >= 0, angle_of(c.astype(float), wraps.axis), angle_of(P.astype(float), wraps.axis))
    v = (num != NONE) & np.isfinite(W)
    if not v.any():
        return None
    turn = np.round((W[v] - a[v]) / 2 / np.pi).astype(int)
    rel = np.full(len(P), NONE)
    rel[v] = num[v] - wraps.sense * (turn - int(np.median(turn)))  # the wrap it has on the turn where most of it lies
    h = np.bincount(rel[v] - rel[v].min())
    main = int(h.argmax()) + int(rel[v].min())
    grid = np.full(ok.shape, NONE, np.int32)
    grid[ok] = np.where(rel == NONE, NONE, rel - main)
    change = pairs = 0
    for e in (0, 1):
        x, y = np.take(grid, range(grid.shape[e] - 1), e), np.take(grid, range(1, grid.shape[e]), e)
        p = (x != NONE) & (y != NONE)
        change, pairs = change + int((p & (x != y)).sum()), pairs + int(p.sum())
    return dict(name=name, wrap=main, points=int(inside.sum()), covered=float(v.sum() / max(inside.sum(), 1)), consistent=float(h.max() / v.sum()),
                changes=change / max(pairs, 1), grid=grid)


def switches(grid, least=40):
    """Regions of a mesh that sit on another wrap than the rest of it: offset, size, the box of rows and columns and the ``mask`` inside
    that box, largest first."""
    out = []
    for q in np.unique(grid[(grid != NONE) & (grid != 0)]):
        m = nd.binary_closing(np.pad(grid == q, 2), np.ones((3, 3)))[2:-2, 2:-2]
        l, n = nd.label(m)
        size = np.bincount(l.ravel(), weights=(grid == q).ravel(), minlength=n + 1)
        for k, s in enumerate(nd.find_objects(l), 1):
            if size[k] >= least:
                out.append(dict(offset=int(q), points=int(size[k]), rows=(s[0].start, s[0].stop), columns=(s[1].start, s[1].stop), mask=l[s] == k))
    return sorted(out, key=lambda d: -d["points"])


def _across(G, grid, region, step, most=150, half=40.0):
    """Paths on the mesh across the border of a region, ``half`` voxels to each side: paths x points x 3, a point every 5 voxels."""
    inside = np.zeros(grid.shape, bool)
    inside[slice(*region["rows"]), slice(*region["columns"])] = region["mask"]
    j, fill, out = max(1, round(half / step)), max(1, round(step / 5)), []
    for e in (0, 1):
        g, n, s = np.moveaxis(G, e, 0), np.moveaxis(grid, e, 0), np.moveaxis(inside, e, 0)
        if len(g) <= 2 * j:
            continue
        other = (n != NONE) & (n != region["offset"])
        r, c = np.nonzero((s[:-2 * j] & other[2 * j:]) | (s[2 * j:] & other[:-2 * j]))
        p = g[r[:, None] + np.arange(2 * j + 1), c[:, None]]
        out.append(p[np.isfinite(p).all((1, 2))])
    p = np.concatenate(out) if out else np.zeros((0, 2 * j + 1, 3))
    p = p[np.unique(np.linspace(0, len(p) - 1, most).astype(int))] if len(p) else p
    t = np.arange(fill)[:, None] / fill
    return np.concatenate([(p[:, :-1, None] * (1 - t) + p[:, 1:, None] * t).reshape(len(p), 2 * j * fill, 3), p[:, -1:]], 1)


def judge(wraps, items, processes=6, most=6):
    """Who moved, the mesh or the numbering? A mesh that goes from one sheet to the next has to cross the gap between them; when only the
    numbering is wrong the mesh never leaves the papyrus. Adds ``gap`` to the largest switches of every mesh: the share of paths across
    the border that get more than 2.5 voxels away from any line (true jumps of hand-made meshes: around 85 %; no switch: around 10 %)."""
    todo = [(s, _across(G, r["grid"], s, step)) for G, r, step in items for s in r["switches"][:most]]
    todo = [(s, p) for s, p in todo if len(p) >= 10]
    if not todo:
        return
    d = wraps.at(np.concatenate([p.reshape(-1, 3) for _, p in todo])[:, ::-1], 6, processes)[1]
    a = 0
    for s, p in todo:
        n = p.shape[0] * p.shape[1]
        s["gap"] = float((d[a:a + n].reshape(p.shape[:2]).max(1) > 2.5).mean())
        a += n


def verdict(gap):
    """In words; for small regions it only says whether there is a gap or a hole on the way."""
    return "" if gap is None else f"; {gap:.0%} of the border crosses a gap: " + ("THE SURFACE MOVED" if gap >= 0.65 else "doubt the numbering" if gap <= 0.4 else "unclear")


def check(wraps, meshes, out=None, reach=5, processes=6, least_confidence=0.0, mesh_scale=1.0, log=print) -> list[dict]:
    """Compare meshes (tifxyz folders) with the numbers. Returns one dict per mesh; with ``out`` it also writes, per mesh,
    ``<name>.wrap.tif`` (int32, same grid as the mesh: 0 = its main wrap, +-n = n wraps away, -9999 = no line near) and a picture."""
    lo, hi = wraps.box
    items = []
    for f in tifxyz.find(meshes):
        G, step = tifxyz.read(f)
        G = tifxyz.scaled(G, mesh_scale)
        ok = np.isfinite(G).all(-1)
        if ((G[ok][:, 2] >= lo[0]) & (G[ok][:, 2] < hi[0])).sum() >= 300:
            items.append((f.name, G, ok, step * mesh_scale))
    if not items:
        raise SystemExit("none of the meshes crosses the numbered region")
    P = np.concatenate([G[ok][:, ::-1] for _, G, ok, _ in items])
    num, dist, which = wraps.at(P, reach, processes, least_confidence)
    res, a, found = [], 0, []
    for name, G, ok, step in items:
        b = a + int(ok.sum())
        r = _compare(G, num[a:b], dist[a:b], which[a:b], wraps, name)
        a = b
        if r is None:
            continue
        r["switches"] = switches(r["grid"])
        res.append(r)
        found.append((G, r, step))
    judge(wraps, found, processes)
    for r in res:
        log(f"  {r['name'][:36]:36s} wrap {r['wrap']:4d}  covered {r['covered']:.0%}  on that wrap {r['consistent']:.1%}  changes per grid step {r['changes']:.2%}")
        for s in r["switches"][:3]:
            log(f"      {s['offset']:+d} wrap: {s['points']} points, rows {s['rows'][0]}-{s['rows'][1]}, columns {s['columns'][0]}-{s['columns'][1]}{verdict(s.get('gap'))}")
        if out is not None:
            save(r, out)
    n = np.array([[r["points"], r["points"] * r["covered"], r["points"] * r["covered"] * r["consistent"]] for r in res])
    log(f"TOTAL {len(res)} meshes, {int(n[:, 0].sum())} points: covered {n[:, 1].sum() / n[:, 0].sum():.1%}; of those, on the main wrap of their mesh {n[:, 2].sum() / n[:, 1].sum():.1%}; both {n[:, 2].sum() / n[:, 0].sum():.1%}")
    return res


def save(r, out):
    import cv2
    import tifffile
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(out / f"{r['name']}.wrap.tif", r["grid"].astype(np.int32), compression="zlib")
    g = r["grid"]
    I = np.full((*g.shape, 3), 255, np.uint8)
    I[g == 0] = (214, 214, 214)
    for sign, tones in ((1, ((214, 120, 42), (150, 78, 20))), (-1, ((52, 104, 235), (24, 58, 160)))):  # BGR: blue outwards, orange inwards
        for k, t in enumerate(tones, 1):
            I[(g == sign * k) if k == 1 else ((g != NONE) & (g * sign >= 2))] = t
    I[g == NONE] = (246, 246, 246)
    k = max(1, int(np.ceil(700 / max(I.shape[:2]))))
    cv2.imwrite(str(out / f"{r['name']}.png"), cv2.resize(I, None, fx=k, fy=k, interpolation=cv2.INTER_NEAREST))
