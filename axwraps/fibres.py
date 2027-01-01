"""Is there one sheet from every surface to the next, or was one passed over, or one counted twice? The papyrus itself tells, in any scroll, also where nobody has marked anything.

A sheet of papyrus is two layers of strips, glued one on the other: in one the fibres run along the wrap, in the other along the height of the scroll. So on the way from the written face of a sheet to
that of the next one they lie along the wrap, stand up, and lie along it again, once. Where a sheet was passed over they do so twice, and where two surfaces run on one sheet they get only half way.

``look`` lays flat what is between every surface and the next one, square by square, and asks the scan at ``DEPTHS`` depths which way the fibres run. ``judge`` says what that looks like. How one sheet looks
is another thing in every scroll, so nobody says it beforehand: most of the surfaces are right, and they teach it. Two steps taken as one look like a sheet that was passed over, and half a step like
one that was counted twice. The wraps are judged by what others have taught, never by themselves, and the two steps and the half ones as well: so it is known how often it is right, and it says so."""
from __future__ import annotations

import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2
import numpy as np
import tifffile
from scipy import ndimage as nd
from scipy.spatial import cKDTree

from . import tifxyz
from .other import place
from .surface import scan_for
from .volume import Volume

STEP = 5                 # voxels from one point of a surface to the next, here
SIDE, EDGE = 48, 3       # points on a side of a square that is laid flat, and around it
TILE = 12                # points on a side of a tile: everything is said of tiles, 60 voxels or half a millimetre wide
DEPTHS = 17              # from one surface to the next
NEAR, FAR = 2.0, 80.0    # voxels: the next surface is so far away
BLOCK = 320              # voxels of the scan, on a side of the blocks by which it is read
FINE, COARSE = 1.0, 6.0  # voxels: what is thinner or thicker than a fibre does not count
AROUND = 1.5             # tiles: what is said of a tile takes in those around it on its surface, some 3 mm
SURE = 3.0               # the logarithm of how much more likely it has to be: 20 times
ROUNDS, MOST = 3, 100000 # it learns so many times, from so many tiles at most
ENOUGH = 0.97            # so often it has to be right, two against one, to say anything at all
LEVEL = 0.6              # and so many of the places have to start within an eighth of a sheet of the same height in it; a quarter would by chance
WAVES = np.stack([np.cos(2 * np.pi * k * np.arange(DEPTHS) / (DEPTHS - 1)) for k in range(5)] + [np.sin(2 * np.pi * k * np.arange(DEPTHS) / (DEPTHS - 1)) for k in range(1, 5)])
GREY, PALE, RED, BLUE, PAPER, INK = (176, 174, 169), (224, 220, 211), (203, 38, 32), (40, 96, 222), (250, 249, 246), (90, 80, 72)


class _Sheet:
    """A surface: its points (z, y, x), one every ``STEP`` voxels of the scan, the direction across it at each of them, and the number of its wrap."""

    def __init__(self, folder, by=1.0):
        g, meta = tifxyz.read(folder)[0], json.loads((Path(folder) / "meta.json").read_text())
        t = tifffile.imread(Path(folder) / "turn.tif").astype(np.float32)
        P, there = tifxyz.scaled(tifxyz.own(g, meta), by)[..., ::-1], np.isfinite(g[..., 0]) & np.isfinite(t)
        P, t = np.where(there[..., None], P, np.nan), np.where(there, t, np.nan)
        with np.errstate(invalid="ignore"):
            up, along = (np.nanmedian(np.abs(np.diff(P[..., 0], axis=k))) for k in (0, 1))
        self.lying = bool(along > up)  # the height goes along its rows; in those of ``sheets`` it goes from row to row
        if self.lying:
            P, t = P.swapaxes(0, 1), t.T
        self.name, self.shape = Path(folder).name, t.shape
        self.wrap = next((int(meta[k]) for k in ("wrap", "winding") if k in meta), int(np.floor(np.nanmedian(t))))
        with np.errstate(invalid="ignore"):
            self.step = float(np.nanmedian(np.linalg.norm(np.diff(P[::3], axis=1), axis=-1)))
        if abs(self.step - STEP) > 0.1 * STEP:  # one of another program
            n = [max(int((s - 1) * self.step / STEP), 2) for s in self.shape]
            i, j = (q.astype(np.float32) for q in np.meshgrid(*(np.arange(k) * STEP / self.step for k in n), indexing="ij"))
            P = np.stack([cv2.remap(np.ascontiguousarray(P[..., k], np.float32), j, i, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=float("nan")) for k in range(3)], -1)
            t = cv2.remap(t, j, i, cv2.INTER_NEAREST, borderMode=cv2.BORDER_CONSTANT, borderValue=float("nan"))
        else:
            self.step = STEP
        with np.errstate(invalid="ignore", divide="ignore"):
            n = np.cross(np.gradient(P, axis=0), np.gradient(P, axis=1))
            self.across = (n / np.linalg.norm(n, axis=-1, keepdims=True)).astype(np.float32)
        self.P, self.turn = P.astype(np.float32), t


def _way(s, tree, q, m):
    """From every third point of a sheet, how far it is to the next one straight across, with its sign; nan where that is not there. And in how many of them the two run on top of each other, and how many there are."""
    P, n = s.P[::3, ::3], s.across[::3, ::3]
    ok = np.isfinite(P).all(-1) & np.isfinite(n).all(-1)
    d, p, u = np.full(ok.shape, np.nan, np.float32), P[ok], n[ok]
    far, i = tree.query(p, distance_upper_bound=FAR, workers=4)
    k = np.flatnonzero(np.isfinite(far))
    v, w = q[i[k]] - p[k], m[i[k]]
    c = (w * u[k]).sum(1)
    e = (v * w).sum(1) / np.where(np.abs(c) > 0.7, c, np.nan)
    e[np.linalg.norm(v - e[:, None] * u[k], axis=1) > 3 * STEP] = np.nan  # the other one does not reach here
    t = np.full(len(p), np.nan, np.float32)
    t[k] = e
    d[ok] = t
    ok = (np.abs(d) > NEAR) & (np.abs(d) < FAR)
    on_top = np.array([np.sum(np.abs(d) <= NEAR), np.isfinite(d).sum()])
    w = nd.gaussian_filter(ok.astype(np.float32), 1.5)
    d = np.where(w > 0.35, nd.gaussian_filter(np.where(ok, d, 0).astype(np.float32), 1.5) / np.maximum(w, 1e-6), np.nan)
    i, j = (np.minimum(np.arange(a) // 3, b - 1) for a, b in zip(s.P.shape[:2], d.shape))
    return d[np.ix_(i, j)], on_top


def _square(s, d, a, b):
    """A square of a sheet that starts at the point ``a``, ``b``, with what is around it: the points, the way to the next sheet, and how much of every tile is there. What is missing gets what is nearest to it."""
    n = SIDE + 2 * EDGE + 1
    i, j = np.arange(a - EDGE, a - EDGE + n), np.arange(b - EDGE, b - EDGE + n)
    at = np.ix_(np.clip(i, 0, d.shape[0] - 1), np.clip(j, 0, d.shape[1] - 1))
    p, v = s.P[at], s.across[at] * d[at][..., None]
    ok = np.isfinite(p).all(-1) & np.isfinite(v).all(-1) & ((i >= 0) & (i < d.shape[0]))[:, None] & ((j >= 0) & (j < d.shape[1]))[None]
    there = ok[EDGE:EDGE + SIDE, EDGE:EDGE + SIDE].reshape(SIDE // TILE, TILE, SIDE // TILE, TILE).mean((1, 3))
    if not ok.all():
        k = tuple(nd.distance_transform_edt(~ok, return_distances=False, return_indices=True))
        p, v = p[k], v[k]
    return p.astype(np.float32), v.astype(np.float32), there


def _blur(x, sigma):
    import torch
    from torch.nn import functional as F
    r = int(3 * sigma + 0.5)
    k = torch.exp(-torch.arange(-r, r + 1, device=x.device, dtype=torch.float32) ** 2 / (2 * sigma * sigma))
    k = (k / k.sum())[None, None]
    return F.conv2d(F.pad(F.conv2d(F.pad(x, (0, 0, r, r), mode="reflect"), k[..., None]), (r, r, 0, 0), mode="reflect"), k[:, :, None])


def _run(cube, p, v):
    """Of every square, depth and tile, from -1 to 1: how much more of what is seen there are fibres along the wrap than upright ones. ``p`` is in voxels of the cube."""
    import torch
    from torch.nn import functional as F
    wide, n, k = (SIDE + 2 * EDGE) * STEP + 1, len(p), SIDE // TILE
    q = F.interpolate(torch.cat([p, v], -1).movedim(-1, 1), size=(wide, wide), mode="bilinear", align_corners=True)
    s = torch.linspace(0, 1, DEPTHS, device=p.device)[None, :, None, None, None]
    size = torch.tensor(cube.shape[-3:], device=p.device, dtype=torch.float32)
    at = (((q[:, None, :3] + s * q[:, None, 3:]).movedim(2, -1) + 0.5) / size * 2 - 1).flip(-1)
    g = F.grid_sample(cube.expand(n, -1, -1, -1, -1), at, mode="bilinear", padding_mode="border", align_corners=False).reshape(-1, 1, wide, wide)
    g = _blur(g, FINE) - _blur(g, COARSE)
    a, b = EDGE * STEP, (EDGE + SIDE) * STEP
    along, up = g[:, :, a + 1:b + 1, a:b] - g[:, :, a - 1:b - 1, a:b], g[:, :, a:b, a + 1:b + 1] - g[:, :, a:b, a - 1:b - 1]  # it changes upwards across fibres along the wrap, and along the wrap across upright ones
    along, up = (F.avg_pool2d(x * x, TILE * STEP).reshape(n, DEPTHS, k * k) for x in (along, up))
    return ((along - up) / (along + up + 1e-9)).movedim(1, 2)


def look(sheets, scan, at_once=6, log=print) -> dict:
    """What lies between every sheet and the next, tile by tile: ``wave`` (how the fibres run at ``DEPTHS`` depths, from -1 to 1), ``ok`` (it is known), ``wide`` (voxels to the next sheet), ``sheet``, ``wrap``,
    ``row`` and ``column`` of the tile on its sheet, ``turn`` and ``centre`` (z, y, x); and ``on_top``, in what share of the places the two run on top of each other, where nothing can be asked."""
    import torch
    t0, of, ways, todo, on_top = time.time(), {}, {}, [], []
    card = "cuda" if torch.cuda.is_available() else "cpu"
    for i, s in enumerate(sheets):
        of.setdefault(s.wrap, []).append(i)

    def ahead(w):
        if w + 1 not in of:
            return []
        q, m = (np.concatenate([getattr(sheets[i], k)[::2, ::2].reshape(-1, 3) for i in of[w + 1]]) for k in ("P", "across"))
        k = np.isfinite(q).all(1) & np.isfinite(m).all(1)
        if k.sum() < 100:
            return []
        tree, out = cKDTree(q[k]), []
        for i in of[w]:
            d, n = _way(sheets[i], tree, q[k], m[k])
            on_top.append(n)
            if np.isfinite(d).sum() < 60 * 9:
                continue
            ways[i], ok = d, np.isfinite(d) & np.isfinite(sheets[i].P).all(-1)
            for a in range(0, max(d.shape[0] - SIDE // 2, 1), SIDE):
                for b in range(0, max(d.shape[1] - SIDE // 2, 1), SIDE):
                    o = ok[a:a + SIDE, b:b + SIDE]
                    if o.mean() > 0.06:
                        out.append((i, a, b, *sheets[i].P[a:a + SIDE, b:b + SIDE][o].mean(0)))
        return out
    with ThreadPoolExecutor(3) as ex:
        for r in ex.map(ahead, sorted(of)):
            todo += r
    if not todo:
        raise SystemExit("no two of these surfaces have numbers that follow each other and lie beside each other")
    todo = np.array(todo, np.float64)
    block = np.floor(todo[:, 3:] / BLOCK).astype(int)
    o = np.lexsort(block.T[::-1])
    todo, block = todo[o], block[o]
    parts = np.split(np.arange(len(todo)), np.flatnonzero(np.diff(block, axis=0).any(1)) + 1)
    log(f"  {len(todo)} squares of {SIDE * STEP} voxels between {len(sheets)} surfaces and those that follow them, {time.time() - t0:.0f} s")
    volume = scan if isinstance(scan, np.ndarray) else Volume(str(scan), cache=None)
    n, k, reach = len(todo), SIDE // TILE, int((SIDE / 2 + EDGE + 1) * STEP * 2**0.5 + FAR + 8)
    wave, there, wide, centre = np.zeros((n, k * k, DEPTHS), np.float32), np.zeros((n, k * k), np.float32), np.zeros((n, k * k), np.float32), np.zeros((n, k * k, 3), np.float32)
    row, column, turn = np.zeros((n, k * k), np.int32), np.zeros((n, k * k), np.int32), np.zeros((n, k * k), np.float32)

    def fetch(g):
        q = [_square(sheets[int(todo[e, 0])], ways[int(todo[e, 0])], *todo[e, 1:3].astype(int)) for e in g]
        p, v, t = (np.stack([x[c] for x in q]) for c in range(3))
        lo, hi = np.minimum(p, p + v).reshape(-1, 3).min(0), np.maximum(p, p + v).reshape(-1, 3).max(0)
        c = todo[g, 3:].mean(0)  # a piece that was filled in far away does not have to be read
        lo, hi = np.maximum(np.floor(lo) - 2, c - BLOCK / 2 - 2 * reach).astype(int), np.minimum(np.ceil(hi) + 3, c + BLOCK / 2 + 2 * reach).astype(int)
        if isinstance(volume, np.ndarray):
            lo, hi = np.clip(lo, 0, None), np.minimum(hi, volume.shape)
            return g, p, v, t, lo, volume[tuple(slice(a, b) for a, b in zip(lo, hi))]
        return g, p, v, t, lo, volume.box(lo, hi)
    done, t1, said, tiles = 0, time.time(), time.time(), lambda x: x[:, EDGE:EDGE + SIDE, EDGE:EDGE + SIDE].reshape(len(x), k, TILE, k, TILE, -1).mean((2, 4)).reshape(len(x), k * k, -1)
    with ThreadPoolExecutor(3) as ex, torch.inference_mode():
        wait, nxt = [ex.submit(fetch, g) for g in parts[:3]], 3
        while wait:
            g, p, v, t, lo, cube = wait.pop(0).result()
            if nxt < len(parts):
                wait.append(ex.submit(fetch, parts[nxt]))
                nxt += 1
            cube = torch.from_numpy(np.ascontiguousarray(cube)).to(card).float()[None, None]
            for b in range(0, len(g), at_once):
                s = slice(b, b + at_once)
                wave[g[s]] = _run(cube, torch.from_numpy(p[s] - lo.astype(np.float32)).to(card), torch.from_numpy(v[s]).to(card)).cpu().numpy()
            there[g], wide[g], centre[g] = t.reshape(len(g), -1), tiles(np.linalg.norm(v, axis=-1)[..., None])[..., 0], tiles(p)
            if card == "cuda":
                torch.cuda.empty_cache()
            done += len(g)
            if time.time() - said > 60:
                said = time.time()
                log(f"  {done} of {n} squares, {said - t1:.0f} s")
    for e, (i, a, b) in enumerate(todo[:, :3].astype(int)):
        r, c = np.divmod(np.arange(k * k), k)
        row[e], column[e] = a // TILE + r, b // TILE + c
        T = sheets[i].turn
        turn[e] = T[np.minimum(a + r * TILE + TILE // 2, T.shape[0] - 1), np.minimum(b + c * TILE + TILE // 2, T.shape[1] - 1)]
    sheet = np.repeat(todo[:, 0].astype(int), k * k)
    return dict(wave=wave.reshape(-1, DEPTHS), ok=there.ravel() > 0.7, wide=wide.ravel(), sheet=sheet, wrap=np.array([s.wrap for s in sheets])[sheet], row=row.ravel(), column=column.ravel(), turn=turn.ravel(),
                centre=centre.reshape(-1, 3), on_top=float(np.divide(*np.sum(on_top, 0))))


def _around(t, far):
    """The wave of every tile together with those around it on its sheet, and where there are enough of them."""
    out, much, full = np.zeros_like(t["wave"]), np.zeros(len(t["ok"]), np.float32), 2 * np.pi * far**2
    for i in np.unique(t["sheet"]):
        k = np.flatnonzero(t["sheet"] == i)
        a, b = t["row"][k], t["column"][k]
        W = np.zeros((a.max() + 1, b.max() + 1, DEPTHS + 1), np.float32)
        W[a, b, :-1], W[a, b, -1] = np.where(t["ok"][k, None], t["wave"][k], 0), t["ok"][k]
        W = nd.gaussian_filter(W, (far, far, 0), mode="constant", truncate=2.5)[a, b] * full
        out[k], much[k] = W[:, :-1] / np.maximum(W[:, -1:], 1e-6), W[:, -1]
    return out, t["ok"] & (much > 0.6 * full)


def _next(t, ok):
    """The tile of the next sheet that lies across from every tile, -1 where there is none."""
    r = np.full(len(ok), -1)
    for w in np.unique(t["wrap"]):
        a, b = (np.flatnonzero((t["wrap"] == q) & ok) for q in (w, w + 1))
        if len(a) and len(b):
            d, i = cKDTree(t["centre"][b]).query(t["centre"][a], distance_upper_bound=TILE * STEP)
            r[a[np.isfinite(d)]] = b[i[np.isfinite(d)]]
    return r


def _traits(w):
    f, much = w @ WAVES.T / DEPTHS, np.sqrt(w.var(-1))[:, None]
    return np.concatenate([f, f[:, 1:5] / (much + 0.02), much], 1)


def _teach(one, other, much, more):
    """Logistic regression: what says how much more likely something is one of the ``other`` than one of the first ones (the logarithm). ``much`` and ``more``: for how much each of them counts."""
    X, y, W = np.concatenate([one, other]), np.r_[np.zeros(len(one)), np.ones(len(other))], np.r_[much / much.sum(), more / more.sum()]
    k = np.arange(0, len(X), max(1, len(X) // MOST))
    X, y, W = X[k], y[k], W[k] * len(k) / W[k].sum()
    mean = np.average(X, 0, W)
    sd = np.sqrt(np.average((X - mean) ** 2, 0, W)) + 1e-9
    Z, w = np.c_[np.ones(len(X)), (X - mean) / sd], np.zeros(X.shape[1] + 1)
    for _ in range(40):
        p = 1 / (1 + np.exp(-np.clip(Z @ w, -30, 30)))
        s = np.linalg.solve((Z * (W * p * (1 - p))[:, None]).T @ Z + np.eye(len(w)), Z.T @ (W * (p - y)) + w)
        w -= s
        if np.abs(s).max() < 1e-6:
            break
    return lambda X: np.c_[np.ones(len(X)), (X - mean) / sd] @ w


def _weigh(t, far):
    """For every tile the logarithm of how much more likely it is that there are two sheets on the way to the next surface than one, and that there is half of one; nan where nothing can be said. And how well
    that can be told: the share of two steps taken as one that are surely called two, that of the half steps that are surely called half, and how often one of them has more than a single step. None where there is
    too little to learn from. It is done ``ROUNDS`` times: what already looks like something else teaches no more what one sheet looks like."""
    W, ok = _around(t, far)
    then, group = _next(t, ok), t["wrap"] // 2 % 2  # every wrap is judged by what others have taught
    k = np.flatnonzero(ok & (then >= 0))
    if min(np.bincount(group[ok], minlength=2).min(), np.bincount(group[k], minlength=2).min()) < 100:
        return None
    a, b, s = W[k], W[then[k]], np.arange(DEPTHS)
    pair = np.concatenate([a[:, ::2][:, :-1], (a[:, -1:] + b[:, :1]) / 2, b[:, ::2][:, 1:]], 1)  # two steps in as many depths as one,
    h = s / 2
    i, r = h.astype(int), (h % 1).astype(np.float32)
    i2 = np.minimum(i + 1, DEPTHS - 1)
    low, m = W[:, i] * (1 - r) + W[:, i2] * r, (DEPTHS - 1) // 2
    high = W[:, m + i] * (1 - r) + W[:, np.minimum(m + i2, DEPTHS - 1)] * r                      # and the two halves of one
    one, two, low, high = (_traits(q) for q in (W, pair, low, high))
    n = len(W)
    L = {q: np.full(n, np.nan) for q in ("two", "half")}
    told = {q: np.zeros(len(k)) for q in L} | {q + "_low": np.zeros(n) for q in L} | {q + "_high": np.zeros(n) for q in L}
    much, share = ok.astype(float) + 1e-9, np.array([1, 0.02, 0.02])
    for _ in range(ROUNDS):
        for g in (0, 1):
            teach, mine, e = ok & (group != g), group == g, group[k] != g
            f = {"two": _teach(one[teach], two[e], much[teach], (much[k] * much[then[k]])[e]), "half": _teach(one[teach], np.concatenate([low[teach], high[teach]]), much[teach], np.tile(much[teach], 2))}
            for q in L:
                L[q][mine] = f[q](one[mine])
                told[q][~e] = f[q](two[~e])
                told[q + "_low"][mine], told[q + "_high"][mine] = f[q](low[mine]), f[q](high[mine])
        likely = share * np.exp(np.clip(np.c_[np.zeros(n), L["two"], L["half"]], -30, 30))
        likely /= likely.sum(1, keepdims=True)
        much, share = np.where(ok, likely[:, 0], 0) + 1e-9, likely[ok].mean(0)
    for q in L:
        L[q] = np.where(ok, L[q], np.nan).astype(np.float32)
    sure = lambda x, y, w: float(np.average((x > SURE) & (x >= y), weights=w))
    halves, w, more = {q: np.concatenate([told[q + "_low"][ok], told[q + "_high"][ok]]) for q in L}, much[ok], much[k] * much[then[k]]
    return L["two"], L["half"], dict(two=sure(told["two"], told["half"], more), half=sure(halves["half"], halves["two"], np.tile(w, 2)),
                                     apart_two=_apart(L["two"][ok], told["two"], w, more), apart_half=_apart(L["half"][ok], halves["half"], w, np.tile(w, 2)))


def level(t):
    """In how many places the surfaces lie at the same height in the sheet, within an eighth of its thickness: 1 where all of them do, a quarter by chance. Surfaces that are shared out evenly, four sheets for
    every three of them, teach that this is what one sheet looks like; this tells."""
    W, ok = _around(t, AROUND)
    c = W[ok][:, :-1] @ np.exp(-2j * np.pi * np.arange(DEPTHS - 1) / (DEPTHS - 1))
    return float(np.mean(np.abs(np.angle(c * np.conj(c.mean()))) < np.pi / 4)) if len(c) else 0.0


def judge(t):
    """How many sheets there are from every tile to the next surface: 1, 2 or 0.5 where that is sure, 0 where it cannot be told, and nan where there is nothing to ask. Two and half are looked for close by; that it is one may also be told by
    what is around it twice as far. And how well it can be told (``_weigh``)."""
    near, wide = (_weigh(t, q * AROUND) for q in (1, 2))
    if near is None:
        raise SystemExit("there is too little here to learn from what one sheet looks like: give it more wraps, or more slices")
    two, half, facts = near
    with np.errstate(invalid="ignore"):
        says = np.any([(q[0] < -SURE) & (q[1] < -SURE) for q in (near, wide) if q], 0).astype(np.float32)
        says[(two > SURE) & (two >= half)], says[(half > SURE) & (half > two)] = 2, 0.5
    says[~np.isfinite(two)] = np.nan
    return says, facts


def _apart(a, b, much, more):
    """How often one of ``b`` has more than one of ``a``, each counting for as much as is said: 0.5 by chance, 1 always."""
    o = np.argsort(np.r_[a, b], kind="stable")
    x, y = np.r_[much, np.zeros(len(b))][o], np.r_[np.zeros(len(a)), more][o]
    return float((np.cumsum(x) * y).sum() / (x.sum() * y.sum()))


def spots(t, what, least=6):
    """The places where neighbouring tiles say the same, ``what`` being true: which tiles, the strongest place first."""
    out = []
    for i in np.unique(t["sheet"][what]):
        k = np.flatnonzero((t["sheet"] == i) & what)
        a, b = t["row"][k], t["column"][k]
        M = np.zeros((a.max() + 2, b.max() + 2), bool)
        M[a, b] = True
        label = nd.label(M, np.ones((3, 3)))[0][a, b]
        out += [k[label == q] for q in np.unique(label)]
    return sorted((q for q in out if len(q) >= least), key=len, reverse=True)


def draw(t, says, out, title="", wide=1500, tall=2400):
    """A map of the scroll: every strip is a wrap, the outer ones above, from left to right once around and from bottom to top the height."""
    ok = np.isfinite(says)
    turn = t["turn"] - t["wrap"]
    x = turn - np.floor(np.nanpercentile(turn[ok], 0.5) * 20) / 20
    z, w = t["centre"][:, 0], t["wrap"]
    lo, hi = np.percentile(z[ok], (0.1, 99.9))
    rows, wraps = int((hi - lo) / (TILE * STEP)) + 1, np.arange(w[ok].min(), w[ok].max() + 1)[::-1]
    high = int(np.clip(tall // len(wraps) - 3, 4, max(4, 3 * rows)))
    I = np.full((len(wraps) * (high + 3), wide, 3), PAPER, np.uint8)
    y = (wraps[0] - w) * (high + 3) + high - 1 - np.clip((z - lo) / max(hi - lo, 1) * (high - 1), 0, high - 1).round().astype(int)
    thick, reach = max(1, int(np.ceil(high / rows))), np.full(len(ok), 0.005)
    for i in np.unique(t["sheet"]):  # how much of a turn a tile is wide
        k = np.flatnonzero((t["sheet"] == i) & np.isfinite(turn))
        a, at = np.unique(t["column"][k], return_inverse=True)
        if len(a) > 1:
            reach[k] = np.abs(np.gradient(np.bincount(at, turn[k]) / np.bincount(at), a))[at]
    for kind, colour in ((0, PALE), (1, GREY), (0.5, BLUE), (2, RED)):
        for k in np.flatnonzero((says == kind) & np.isfinite(x)):
            m = np.clip(reach[k] * wide / 2, 0.5, 40)
            a = max(0, y[k] - thick + 1)
            I[max(a, (wraps[0] - w[k]) * (high + 3)):y[k] + 1, max(0, int(x[k] * wide - m)):max(0, int(np.ceil(x[k] * wide + m)))] = colour
    top, left, foot = 92 if title else 58, 74, 40
    F = np.full((top + len(I) + foot, left + wide + 30, 3), PAPER, np.uint8)
    F[top:top + len(I), left:left + wide] = I
    put = lambda s, u, v, size=0.55: cv2.putText(F, s, (int(u), int(v)), cv2.FONT_HERSHEY_SIMPLEX, size, INK, 1, cv2.LINE_AA)
    if title:
        put(title, left, 32, 0.75)
    u = left
    for colour, s in ((GREY, "one sheet to the next wrap"), (RED, "two: one was passed over"), (BLUE, "half: two surfaces on one sheet"), (PALE, "cannot be told")):
        F[top - 38:top - 22, u:u + 26] = colour
        put(s, u + 34, top - 24)
        u += 68 + cv2.getTextSize(s, cv2.FONT_HERSHEY_SIMPLEX, 0.55, 1)[0][0]
    every = next(q for q in (1, 2, 5, 10, 20, 50) if q * (high + 3) > 26)
    for i, q in enumerate(wraps):
        if q % every == 0:
            put(str(q), 12, top + i * (high + 3) + high / 2 + 6)
    put("every strip is a wrap, the outer ones above; from left to right once around, from bottom to top the height", left, len(F) - 14)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    if not cv2.imwrite(str(out), F[..., ::-1]):
        raise SystemExit(f"{out}: this picture could not be written")
    return F


def fibres(folder, out=None, scan=None, wraps=None, z=None, processes=6, log=print):
    """Ask the fibres between the surfaces in ``folder``: writes ``between.tif`` next to each of them, how many sheets there are from there to the next surface (1, 2 or 0.5; nan where that cannot be told), the
    map ``out``, and beside it a list of the places as a point collection of VC3D. ``scan``: the level of the zarr volume they lie on, for surfaces of others."""
    t0 = time.time()
    path, by = place(folder)
    folders = tifxyz.find([path])
    if not folders:
        raise SystemExit(f"{path}: there are no tifxyz surfaces")
    meta = json.loads((folders[0] / "meta.json").read_text())
    if scan is None and not meta.get("prediction"):
        raise SystemExit("which scan do these surfaces lie on? (--scan PATH_OR_URL)")
    if meta.get("flat"):
        raise SystemExit("not for flat pieces: there the layers do not go round")
    scan = scan_for(meta.get("prediction", ""), scan) if not isinstance(scan, np.ndarray) else scan
    with ThreadPoolExecutor(processes) as ex:
        sheets = list(ex.map(lambda f: _Sheet(f, by), folders))
    if wraps:
        sheets = [s for s in sheets if min(wraps) <= s.wrap <= max(wraps)]
    if z:
        for s in sheets:
            s.P[~((s.P[..., 0] >= z[0]) & (s.P[..., 0] < z[1]))] = np.nan
    t = look(sheets, scan, log=log)
    says, f = judge(t)
    um = re.search(r"-([\d.]+)um-.*/(\d)$", str(scan).replace("\\", "/").rstrip("/"))
    um = float(um[1]) * 2 ** int(um[2]) if um else 0
    log(f"what can be told apart here: two steps taken as one are surely called two in {f['two']:.0%} of the places, half steps are surely called half in {f['half']:.0%} "
        f"(two against one is told right in {f['apart_two']:.1%} of the cases, half against one in {f['apart_half']:.1%}; 50% would be chance)")
    f["level"], f["on_top"] = level(t), t["on_top"]
    log(f"{f['level']:.0%} of the places lie at the same height in their sheet (by chance: 25%); in {f['on_top']:.1%} two surfaces with numbers that follow each other run less than {NEAR:g} voxels apart, on one sheet: nothing "
        "is asked there")
    if f["apart_two"] < ENOUGH or f["level"] < LEVEL:
        raise SystemExit(f"that is too little ({ENOUGH:.0%} told right, two against one, and {LEVEL:.0%} at the same height are needed), so nothing is said about these surfaces: they do not lie on the papyrus "
                         "closely enough, or many of them are wrong")
    one, two, half = (np.mean(says[np.isfinite(says)] == q) for q in (1, 2, 0.5))
    log(f"from one surface to the next: surely one sheet in {one:.1%} of the places, surely two in {two:.1%}, surely half of one in {half:.1%}; in the rest it cannot be told")
    points, tile = {}, (TILE * STEP * um / 1e4) ** 2
    for name, what in (("two sheets", 2), ("half a sheet", 0.5)):
        q = spots(t, says == what)
        if q:
            log(f"  {name}, the largest of {len(q)} places:")
        for n, k in enumerate(q[:200]):
            c, s = np.median(t["centre"][k], 0), sheets[t["sheet"][k[0]]]
            if n < 8:
                log(f"    from {s.name} to wrap {s.wrap + 1}, z {c[0]:.0f}, y {c[1]:.0f}, x {c[2]:.0f}: " + (f"{len(k) * tile:.2f} cm2" if um else f"{len(k)} tiles"))
            points.setdefault(name, []).append((c, s, len(k)))
    for i, s in enumerate(sheets):
        k = np.flatnonzero((t["sheet"] == i) & (says > 0))
        M = np.full((s.P.shape[0] // TILE + 2, s.P.shape[1] // TILE + 2), np.nan, np.float32)
        M[t["row"][k], t["column"][k]] = says[k]
        a, b = (np.minimum((np.arange(n) * s.step / STEP / TILE).astype(int), m - 1) for n, m in zip(s.shape, M.shape))
        M, where = M[np.ix_(a, b)], next(q for q in folders if q.name == s.name)
        tifxyz.put(where / "between.tif", np.where(np.isfinite(tifffile.imread(where / "turn.tif")), M.T if s.lying else M, np.nan))
    if out:
        draw(t, says, out)
        log(f"{out}: the map")
        to = lambda c: tifxyz.scaled(c.astype(np.float32), 1 / by) * float(meta.get("mesh_scale", 1)) + float(meta.get("mesh_offset", 0))  # in the voxels of the surfaces
        C, n = {}, 0
        for j, (name, q) in enumerate(points.items()):
            P = {}
            for c, s, size in q:
                n += 1
                P[str(n)] = dict(p=[float(v) for v in to(c)[::-1]], creation_time=0)
            C[str(j + 1)] = dict(name=f"{name} to the next surface", points=P, metadata=dict(winding_is_absolute=False), color=[0.8, 0.15, 0.13] if name.startswith("two") else [0.16, 0.38, 0.87])
        g = Path(out).with_suffix(".json")
        g.write_text(json.dumps(dict(vc_pointcollections_json_version="1", collections=C)))
        log(f"{g}: {n} places, as points for VC3D")
    log(f"{len(sheets)} surfaces: between.tif in each of them, {time.time() - t0:.0f} s")
    return t, says, f
