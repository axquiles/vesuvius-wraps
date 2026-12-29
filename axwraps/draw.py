"""Pictures of an xy slice: every line of the surface prediction in the colour of its wrap number, over the scan, with meshes on top.

Eight colours are repeated, so neighbouring wraps always differ: a sheet that is followed correctly keeps its colour all the way round
and changes it only at angle +-180 degrees (straight down from the axis), where the count goes up by one."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from . import tifxyz
from .volume import level_of, open_volume

COLOURS = np.array([(60, 60, 230), (40, 165, 255), (70, 235, 240), (80, 200, 70), (220, 210, 60), (255, 110, 70), (240, 90, 170), (200, 120, 250)], np.uint8)  # BGR


def cut(mesh, z):
    """Where a tifxyz mesh crosses height z: list of polylines (x, y)."""
    G, _ = tifxyz.read(mesh)
    x, y, h = (G[..., k] for k in range(3))
    a, b = h[:-1], h[1:]
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = (np.minimum(a, b) <= z) & (np.maximum(a, b) > z)
        w = (z - a) / (b - a)
        X, Y = x[:-1] * (1 - w) + x[1:] * w, y[:-1] * (1 - w) + y[1:] * w
    row = np.where(ok.any(0), ok.argmax(0), -1)
    out, line = [], []
    for c, r in list(enumerate(row)) + [(0, -1)]:
        p = (X[r, c], Y[r, c]) if r >= 0 else None
        if p is None or (line and np.hypot(p[0] - line[-1][0], p[1] - line[-1][1]) > 80):
            if len(line) > 1:
                out.append(np.array(line))
            line = []
        if p is not None:
            line.append(p)
    return out


def scan_slice(scan, z, y0, y1, x0, x1, level=0, base=0):
    """A slice of an OME-Zarr scan (its root), read at the given pyramid level, as grey values. The coordinates are voxels of level ``base``."""
    if level < base:
        raise SystemExit(f"the lines were found on level {base} of the scan: --level must be {base} or more")
    v, d = open_volume(f"{str(scan).rstrip('/')}/{level}"), 2 ** (level - base)
    return v.box((z // d, y0 // d, x0 // d), (z // d + 1, -(-y1 // d), -(-x1 // d)))[0].astype(np.float32)


def section(wraps, z, box=None, scan=None, scale=1.0, level=None, meshes=(), numbers=0):
    """BGR picture of the slice at height ``z``. ``box`` = (y0, y1, x0, x1); ``level`` = pyramid level of the scan to read (default: the one
    the lines were found on); ``numbers`` = write the wrap number every so many voxels."""
    import cv2
    own = level_of(wraps.path)
    level = own if level is None else level
    lo, hi = wraps.box
    y0, y1, x0, x1 = box or (int(lo[1]), int(hi[1]), int(lo[2]), int(hi[2]))
    N, F = wraps.slice(z, y0, y1, x0, x1)
    solid = cv2.morphologyEx(F.astype(np.uint8), cv2.MORPH_OPEN, np.ones((24, 24), np.uint8))  # filled blocks outside the scan mask, not lines
    F &= (cv2.dilate(solid, np.ones((5, 5), np.uint8)) == 0) | (N != -9999)
    size = (round((x1 - x0) * scale), round((y1 - y0) * scale))
    if scan is None:
        base = np.full((size[1], size[0], 3), 24, np.uint8)
    else:
        c = scan_slice(scan, z, y0, y1, x0, x1, level, own)
        a, b = np.percentile(c[c > 0], [20, 99.7]) if (c > 0).any() else (0, 1)
        g = np.uint8(np.clip((c - a) / max(b - a, 1e-6) * 235, 0, 235))
        base = cv2.cvtColor(cv2.resize(g, size, interpolation=cv2.INTER_AREA if scale * 2 ** (level - own) < 1 else cv2.INTER_CUBIC), cv2.COLOR_GRAY2BGR)
    Q = np.zeros((*N.shape, 3), np.uint8)
    Q[F] = 120  # grey: seen, not numbered
    s = N != -9999
    Q[s] = COLOURS[N[s] % 8]
    Q = cv2.resize(Q, size, interpolation=cv2.INTER_NEAREST if scale >= 1 else cv2.INTER_AREA)
    if scan is not None:
        Q[cv2.resize((c > 0).astype(np.uint8), size, interpolation=cv2.INTER_NEAREST) == 0] = 0  # nothing outside the mask of the scan
    m = Q.max(-1, keepdims=True).astype(np.float32) / 255
    I = np.uint8(np.clip(base * (1 - 0.75 * np.minimum(m * 1.4, 1)) + Q * 0.8, 0, 255))
    if numbers:
        for x in range(numbers // 2, N.shape[1], numbers):
            last = None
            for y in np.flatnonzero(s[:, x]):
                if N[y, x] != last:
                    last = N[y, x]
                    cv2.putText(I, str(last), (int(x * scale), int(y * scale) + 4), 0, 0.4, (255, 255, 255), 1, cv2.LINE_AA)
    def write(text, p, height=0.5):
        for colour, thick in (((0, 0, 0), 4), ((255, 255, 255), 1)):
            cv2.putText(I, text, p, 0, height, colour, thick, cv2.LINE_AA)
    lines = [(k, Path(f).name.split("_")[0], line) for k, f in enumerate(tifxyz.find(meshes)) for line in cut(f, z)]
    for colour, thick in (((0, 0, 0), 5), ((255, 255, 255), 2)):  # white with a black border, readable over any colour
        for _, _, line in lines:
            cv2.polylines(I, [np.int32(np.round((line - [x0, y0]) * scale * 8))[:, None]], False, colour, thick, cv2.LINE_AA, 3)
    for k, name, line in lines:
        q = (line - [x0, y0]) * scale
        s_ = np.flatnonzero(((q > [20, 20]) & (q < [size[0] - 60, size[1] - 20])).all(1))
        for j in s_[len(s_) // 6 + 5 * (k % 2)::max(20, len(s_) // 2)]:
            write(name, (int(q[j][0]) + 8, int(q[j][1]) + 4))
    return base, I
