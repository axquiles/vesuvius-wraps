"""Read another count of the same scroll, and find how its numbers correspond to ours.

Every program starts at its own number, counts inwards or outwards and has its own line where a turn ends. The other count can be

* a ``winding_inference_crossings`` store: what the team's neural winding model, sheetwalk or ``vesuvius-wraps export`` write;
* another ``wraps.npz``, for instance made from another surface prediction of the same scan."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .region import Wraps, angle_of

BINS, MOST = 720, 60  # directions around the axis; number differences looked at to each side of the most common one


def store_of(path):
    path = Path(path)
    return next((q for q in (path, path / "winding_inference") if (q / "manifest.json").exists()), None)


def turn(a, b, sense):
    """What the number of a sheet changes by when the direction around the axis goes from ``a`` to ``b`` (radians) and passes the +-180 degree line."""
    d = b - a
    return np.where(d < -np.pi, 1, np.where(d > np.pi, -1, 0)) * sense


def crossings(path, lo=(-np.inf,) * 3, hi=(np.inf,) * 3, scale=1.0) -> dict:
    """The sheets that another count found between ``lo`` and ``hi``: ``p`` (z, y, x), ``n`` the whole number it gives them, ``at`` the point whose
    direction that number is for, ``ray`` which of its rays met them (in order; -1 in a ``wraps.npz``) and ``sure``, from 0 to 1."""
    if (store := store_of(path)) is None:
        w = Wraps.load(path)
        p, n = w.centre[w.main] * scale, w.wrap[w.main]
        s = ((p >= lo) & (p < hi)).all(1)
        p = p[s].astype(np.float32)
        return dict(p=p, n=n[s].astype(np.int32), at=p, ray=np.full(len(p), -1), sure=w.confidence[w.main][s])
    parts, rays = [], 0
    for shard in json.loads((store / "manifest.json").read_text())["shards"]:
        f = store / shard["name"]
        o, d, first, t = (np.load(f / f"{q}.npy") for q in ("ray_origin_zyx", "ray_step_zyx", "crossing_offsets", "crossing_t"))
        r = np.repeat(np.arange(len(o)), np.diff(first))
        p = at = (o[r] + t[:, None] * d[r]) * scale
        if (f / "crossing_winding.npy").exists():  # one global number per crossing
            n = np.load(f / "crossing_winding.npy")
            s = n != np.iinfo(n.dtype).min
        else:  # wraps further out than the start of the ray, which has its own number
            n, at = np.load(f / "crossing_level.npy").astype(np.int32) + np.load(f / "seed_winding.npy")[r], o[r] * scale
            s = np.ones(len(n), bool)
        sure = np.load(f / "crossing_firmness.npy") / 100 if (f / "crossing_firmness.npy").exists() else np.ones(len(n))
        s &= ((p >= lo) & (p < hi)).all(1)
        parts.append((p[s].astype(np.float32), n[s].astype(np.int32), at[s].astype(np.float32), rays + r[s], sure[s].astype(np.float32)))
        rays += len(o)
    return dict(zip(("p", "n", "at", "ray", "sure"), (np.concatenate(q) for q in zip(*parts))))


def correspond(ours, theirs, angle):
    """How the numbers of two counts correspond at the same points: ``ours = way * theirs + start``, plus ``jump`` (-1, 0 or 1) in the
    directions past ``cut``, where the turn of the other one ends. Returns (way, start, jump, cut in radians, how many points say so)."""
    best = None
    b = np.clip(((angle + np.pi) / (2 * np.pi) * BINS).astype(int), 0, BINS - 1)
    for way in (1, -1):
        d = ours - way * theirs
        v, m = np.unique(d, return_counts=True)
        low = v[m.argmax()] - MOST
        s = (d >= low) & (d <= low + 2 * MOST)
        count = np.zeros((BINS, 2 * MOST + 3), np.int64)
        np.add.at(count, (b[s], d[s] - low + 1), 1)
        before = np.vstack([np.zeros(count.shape[1], np.int64), np.cumsum(count, 0)])
        after = before[-1] - before
        for jump in (0, 1, -1):
            q = before[:, 1:-1] + after[:, 1 + jump:after.shape[1] - 1 + jump]
            i, k = np.unravel_index(q.argmax(), q.shape)
            if best is None or q[i, k] > best[4]:
                best = way, int(low + k), jump, i / BINS * 2 * np.pi - np.pi, int(q[i, k])
    return best

