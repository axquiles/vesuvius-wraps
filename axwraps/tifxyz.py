"""tifxyz surfaces, the mesh format of VC3D: a grid of 3D points in x.tif, y.tif, z.tif plus meta.json. Invalid points are -1."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def read(folder) -> tuple[np.ndarray, float]:
    """Points ``[rows, columns, (x, y, z)]`` with nan where there is no surface, and the grid step in voxels."""
    import tifffile
    f = Path(folder)
    g = np.stack([tifffile.imread(f / f"{k}.tif") for k in "xyz"], -1).astype(np.float32)
    g[~(np.isfinite(g).all(-1) & (g[..., 2] > 0))] = np.nan
    meta = json.loads((f / "meta.json").read_text()) if (f / "meta.json").exists() else {}
    return g, 1 / float(meta.get("scale", [0.05])[0])


def scaled(points, by):
    """Points of one level of a scan in the voxels of another one, ``by`` times finer. A whole number is the middle of a voxel, so the first voxel of the coarser level, 0, lies at (by - 1) / 2."""
    return points if by == 1 else points * np.float32(by) + np.float32((by - 1) / 2)


def own(points, meta):
    """The points of a sheet of this program in the voxels that it was numbered in: without what ``--mesh-scale`` did to them (versions before 1.2.1 left out the half voxels)."""
    return (points - np.float32(meta.get("mesh_offset", 0))) / np.float32(meta.get("mesh_scale", 1))


def write(folder, points, step=10, **meta):
    import tifffile
    f = Path(folder)
    f.mkdir(parents=True, exist_ok=True)
    ok = np.isfinite(points).all(-1)
    for i, k in enumerate("xyz"):
        tifffile.imwrite(f / f"{k}.tif", np.where(ok, points[..., i], -1).astype(np.float32), compression="zlib")
    lo, hi = np.nanmin(points[ok], 0), np.nanmax(points[ok], 0)
    d = dict(uuid=f.name, name=f.name, type="seg", format="tifxyz", scale=[1 / step, 1 / step], bbox=[lo.tolist(), hi.tolist()], **meta)
    (f / "meta.json").write_text(json.dumps(d, default=float))


def put(file, values):
    """One number for every point of a surface, next to it: ``turn.tif`` is the winding coordinate, as other programs write it too."""
    import tifffile
    tifffile.imwrite(file, values.astype(np.float32), compression="zlib")


def find(paths) -> list[Path]:
    """Every tifxyz folder in (or directly under) the given paths."""
    out = []
    for p in map(Path, paths):
        out += [p] if (p / "x.tif").exists() else sorted(q.parent for q in p.glob("*/x.tif"))
    return out
