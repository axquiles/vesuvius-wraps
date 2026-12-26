"""Command line: vesuvius-wraps {axis,number,join,check,sheets,export,draw}."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def _surface(a):
    from .volume import published_surface
    if a.surface:
        return a.surface
    if not a.scroll:
        raise SystemExit("give a surface prediction (--surface PATH_OR_URL) or a published one (--scroll PHercXXXX [--volume ID])")
    return published_surface(a.scroll, a.volume or "")


def _axis(a, surface):
    from .axis import Axis
    from .volume import level_of, volume_id
    if getattr(a, "axis", None):
        return Axis.load(a.axis)
    q = Axis.published(a.scroll, a.volume or volume_id(surface), level_of(surface)) if a.scroll and not getattr(a, "flat", False) else None
    print(f"axis: the published umbilicus ({len(q.z)} points)" if q else "axis: to be found in the surface prediction")
    return q


def _source(p):
    p.add_argument("--scroll", help="a scroll of the open data bucket, for example PHerc0139")
    p.add_argument("--volume", help="its volume id, for example 20250728140407 (default: the newest with a surface prediction)")
    p.add_argument("--surface", help="any binary surface prediction instead: path or URL of a zarr array (z, y, x)")


def main(argv=None):
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)  # progress is visible in log files too
    p = argparse.ArgumentParser(prog="vesuvius-wraps", description="Which wrap is every papyrus line of a scroll on? One global, consistent answer.")
    s = p.add_subparsers(dest="do", required=True)
    q = s.add_parser("axis", help="print and save the scroll axis (published, or estimated)")
    _source(q)
    q.add_argument("-o", "--out", default="umbilicus.json")
    q.add_argument("--z", type=int, nargs=2, metavar=("Z0", "Z1"))
    q.add_argument("--estimate", action="store_true", help="estimate it even if there is a published one")
    q = s.add_parser("number", help="number every line of a region")
    _source(q)
    q.add_argument("-o", "--out", default="wraps.npz")
    q.add_argument("--axis", help="umbilicus.json (default: the published one; if there is none, it is found)")
    q.add_argument("--flat", action="store_true", help="the piece is a stack of layers that never goes round (flat fragments)")
    for k in "zyx":
        q.add_argument(f"--{k}", type=int, nargs=2, metavar=(f"{k.upper()}0", f"{k.upper()}1"), help="default: everything")
    q.add_argument("--sense", type=int, choices=(-1, 1), help="how the number changes when the angle passes +180 degrees (default: measured)")
    q.add_argument("--threshold", type=int, default=0, help="a voxel is papyrus when it is above this value")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("join", help="solve this count and others of the same scroll together")
    q.add_argument("wraps")
    q.add_argument("others", nargs="+", help="winding_inference stores (the team's winding model, sheetwalk, this program's export), or other wraps.npz")
    q.add_argument("-o", "--out", default="joined.npz")
    q.add_argument("--scale", type=float, default=1.0, help="multiplies the coordinates of the other counts, when they were made at another resolution")
    q.add_argument("--weight", type=float, default=0.5, help="what each of the others counts for, against what is seen in the surface prediction (default: 0.5)")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("check", help="find where surfaces (tifxyz) move to another wrap")
    q.add_argument("wraps")
    q.add_argument("meshes", nargs="+", help="tifxyz folders, or folders full of them")
    q.add_argument("-o", "--out", help="write a map per surface here")
    q.add_argument("--mesh-scale", type=float, default=1.0, help="multiplies the mesh coordinates (0.25: meshes traced at full resolution, prediction made on level 2)")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("sheets", help="write one flattened tifxyz surface per wrap")
    q.add_argument("wraps")
    q.add_argument("out")
    q.add_argument("--wraps", dest="which", type=int, nargs="+", help="wrap numbers (default: all)")
    q.add_argument("--z", type=int, nargs=2, metavar=("Z0", "Z1"))
    q.add_argument("--angle", type=float, nargs=2, default=(-180.0, 180.0), metavar=("A0", "A1"), help="degrees around the axis")
    q.add_argument("--step", type=int, default=10, help="distance between grid points, voxels")
    q.add_argument("--offset", type=int, default=0, help="added to the wrap number in the names")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("export", help="write inputs for the spiral fit: winding-inference crossings, relative windings and umbilicus")
    q.add_argument("wraps")
    q.add_argument("out")
    q.add_argument("--rays", type=int, default=60, help="rays per block of 256 voxels")
    q.add_argument("--half", type=int, default=128, help="length of a ray to each side of its seed, voxels")
    q.add_argument("--least-confidence", type=float, default=0.8)
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("draw", help="a slice with every line in the colour of its wrap")
    q.add_argument("wraps")
    q.add_argument("z", type=int)
    q.add_argument("out")
    q.add_argument("--box", type=int, nargs=4, metavar=("Y0", "Y1", "X0", "X1"))
    q.add_argument("--scan", help="OME-Zarr scan (its root) to draw below the lines")
    q.add_argument("--level", type=int, help="pyramid level of the scan to read (default: the one the lines were found on)")
    q.add_argument("--scale", type=float, default=1.0)
    q.add_argument("--meshes", nargs="*", default=[])
    q.add_argument("--numbers", type=int, default=0, help="write the numbers every so many voxels")
    q.add_argument("--side-by-side", action="store_true")
    a = p.parse_args(argv)

    from .region import Wraps
    if a.do == "axis":
        from .axis import estimate
        from .volume import open_volume
        f = _surface(a)
        q = None if a.estimate else _axis(a, f)
        if q is None:
            v = open_volume(f)
            q = estimate(v, *(a.z or (0, v.shape[0])))
        q.save(a.out)
        print(f"{a.out}: {len(q.z)} points")
    elif a.do == "number":
        f = _surface(a)
        w = Wraps.compute(f, _axis(a, f), a.z, a.y, a.x, sense=a.sense, flat=a.flat, processes=a.processes, threshold=a.threshold)
        w.save(a.out)
        print(f"{a.out}: {len(w.K)} patches, wraps {w.wrap[w.main].min()} to {w.wrap[w.main].max()}")
    elif a.do == "join":
        from .join import join
        w = join(Wraps.load(a.wraps), a.others, a.scale, a.weight, processes=a.processes)
        w.save(a.out)
        print(f"{a.out}: {w.main.sum()} patches with a number, wraps {w.wrap[w.main].min()} to {w.wrap[w.main].max()}")
    elif a.do == "check":
        from .check import check
        check(Wraps.load(a.wraps), a.meshes, a.out, processes=a.processes, mesh_scale=a.mesh_scale)
    elif a.do == "sheets":
        from .sheets import build
        build(Wraps.load(a.wraps), a.out, a.which, a.z, a.angle, a.step, processes=a.processes, offset=a.offset)
    elif a.do == "export":
        from . import export
        w, out = Wraps.load(a.wraps), Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        r = export.rays(w, a.rays, a.half, a.least_confidence, processes=a.processes)
        m = export.crossings(r, out / "winding_inference")
        export.point_collections(r, out / "relative_windings.json")
        w.axis.save(out / "umbilicus.json")
        print(f"{out}: winding_inference ({m['num_rays']} rays, {m['num_crossings']} crossings), relative_windings.json, umbilicus.json")
    elif a.do == "draw":
        import cv2
        import numpy as np
        from .draw import section
        base, I = section(Wraps.load(a.wraps), a.z, a.box, a.scan, a.scale, a.level, a.meshes, a.numbers)
        cv2.imwrite(a.out, np.hstack([base, np.zeros((len(I), 6, 3), np.uint8), I]) if a.side_by_side else I)
        print(a.out, I.shape)


if __name__ == "__main__":
    main()
