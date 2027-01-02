"""Command line: axwraps {unroll,surface,axis,number,join,check,sheets,picture,fibres,export,draw}."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__

DEVICES = {"con", "prn", "aux", "nul", *(f"{k}{n}" for k in ("com", "lpt") for n in range(1, 10))}  # on Windows


def _surface(a):
    from .volume import published_surface
    if a.surface:  # ``surface.py`` writes a group: what counts is the array in it
        return f"{a.surface}/0" if (Path(a.surface) / "0/.zarray").exists() else a.surface
    if not a.scroll:
        raise SystemExit("give a surface prediction (--surface PATH_OR_URL) or a published one (--scroll PHercXXXX [--volume ID])")
    return published_surface(a.scroll, a.volume or "", print)


def _axis(a, surface):
    from .axis import Axis
    from .volume import made_of
    if getattr(a, "axis", None):
        return Axis.load(a.axis)
    m = made_of(surface)
    scroll = a.scroll or m["scroll"]
    q = Axis.published(scroll, a.volume or m["scan"], m["level"]) if scroll and not getattr(a, "flat", False) else None
    print(f"axis: the published umbilicus ({len(q.z)} points)" if q else "axis: to be found in the surface prediction")
    return q


def _source(p):
    p.add_argument("--scroll", help="a scroll of the open data bucket, for example PHerc0139")
    p.add_argument("--volume", help="its volume id, for example 20250728140407 (default: of those with a surface prediction, one of the whole scroll, with published maps of its layers, and the finest)")
    p.add_argument("--surface", help="any binary surface prediction instead: path or URL of a zarr array (z, y, x)")


def main(argv=None):
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)  # progress is visible in log files too
    p = argparse.ArgumentParser(prog="axwraps", description="Which wrap is every papyrus line of a scroll on? One global, consistent answer.")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    s = p.add_subparsers(dest="do", required=True)
    q = s.add_parser("unroll", help="all of it with one command: surface, number, sheets and picture, one after the other")
    q.add_argument("source", help="a scroll of the open data bucket, for example PHerc0332; or any scan, best at 8 to 10 microns: path or URL of one level of a zarr volume")
    q.add_argument("folder", help="where everything is written. What is done is kept: the same command goes on where it was stopped")
    q.add_argument("--volume", help="its volume id, for example 20251211183505 (default: of those with a surface prediction, one of the whole scroll, with published maps of its layers, and the finest)")
    q.add_argument("--z", type=int, nargs=2, metavar=("Z0", "Z1"), help="only these slices, in whole blocks of 256 (default: all of the scroll. The sheets of a big one do not fit in the memory at once: in parts then, by a few thousand slices)")
    q.add_argument("--quick", action="store_true", help="from the published surface prediction and without the networks, also when there is a graphics card")
    q.add_argument("--flat", action="store_true", help="it is no scroll but a piece whose layers lie flat on each other and never go round")
    q.add_argument("--mesh-scale", type=float, help="multiplies the coordinates of the sheets (default: what brings them to the scan at full resolution, as VC3D wants it)")
    q.add_argument("--joints", action="store_true", help="find where the scroll was glued, in the core, and do not count the layer too many, as number does with --joints. Not by itself, because it needs a scan in which the fibres are seen well")
    q.add_argument("--known", nargs="+", metavar="FILE", help="windings that people gave, as for number. In a folder that is done already, with this or with --joints only the numbers, the sheets and the picture are made again, next to the first ones")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("surface", help="mark the sheets of a scan here, with a network that finds more of them than the published predictions do (graphics card)")
    q.add_argument("--scroll", help="a scroll of the open data bucket: the scan its published prediction was made on")
    q.add_argument("--volume", help="its volume id (default: of those with a surface prediction, one of the whole scroll, with published maps of its layers, and the finest)")
    q.add_argument("--scan", help="any scan instead, best at 8 to 10 microns: path or URL of one level of a zarr volume")
    q.add_argument("-o", "--out", default="surface.zarr")
    q.add_argument("--close", type=float, default=10, help="look a second time, at the scan enlarged, where the sheets are nearer to each other than so many voxels (default: 10; 0: never)")
    q.add_argument("--air", type=float, help="leave out the cubes whose brightness deviates by less than this: nothing but air (default: 8 in the published scans, 0 in others)")
    for k in "zyx":
        q.add_argument(f"--{k}", type=int, nargs=2, metavar=(f"{k.upper()}0", f"{k.upper()}1"), help="default: everything")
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
    q.add_argument("--directions", metavar="LASAGNA_JSON", help="maps of the direction of the layers, path or URL of a *.lasagna.json (default: the published ones of that scan, when there are any)")
    q.add_argument("--no-directions", action="store_true", help="do without them")
    q.add_argument("--turns", metavar="FILE", help="outside of the core, ask a second network too, the team's winding surface model, how many turns there are, and keep what it says in this file (npz): "
                   "where the sheets are nearer to each other than 10.5 voxels and, from a published surface prediction, also where they have room. It takes a graphics card, and 1.2 GB the first time")
    q.add_argument("--joints", metavar="FILE", help="find where the scroll was glued, in the core, and do not count the layer too many: the fibres of the papyrus tell, because no back is seen between two lines there. "
                   "Everything is numbered again without those places. What is seen is kept in this file (npz). It takes a graphics card")
    q.add_argument("--scan", help="for --turns and --joints, when the scan is not a published one: path or URL of the level of the zarr volume that the surface prediction was made on")
    q.add_argument("--known", nargs="+", metavar="FILE", help="windings that people gave, of a few places or of many: point collections of VC3D, the anchors of a spiral dataset, or text (z y x winding). "
                   "Everything is solved again with them; FILE*0.25 when they are in voxels of the whole scan")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("join", help="solve this count and others of the same scroll together")
    q.add_argument("wraps")
    q.add_argument("others", nargs="+", help="winding_inference stores (the team's winding model, sheetwalk, scrollturns, this program's export), folders with one tifxyz surface per "
                   "turn (voluta), constraints.npz of turncount, or other wraps.npz; PATH*0.25 multiplies the coordinates of that one alone")
    q.add_argument("-o", "--out", default="joined.npz")
    q.add_argument("--scale", type=float, default=1.0, help="multiplies the coordinates of the other counts, when they were made at another resolution")
    q.add_argument("--weight", type=float, default=0.2, help="what each of the others counts for, against what is seen in the surface prediction (default: 0.2)")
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
    q.add_argument("--angle", type=float, nargs=2, default=(-180.0, 180.0), metavar=("A0", "A1"), help="degrees along the wrap: 0 is up in an xy slice, +-180 straight down")
    q.add_argument("--step", type=int, default=5, help="distance between grid points, voxels")
    q.add_argument("--offset", type=int, default=0, help="added to the wrap number in the names")
    q.add_argument("--mesh-scale", type=float, default=1.0, help="multiplies the coordinates that are written (4: what was numbered on level 2 of a scan goes on the scan at full resolution, as VC3D wants it)")
    q.add_argument("--turns", metavar="FOLDER", help="where a sheet is not seen, ask the team's winding surface model where it passes, and keep what it says in this folder. "
                   "It takes a graphics card, and 1.2 GB the first time")
    q.add_argument("--scan", help="for --turns, when the scan is not a published one: path or URL of the level of the zarr volume that the surface prediction was made on")
    q.add_argument("--processes", type=int, default=6)
    q = s.add_parser("picture", help="the scroll unrolled: its sheets side by side in one picture, read from the scan")
    q.add_argument("sheets", help="the folder that sheets has written")
    q.add_argument("out", help="a jpg, png or tif file")
    q.add_argument("--wraps", dest="which", type=int, nargs=2, metavar=("W0", "W1"), help="from one wrap to another (default: all)")
    q.add_argument("--z", type=int, nargs=2, metavar=("Z0", "Z1"))
    q.add_argument("--rows", type=int, help="rows of the picture (default: what makes it about as high as wide)")
    q.add_argument("--width", type=int, default=3000, help="its width in pixels, at most (default: 3000)")
    q.add_argument("--scan", help="when the scan is not a published one: path or URL of the level of the zarr volume that the surface prediction was made on")
    q.add_argument("--mesh-scale", type=float, help="multiplies the mesh coordinates (default: what undoes the --mesh-scale of sheets)")
    q.add_argument("--sense", type=int, choices=(-1, 1), help="1: the winding grows clockwise in a slice, -1: the other way (default: as numbered)")
    q = s.add_parser("fibres", help="ask the fibres of the papyrus from every surface to the next: where was a sheet passed over, where was one counted twice? It needs no marks of people")
    q.add_argument("sheets", help="the folder that sheets has written, or one of another program with a tifxyz surface per wrap and the winding at every point (turn.tif); PATH*0.25 when those are in voxels of the whole scan")
    q.add_argument("-o", "--out", default="fibres.png", help="a map of all of it, png or jpg. Next to it, as .json, the places as points for VC3D; and in the folder of every surface between.tif, how many sheets there are to the next one")
    q.add_argument("--wraps", dest="which", type=int, nargs=2, metavar=("W0", "W1"), help="from one wrap to another (default: all)")
    q.add_argument("--z", type=int, nargs=2, metavar=("Z0", "Z1"), help="only these slices of the scan")
    q.add_argument("--scan", help="when the scan is not a published one, or for surfaces of another program: path or URL of the level of the zarr volume, best at 8 to 10 microns")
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
    if sys.platform == "win32" and Path(str(getattr(a, "out", ""))).name.split(".")[0].lower() in DEVICES:
        raise SystemExit(f"{a.out}: on Windows that is the name of a device, and what is written there is lost: give another one")

    if a.do == "surface":
        from .surface import mark, scan_of
        if not a.scan and not a.scroll:
            raise SystemExit("give a scan (--scan PATH_OR_URL) or a published one (--scroll PHercXXXX [--volume ID])")
        print(f"next: axwraps number --surface {mark(a.scan or scan_of(a.scroll, a.volume or ''), a.out, a.z, a.y, a.x, close=a.close, air=a.air)}")
        return
    if a.do == "unroll":
        from .unroll import unroll
        unroll(a.source, a.folder, a.volume or "", a.z, a.quick, a.mesh_scale, a.processes, flat=a.flat, known=a.known or (), joints=a.joints)
        return
    if a.do == "picture":
        from .picture import picture
        picture(a.sheets, a.out, a.scan, a.mesh_scale, a.sense, a.rows, a.width, a.which, a.z)
        return
    if a.do == "fibres":
        from .fibres import fibres
        fibres(a.sheets, a.out, a.scan, a.which, a.z, a.processes)
        return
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
        f, known = _surface(a), None
        if a.known:
            from .known import together
            known = together(a.known)
        w = Wraps.compute(f, _axis(a, f), a.z, a.y, a.x, sense=a.sense, flat=a.flat, processes=a.processes, threshold=a.threshold,
                          directions="" if a.no_directions else a.directions, turns=a.turns, scan=a.scan, known=known, joints=a.joints)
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
        build(Wraps.load(a.wraps), a.out, a.which, a.z, a.angle, a.step, processes=a.processes, offset=a.offset, mesh_scale=a.mesh_scale, turns=a.turns, scan=a.scan)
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
