"""A whole scroll with one command, from the scan to the picture of it unrolled: ``surface``, ``number``, ``sheets`` and ``picture``, one after the other.

Each is run as anybody would write it, and printed first, so that any of them can be done again alone, with other options. What is done is kept: when it is stopped, the same
command goes on from there. With a graphics card the networks are asked too; what does not fit on the card is left out, and said."""
from __future__ import annotations

import json
import re
import shlex
import subprocess
import sys
from pathlib import Path

from .surface import no_card
from .volume import made_of, published_surface

ROOM = 5.5  # GB that the graphics card must have for the networks: both have run with their memory held to 5.3, and faster with 7


def _card() -> float:
    """The memory of the graphics card, in GB; 0 when there is none."""
    import torch
    return torch.cuda.get_device_properties(0).total_memory / 2**30 if torch.cuda.is_available() else 0.0


def run(order) -> int:
    """One command, in a process of its own: when it ends, all the memory it took is free again, on the card too."""
    return subprocess.run([sys.executable, "-m", __package__, *order]).returncode


def steps(source, folder, volume="", z=None, quick=False, scale=None, processes=6, card=0.0, flat=False) -> list:
    """The commands for ``source`` (a scroll of the open data bucket, or one level of a scan): ``(name, arguments, what it leaves)``.
    ``flat``: it is a stack of layers that never goes round. The second network is not asked then: it counts the turns of a scroll."""
    out = lambda name: str(Path(folder) / name)
    published = bool(re.fullmatch(r"PHerc\w+", str(source))) and not Path(source).exists()
    ask = not quick and not flat and card >= ROOM
    here = ask or not published
    of = ["--scroll", str(source), *(["--volume", volume] if volume else [])] if published else []
    scan, span, most = [] if published else ["--scan", str(source)], ["--z", *(str(q) for q in z)] if z else [], ["--processes", str(processes)]
    if scale is None:
        scale = 2 ** made_of(published_surface(source, volume) if published else source)["level"]
    todo = [("surface", ["surface", *(of or scan), *span, "-o", out("surface.zarr")], out("surface.zarr"))] if here else []
    todo.append(("number", ["number", *(["--surface", out("surface.zarr")] if here else of), *span, *(["--flat"] if flat else []), *(["--turns", out("turns.npz"), *scan] if ask else []), *most, "-o", out("wraps.npz")], out("wraps.npz")))
    todo.append(("sheets", ["sheets", out("wraps.npz"), out("sheets"), "--mesh-scale", f"{scale:g}", *(["--turns", out("gaps"), *scan] if ask else []), *most], out("sheets")))
    todo.append(("picture", ["picture", out("sheets"), out("unrolled.jpg"), *scan], out("unrolled.jpg")))
    return todo


def unroll(source, folder, volume="", z=None, quick=False, scale=None, processes=6, log=print, flat=False):
    """Do it, or go on with it, in ``folder``. ``quick``: from the published surface prediction, and without the networks. ``flat``: see ``steps``."""
    folder, card = Path(folder), 0.0 if quick else _card()
    todo = steps(source, folder, volume, z, quick, scale, processes, card, flat)
    options, note = dict(source=str(source), volume=volume, z=list(z) if z else None, steps=[q[0] + (" --turns" if "--turns" in q[1] else "") for q in todo], scale=scale, **({"flat": True} if flat else {})), folder / "unroll.json"
    before = json.loads(note.read_text()) if note.exists() else dict(options=options, done=[])
    if before["options"] != options:
        raise SystemExit(f"{folder} was begun with other options, {before['options']}: go on with those, or give another folder")
    if not quick and card < ROOM:
        log((f"the graphics card has {card:.0f} GB" if card else f"there is {no_card()}") + ": " + ("the published surface prediction is taken as it is" if todo[0][0] == "number" else "to mark the sheets will take days")
            + ", and the winding surface model is not asked")
    folder.mkdir(parents=True, exist_ok=True)
    done = before["done"]
    for k, (name, order, made) in enumerate(todo):
        line = shlex.join(["axwraps", *order])
        if name in done and Path(made).exists():
            log(f"[{k + 1} of {len(todo)}] done before: {line}")
            continue
        log(f"[{k + 1} of {len(todo)}] {line}")
        try:
            code = run(order)
        except KeyboardInterrupt:
            code = "stopped"
        if code:
            raise SystemExit(f"``{name}`` did not end well ({code}). What is done is kept: the same command goes on from there")
        done.append(name)
        note.write_text(json.dumps(dict(options=options, done=done), indent=1))
    log(f"{folder / 'unrolled.jpg'}: {'its layers, one after the other' if flat else 'the scroll unrolled'}\n{folder / 'sheets'}: one surface for every wrap (tifxyz)\n{folder / 'wraps.npz'}: the wrap of every line, for ``draw``, ``check``, ``join`` and ``export``")
