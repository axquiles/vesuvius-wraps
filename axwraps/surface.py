"""Marking the sheets of a scan here, with a network that finds more of them than the published predictions do.

The team publishes a surface prediction for every scroll (m7), and ``number`` takes those as they are. Where sheets are pressed together m7
leaves some of them out, or draws one smooth line between two; and a sheet that is not drawn is a wrap that is not counted. The network of
``sheetnet.py`` follows the sheets one by one, there too. The price is a graphics card, and time.

It looks at cubes of 128 voxels and is less sure near their faces, where it does not see what comes next: of the lines that one cube draws on
its own face, the cube that overlaps it draws 70% too, of those 8 voxels further in 87%, and of those in the middle 92%. So the cubes overlap,
and only the inside of each is kept.

Where the sheets are nearer to each other than some ten voxels it does better when the scan is enlarged: it looks there a second time, at the same
place 1.5 times as large, and what it says then counts. (That the sheets of PHerc. 332 come apart when the scan is enlarged is in the notes of
scrollturns, by Nikhil Gogu.) How near they are is known from the map of their density that the team publishes with the directions of the layers.

What comes out is a zarr array like the published ones (255 on a sheet, 0 elsewhere), with a note of the scan and of the network: from it
``number`` knows which axis, which direction maps and which weights to use.
"""
from __future__ import annotations

import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from . import grain
from .volume import BUCKET, CACHE, FAST, Volume, _http, list_prefixes, made_of, open_volume, published_surface

NETWORK = "atlas-mini-h-3d-ink-prize"
FILES = (("scrollprize/g256_compassrope_qknorm_step_781000", "b84d07080a77ae12a76df6bd3e5a46a6e302b0ae",
          "g256_compass_qknorm_checkpoint_step_781000.pt", "63f87d6217e3fbb5534dd4d941ed2676ab6d5fe00b9dccbca5f682a5c6b1749b"),
         ("Qualzz20/atlas-mini-h-3d-ink-prize", "f0f7b6110ef1d2abfbf8fe7574b21634a9d4a1ac",
          "atlas-mini-h-3DINKOK.safetensors", "68b6cc8916db4efbe9cd510cfa0a3653a4296bba63c6d4129556315606d46966"))
SIDE, MARGIN = 128, 8       # voxels to a side of a cube, and how many are left out at each of its faces
KEPT, ROW = SIDE - 2 * MARGIN, 4  # voxels kept; the scan is read in blocks of ROW x ROW x ROW cubes
SURE, EMPTY = 0.5, 0.02     # a voxel is on a sheet from this probability on; a cube with less papyrus than this is skipped,
AIR = 8.0                   # and in the published scans one whose brightness deviates by less than this: air (1 to 7; papyrus 13 and more in all of them)
CLOSE, ZOOM = 10.0, 1.5     # sheets nearer to each other than this, in voxels, are looked at again, enlarged so many times,
SOME = 0.1                  # in the cubes where at least so much of the papyrus is like that


def _fetch(repository, commit, name, digest, folder) -> Path:
    """One file of Hugging Face, always the same version of it. What was cut off goes on where it was."""
    from urllib3.exceptions import HTTPError
    part, http, h, have, total, fails = folder / f"{name}.part", _http(), hashlib.sha256(), 0, 1, 0
    with open(part, "wb") as out:
        while have < total:
            r = http.request("GET", f"https://huggingface.co/{repository}/resolve/{commit}/{name}", headers={"Range": f"bytes={have}-"}, preload_content=False)
            if r.status != 206:
                raise OSError(f"{repository}/{name}: HTTP {r.status}")
            total = int(r.headers["Content-Range"].rpartition("/")[2])
            try:
                for b in r.stream(1 << 22):
                    out.write(b)
                    h.update(b)
                    have += len(b)
            except HTTPError:
                fails += 1
                if fails > 20:
                    raise
    if h.hexdigest() != digest:
        raise OSError(f"{repository}/{name} is not the file this program was written for")
    return part


def _drop(*files, log=print):
    """What is not needed any more. Windows does not delete a file while something reads it, a virus scanner for example."""
    for f in files:
        try:
            f.unlink()
        except PermissionError:
            log(f"  NOTE: {f} is not needed any more and can be deleted; it is in use now")


def marked(path):
    """Which part of a scan has been marked here, ((z0, z1), (y0, y1), (x0, x1)); None for the predictions of others, which are taken whole."""
    f = next((f for f in (Path(str(path)) / "done.txt", Path(str(path)) / "0" / "done.txt") if path and f.is_file()), None)
    if f is None:
        return None
    c = np.array([q.split("/") for q in f.read_text().split()], int).reshape(-1, 3)
    return [(int(a) * KEPT, (int(b) + 1) * KEPT) for a, b in zip(c.min(0), c.max(0))] if len(c) else None


def no_card() -> str:
    """There is none; or PyTorch came without what it needs to use it, as pip brings it on Windows."""
    import torch
    return "no graphics card" + ("" if torch.version.cuda else " that this PyTorch can use, as it came without CUDA (https://pytorch.org/get-started/locally has the other one)")


def network(folder=CACHE / "networks", log=print):
    """The network with its published weights. They are fetched the first time."""
    import torch
    from safetensors.torch import load, load_file, save_file
    from .sheetnet import SheetNet, states
    f = Path(folder) / f"{NETWORK}.safetensors"
    if not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        log("fetching the network from Hugging Face, this one time: 2.7 GB, of which 0.13 GB are kept")
        base, tuned = (_fetch(*q, f.parent) for q in FILES)
        plain = [np._core.multiarray.scalar, np._core.multiarray._reconstruct, np.ndarray, np.dtype, *(type(np.dtype(t)) for t in ("f4", "f8", "i4", "i8", "u1", "u4", "?"))]
        with torch.serialization.safe_globals(plain):  # numbers of the training logs; nothing in the file is run
            s = states(torch.load(base, map_location="cpu", weights_only=True), load(tuned.read_bytes()))
        save_file({k: v.half().contiguous() for k, v in s.items()}, f)
        _drop(base, tuned, log=log)
    net = SheetNet()
    net.load_state_dict({k: v.float() for k, v in load_file(f).items()})
    return net.eval()


def scan_of(scroll: str, volume: str = "") -> str:
    """URL of the scan that a published surface prediction was made on, at the same level of its pyramid."""
    q = made_of(published_surface(scroll, volume))
    names = [n for n in list_prefixes(f"{scroll}/volumes/{q['scan']}-") if n.endswith(".zarr")]
    if not names:
        raise SystemExit(f"{scroll}: the scan {q['scan']} is not in the bucket")
    return f"{BUCKET}/{min(names, key=lambda n: (not n.endswith(FAST), '-masked' not in n, n))}/{q['level']}"


def scan_for(prediction, scan=None):
    """The scan to look at: the one that is given, or the published one that this surface prediction was made on."""
    q = made_of(str(prediction))
    if scan is None and not q["scan"]:
        raise SystemExit("which scan was this surface prediction made on? (--scan PATH_OR_URL)")
    return scan_of(q["scroll"], q["scan"]) if scan is None else scan


def _apart(maps, lo, card):
    """How far the sheets are from one another at every voxel of the cube that starts at ``lo``, in voxels: from the map of their density, smoothed over 3 of its cells."""
    import torch
    from torch.nn import functional as F
    a, b = np.floor(lo / maps.scale).astype(int) - 2, np.ceil((lo + SIDE) / maps.scale).astype(int) + 2
    x = torch.from_numpy(maps.density[0].box(a, b).astype(np.float32))[None, None]
    x = x.cuda() if card else x
    w = torch.ones(1, 1, 3, 3, 3, device=x.device)
    x = F.conv3d(x, w, padding=1) / F.conv3d((x > 0).float(), w, padding=1).clamp(min=1)
    at = [((float(p) + torch.arange(SIDE, device=x.device) + 0.5) / maps.scale - float(q)) / n * 2 - 1 for p, q, n in zip(lo, a, x.shape[2:])]
    x = F.grid_sample(x, torch.stack(torch.meshgrid(*at, indexing="ij"), -1)[None].flip(-1), align_corners=False)[0, 0]
    return 1 / (x * maps.sheets).clamp(min=1e-3)


def _papyrus(v, air) -> bool:
    """Whether there is papyrus in a cube. What is cut away from a scan is 0, but the air inside of a scroll often is not, and the network, which takes every cube at its own contrast, sees sheets in the noise of one that is nothing but air."""
    v = v[v > 0]
    return len(v) > EMPTY * KEPT**3 and v.std() > air


def mark(scan, out, z=None, y=None, x=None, net=None, log=print, close=CLOSE, directions=None, air=None) -> str:
    """Marks the sheets of ``scan`` (one level of a zarr volume: path, URL or array) between (z0, z1), (y0, y1), (x0, x1) and writes them to the
    group ``out``. Returns the path to give to ``number``. What is done is not done again: it can be stopped and called again, also for more.
    ``close``: see ``CLOSE`` (0: no second look). ``directions``: the ``*.lasagna.json`` of the scan (default: the published one).
    ``air``: see ``AIR``, which is for the published scans; in another one nothing is taken for air unless it is given."""
    import numcodecs
    import torch
    from torch.nn import functional as F
    volume = open_volume(scan) if isinstance(scan, np.ndarray) else Volume(scan, cache=None)
    net, card = net or network(log=log), torch.cuda.is_available()
    if card:
        net = net.cuda().to(memory_format=torch.channels_last_3d)
    else:
        log(f"{no_card()}: this will take days for a scroll")
    maps, about = None, made_of("" if isinstance(scan, np.ndarray) else scan)
    air = (AIR if about["scan"] else 0.0) if air is None else air
    if close:
        directions = grain.published(scan) if directions is None and about["scan"] else directions
        maps = grain.Directions(directions, about["level"]) if directions else None
        maps = maps if maps and maps.density else None
        log(f"sheets less than {close:g} voxels apart are looked at again, enlarged {ZOOM:g} times" if maps else "no map of the density of the sheets for this scan: no second look")
    codec, out, close = numcodecs.Zstd(level=5), Path(out) / "0", float(close) if maps else 0.0
    if (out / "done.txt").exists() and (before := json.loads((out / ".zattrs").read_text()).get("close", close)) != close:
        raise SystemExit(f"{out.parent} was begun with --close {before:g}: go on with the same, or write to another place")
    out.mkdir(parents=True, exist_ok=True)
    (out.parent / ".zgroup").write_text('{"zarr_format": 2}')
    (out / ".zarray").write_text(json.dumps(dict(shape=list(volume.shape), chunks=[KEPT] * 3, dtype="|u1", compressor=codec.get_config(), fill_value=0,
                                                 filters=None, order="C", zarr_format=2, dimension_separator="/")))
    (out / ".zattrs").write_text(json.dumps({**about, "network": NETWORK, "close": close}))
    ranges = [q or (0, n) for q, n in zip((z, y, x), volume.shape)]
    first, last = np.array([a // KEPT for a, _ in ranges]), np.array([-(-min(b, n) // KEPT) for (_, b), n in zip(ranges, volume.shape)])
    f = out / "done.txt"
    done = set(f.read_text().split()) if f.exists() else set()
    name = lambda c: "/".join(str(int(q)) for q in c)

    def read(block):
        cubes = [c for c in np.argwhere(np.ones([ROW] * 3)) + np.array(block) * ROW if (c >= first).all() and (c < last).all() and name(c) not in done]
        if not cubes:
            return []
        lo = np.min(cubes, 0) * KEPT - MARGIN
        v = volume.box(lo, np.max(cubes, 0) * KEPT - MARGIN + SIDE)
        cut = [v[tuple(slice(p, p + SIDE) for p in c * KEPT - MARGIN - lo)] for c in cubes]
        return [(c, q if _papyrus(q[(slice(MARGIN, -MARGIN),) * 3], air) else None) for c, q in zip(cubes, cut)]

    def ask(v):
        with torch.autocast("cuda", dtype=net.precision, enabled=card):
            return getattr(net, "quick", net)(net.prepare(v[:, None]).contiguous(memory_format=torch.channels_last_3d)).float()

    def look(cubes):
        """Where there is a sheet, in some cubes, and how many of them took a second look."""
        v = torch.from_numpy(np.stack([q for _, q in cubes]))
        v, again = (v.cuda() if card else v).float(), 0
        with torch.inference_mode():
            p, there = ask(v), v > 0
            for k, (c, _) in enumerate(cubes if maps else ()):
                near = ((close + 1 - _apart(maps, c * KEPT - MARGIN, card)) / 2).clamp(0, 1)  # from one answer to the other within two voxels
                if ((near >= 0.5) & there[k]).sum() < SOME * there[k].sum():
                    continue
                size = (round(SIDE * ZOOM),) * 3
                large = F.interpolate(v[k][None, None], size=size, mode="trilinear", align_corners=False) * F.interpolate(there[k][None, None].float(), size=size)
                large = ask(large[0])[0]
                p[k] = torch.lerp(p[k], F.interpolate(large[None, None], size=(SIDE,) * 3, mode="trilinear", align_corners=False)[0, 0], near)
                again += 1
        inside = (slice(None), *(slice(MARGIN, -MARGIN),) * 3)
        return ((p > SURE) & there)[inside].cpu().numpy(), again

    def write(c, q):
        g = out / name(c)
        g.parent.mkdir(parents=True, exist_ok=True)
        g.write_bytes(codec.encode(np.ascontiguousarray(q.astype(np.uint8) * 255)))

    blocks = [tuple(b) for b in np.argwhere(np.ones(-(-last // ROW) - first // ROW)) + first // ROW]
    log(f"{len(blocks)} blocks of {ROW * KEPT} voxels")
    t0, n, twice = time.time(), 0, 0
    with ThreadPoolExecutor(3) as reads, ThreadPoolExecutor(4) as writes, open(f, "a") as note:
        waiting = [reads.submit(read, b) for b in blocks[:4]]
        for k in range(len(blocks)):
            cubes = waiting.pop(0).result()
            if k + 4 < len(blocks):
                waiting.append(reads.submit(read, blocks[k + 4]))
            full, busy = [(c, q) for c, q in cubes if q is not None], []
            for i in range(0, len(full), net.together):
                some = full[i:i + net.together]
                seen, again = look(some)
                twice += again
                busy += [writes.submit(write, c, q) for (c, _), q in zip(some, seen)]
            for b in busy:
                b.result()
            note.writelines(name(c) + "\n" for c, _ in cubes)
            note.flush()
            n += len(full)
            if full and (k % 20 == 19 or k == len(blocks) - 1):
                log(f"  block {k + 1} of {len(blocks)}, {n} cubes with papyrus, {twice} of them looked at twice, {time.time() - t0:.0f} s")
    return str(out)
