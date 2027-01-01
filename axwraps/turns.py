"""Counting the sheets with a second network, where they are pressed together.

``number`` goes from every line to the next. Where the sheets are some ten voxels apart neighbours touch, and a touch looks like one sheet that goes on: a turn can be
lost there all the way around the scroll, and nothing further out is numbered right after that. The team's winding surface model (``turnnet.py``) was taught to count:
for every voxel of a cube it says which turn it is on, starting anywhere. It was made for sheets that are further apart, and where they are pressed together it loses turns
as well; but not when the scan is enlarged to twice its size first. (Forrest and Nikhil Gogu, of scrollturns, enlarge it 1.5 times. In PHerc. 332, between the 40th and
the 48th turn, it counts 0.73 of every turn as it is, 0.93 enlarged 1.5 times and 0.98 enlarged twice. Where the sheets have more room it is the other way round:
enlarged, it makes two sheets of one.)

So where the sheets are near to each other it is asked with the scan enlarged twice. It is not asked in the core. The sheets there have come apart into their two layers in many places, and from close by two
layers look like two sheets pressed together: in PHerc. 332 it put two turns too many into the first twenty. What it says is one more kind of relation for ``solve.number``: how many turns lie between two patches that
are in the same cube. Not all cubes are needed. A turn that is lost is lost all the way around and all the way up, and has to be paid for in every cube on its way.

Where the sheets have room turns are lost as well when the numbering starts from a published prediction: in some corners it leaves out one sheet after the other, and nothing in it tells. (The network of ``surface``
finds those sheets.) There the network is asked with the scan as it is. Counted like that it loses its way sooner: in PHerc. 139, going by the best count we have, it is right for three of four patches that are one
turn apart, and for one of two that are four turns apart. But the sheet that is missing is right there, between two lines that are next to each other. So only patches that are near to each other are asked about, and a cube where it puts
lines that are next to each other on one turn is not believed. Nor is a cube where it counts less than ``AGREE`` of the turns that the published map of the density of the sheets has between the same lines, if the scroll has one: the two see the scan
in different ways, and where the sheets are pressed together the network loses turns that the map has. (In PHerc. 332, where it should have been asked with the scan enlarged, half of what it says in such cubes is right, and three quarters in the others.)

With the scan enlarged it is the other way round again: what it does wrong there is to see two sheets in one that has come apart into its layers. So a cube where it counts more than ``MOST`` times the turns that
the map has is not believed either. (That is one cube of eight in PHerc. 800, where a third of what it says in such cubes is right, and one of six in PHerc. 332.) Only with the marks
of ``surface``: the published predictions leave whole sheets out, and there this network is the one that knows.

It is wrong as well, in one cube of ten or so, and then a piece of some centimetres comes out one turn off, with everything around it right. That is why it is not believed
the same in every cube, and why with its relations the surest contacts count for more: such a piece has to be cut out of sheets that go on.
"""
from __future__ import annotations

import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit, prange

from . import solve
from .grain import SHEET
from .surface import CACHE, _drop, _fetch, no_card
from .volume import Volume, open_volume

FILE = ("scrollprize/winding_surface_model_v3", "c465422ef757649cbe3e4c9e0c98316129453e71",
        "winding_surface_model_v3.pt", "f4a8747c12cf499ead3cb25ece58ee812b20f88eb102768046b8b601c720e0d9")
CLOSE, ZOOM = 10.5, 2.0  # where the lines are nearer to each other than CLOSE, in voxels, it is asked with the scan enlarged ZOOM times,
ROOM = 12.0           # and where they are further apart than ROOM, with the scan as it is;
CORE = 24             # but not in so many turns around the axis
EDGE = 4              # patches nearer than EDGE voxels to a face of the cube are left out
FEW, LAYERS = 40, 2   # a cube with fewer patches is skipped; of so many layers of cubes, one is asked
AT_ONCE = 16          # cubes that are read at the same time
WEIGHT, PARTNERS = 0.4, 3
FIRM, FEWEST = 1.3, 10  # contacts that weigh more than FIRM are one sheet: a cube is believed by how many of them it leaves in one, when it has more than FEWEST
SEAM, TIMES = 1.25, 8   # contacts that weigh more than SEAM weigh TIMES as much where the network is heard
SURE = np.array([1, 1, 0.85, 0.75, 0.68, 0.6, 0.52, 0.45], np.float32)  # what a relation counts for, by the turns between the two: the more, the more often it is wrong
NEAR, NEAREST = np.array([1, 1, 0.45, 0.15, 0.05, 0], np.float32), 12   # the same with the scan as it is, and of how many taken at random the nearest are asked about there
AGREE, MOST = 0.85, 1.3  # there it has to count so much of the turns that the map of the density has, in which a sheet is SHEET; and not more than MOST times as many with the scan enlarged


def network(folder=CACHE / "networks", log=print):
    """The network with its published weights. They are fetched the first time."""
    import torch
    from safetensors.torch import load_file, save_file
    from .turnnet import TurnNet, states
    f = Path(folder) / "winding-surface-model-v3.safetensors"
    if not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        log("fetching the winding surface model from Hugging Face, this one time: 1.2 GB")
        got = _fetch(*FILE, f.parent)
        save_file({k: v.float().contiguous() for k, v in states(torch.load(got, map_location="cpu", weights_only=True)).items()}, f)
        _drop(got, log=log)
    net = TurnNet()
    net.load_state_dict(load_file(f))
    return net.eval()


def _usual(d: dict):
    """The usual way from the line of every patch to the next: the sum over its relations, and how many it has."""
    n, u = len(d["K"]), solve.spacing(d)
    return tuple(np.bincount(d["na"], q, n) + np.bincount(d["nb"], q, n) for q in (u, None))


def close(d: dict, limit=CLOSE):
    """Which patches lie where the sheets are pressed together: the usual way from their line to the next is shorter than ``limit``."""
    s, k = _usual(d)
    return (k > 0) & (s < limit * np.maximum(k, 1))


def roomy(d: dict, limit=ROOM):
    """Which patches lie where the sheets have room: the usual way from their line to the next is longer than ``limit``."""
    s, k = _usual(d)
    return (k > 0) & (s > limit * np.maximum(k, 1))


def outside(first, turns=CORE, near=100.0):
    """Which patches are more than ``turns`` turns away from the axis, going by the numbers ``first`` that were found without the network. All of them, when the region does not
    come within ``near`` voxels of the axis."""
    x, y = first.axis(first.centre[:, 0])
    s = first.main & (np.hypot(first.centre[:, 1] - y, first.centre[:, 2] - x) < near)
    return first.wrap >= np.percentile(first.wrap[s], 5) + turns if s.sum() > 50 else np.ones(len(s), bool)


def cubes(centre, some, side, step, layers=LAYERS):
    """The cubes to ask, and which patches are in each: those where at least half of the patches are of ``some``, in one of ``layers`` layers."""
    lo, hi = np.maximum(np.floor(centre.min(0)).astype(int) - 16, 0), np.ceil(centre.max(0)).astype(int) + 16
    grid = [np.arange(a, max(b - side, a) + step, step) for a, b in zip(lo, hi)]
    grid[0] = grid[0][min(layers // 2, len(grid[0]) - 1)::layers]
    order = np.argsort(centre[:, 0], kind="stable")
    height = centre[order, 0]
    for z in grid[0]:
        w = order[slice(*np.searchsorted(height, (z + EDGE, z + side - EDGE)))]
        c = (centre[w, 1:] - (grid[1][0], grid[2][0]))
        # steps are shorter than a cube: a patch can be in two of them to each side
        k = np.floor((c - side + EDGE) / step).astype(int) + 1
        k = np.concatenate([k + q for q in ((0, 0), (0, 1), (1, 0), (1, 1))])
        who, c = np.tile(w, 4), np.tile(c, (4, 1))
        s = ((k >= 0) & (k * step + EDGE <= c)).all(1)
        k, who = k[s], who[s]
        o = np.lexsort((k[:, 1], k[:, 0]))
        k, who = k[o], who[o]
        for q in np.split(np.arange(len(o)), np.flatnonzero(np.diff(k, axis=0).any(1)) + 1):
            if len(q) >= FEW and some[who[q]].mean() >= 0.5:
                yield np.array([z, *(k[q[0]] * step + (grid[1][0], grid[2][0]))]), who[q]


def look(net, volume, corners, zoom, log=print):
    """The counts of the network for the cubes that start at ``corners``, one after the other, enlarged ``zoom`` times: ``[1, 1, side / 2, side / 2, side / 2]`` each."""
    import torch
    from torch.nn import functional as F
    card, side = torch.cuda.is_available(), round(net.side / zoom)
    if card and any(not p.is_cuda for p in net.parameters()):
        net.cuda().to(memory_format=torch.channels_last_3d)
    elif not card and len(corners):
        log(f"{no_card()}: this will take days")
    with ThreadPoolExecutor(AT_ONCE) as reads:
        waiting = [reads.submit(volume.box, q, q + side) for q in corners[:2 * AT_ONCE]]
        for i in range(len(corners)):
            x = torch.from_numpy(waiting.pop(0).result())
            if i + 2 * AT_ONCE < len(corners):
                waiting.append(reads.submit(volume.box, corners[i + 2 * AT_ONCE], corners[i + 2 * AT_ONCE] + side))
            x = (x.cuda() if card else x)[None, None].float()
            if zoom != 1:
                there = F.interpolate((x > 0).float(), size=(net.side,) * 3)
                x = F.interpolate(x, size=(net.side,) * 3, mode="trilinear", align_corners=False) * there
            with torch.inference_mode(), torch.autocast("cuda", dtype=net.precision, enabled=card):
                turn, _ = getattr(net, "quick", net)(x.contiguous(memory_format=torch.channels_last_3d))
            yield turn


def ask(d: dict, scan, file=None, some=None, layers=LAYERS, net=None, log=print) -> dict:
    """What the network says of the patches of ``d`` in the cubes of ``cubes``: ``cube``, ``patch`` and ``turn``, one after the other. ``scan``: the level of the scan
    (path, URL or array) that the patches are measured in. ``some``: which patches to ask about (default: ``close``), with the scan enlarged ``ZOOM`` times; or a dictionary, with
    other patches for every enlargement. With a ``file`` the answers are kept there, and what is in it is not asked again: it is for these patches only."""
    import torch
    from torch.nn import functional as F
    from .turnnet import TurnNet
    volume = open_volume(scan) if isinstance(scan, np.ndarray) else Volume(scan, cache=None)
    some = close(d) if some is None else some
    some, centre, full = some if isinstance(some, dict) else {ZOOM: some}, d["centre"].astype(np.float32), (net or TurnNet).side
    got, about = {k: [] for k in ("origin", "zoom", "cube", "patch", "turn")}, np.array([len(d["K"]), zlib.crc32(np.ascontiguousarray(d["K"]))])
    if file and Path(file).exists():
        with np.load(file) as z:
            if "about" not in z or (z["about"] != about).any():
                raise SystemExit(f"{file} has the answers for another region, or for another surface prediction: give the name of a new file")
            got = {k: [z[k]] if k in z else [np.full(len(z["origin"]), ZOOM, np.float32)] for k in got}
    names = lambda r: [(float(q), *p) for q, p in zip(r["zoom"], r["origin"].tolist())]
    before = set(names({k: q[0] for k, q in got.items()})) if got["origin"] else set()
    n, these = sum(len(q) for q in got["origin"]), set()

    def keep():
        r = {k: np.concatenate(q) if q else np.zeros((0, 3)[:2 if k == "origin" else 1], np.float32 if k in ("zoom", "turn") else np.int32) for k, q in got.items()}
        if file:
            part = Path(file).with_suffix(".part.npz")
            np.savez(part, about=about, **r)
            part.replace(file)
        return r
    for zoom, which in some.items():
        side = round(full / zoom)
        todo = [(tuple(q.tolist()), q, who) for q, who in cubes(centre, which, side, side - 3 * EDGE, layers)]
        old = sum((zoom, *k) in before for k, _, _ in todo)
        these |= {(zoom, *k) for k, _, _ in todo}
        todo = [q[1:] for q in todo if (zoom, *q[0]) not in before]
        log(f"the winding surface model is asked about {len(todo)} cubes of {side} voxels" + (f", enlarged {zoom:g} times" if zoom != 1 else "") + (f" ({old} were done before)" if old else ""))
        if not todo:
            continue
        net, t0 = net or network(log=log), time.time()
        for i, ((lo, who), turn) in enumerate(zip(todo, look(net, volume, [q for q, _ in todo], zoom, log))):
            at = torch.from_numpy((centre[who] - lo + 0.5) / side * 2 - 1).float().to(turn.device).flip(-1)[None, None, None]
            t = F.grid_sample(turn.float(), at, align_corners=False)[0, 0, 0, 0].cpu().numpy()
            for k, q in zip(got, (lo[None], np.full(1, zoom), np.full(len(who), n), who, t)):
                got[k].append(q.astype(np.float32 if k in ("zoom", "turn") else np.int32))
            n += 1
            if i % 500 == 499 or i == len(todo) - 1:
                keep()
                log(f"  {i + 1} of {len(todo)} cubes, {time.time() - t0:.0f} s")
    r = keep()
    s = np.array([q in these for q in names(r)], bool)  # the file can have more, from another time
    a, new = s[r["cube"]], np.cumsum(s) - 1
    return dict(origin=r["origin"][s], zoom=r["zoom"][s], cube=new[r["cube"][a]].astype(np.int32), patch=r["patch"][a], turn=r["turn"][a])


@njit(parallel=True, cache=True)
def _partners(start, patch, turn, x, many, tries):
    """For every answer, ``many`` others of the same cube: the nearest of some taken at random (``tries``, by cube), where a turn in between counts as 16 voxels more."""
    out = np.full((len(patch), many), -1, np.int32)
    for c in prange(len(start) - 1):
        a, b = start[c], start[c + 1]
        r = np.uint64(c * 7919 + 2)
        for e in range(a, b):
            far = np.full(many, 1e9)
            for _ in range(tries[c]):
                r ^= r << np.uint64(13)
                r ^= r >> np.uint64(7)
                r ^= r << np.uint64(17)
                s = a + int(r % np.uint64(b - a))
                if s == e:
                    continue
                f = np.sqrt(((x[patch[s]] - x[patch[e]]) ** 2).sum()) + 16 * abs(turn[s] - turn[e])
                for k in range(many):
                    if out[e, k] == s:
                        break
                    if f < far[k]:
                        for m in range(many - 1, k, -1):
                            out[e, m], far[m] = out[e, m - 1], far[m - 1]
                        out[e, k], far[k] = s, f
                        break
    return out


def relations(d: dict, said: dict, weight=WEIGHT, many=PARTNERS, most=MOST, log=print):
    """What the network said, as relations for ``solve.number``: ``i, j, n[j] - n[i], weight``.

    Between every patch and ``many`` others of its cube, taken at random: it is over several turns that a lost one shows. In the cubes where the scan was not enlarged, the
    nearest of ``NEAREST``. The last ones are the surest contacts, ``TIMES - 1`` times again. ``most``: see ``MOST``."""
    cube, patch, turn = said["cube"], said["patch"], said["turn"].astype(np.float32)
    n = cube.max(initial=-1) + 1
    plain = np.asarray(said["zoom"]) == 1 if "zoom" in said else np.zeros(n, bool)  # the cubes where the scan was not enlarged
    # which way it counts in every cube: the lines next to each other in it, whose order is known, say so. And how far it is believed there: what surely is one sheet has to be
    # on one turn, and where it puts many lines that are next to each other two turns apart it is lost; or, in the scan as it is, on one turn, or where it counts less than the
    # map of the density of the sheets, or, in the scan enlarged, many more
    where = np.full(len(d["K"]), np.nan, np.float32)
    up, whole_sheets, skipped, merged, agrees, dense = np.zeros(n), np.full(n, 0.9, np.float32), np.zeros(n, np.float32), np.zeros(n, np.float32), np.ones(n, bool), d.get("turns")
    seams = solve.seams(d)
    firm = np.flatnonzero(seams > FIRM)
    firm = firm[np.argsort(d["ca"][firm], kind="stable")]
    touch = np.searchsorted(d["ca"][firm], np.arange(len(d["K"]) + 1))
    order = np.argsort(cube, kind="stable")
    cube, patch, turn = cube[order], patch[order], turn[order]
    start = np.searchsorted(cube, np.arange(n + 1))
    pairs = np.argsort(d["na"], kind="stable")
    first = np.searchsorted(d["na"][pairs], np.arange(len(d["K"]) + 1))
    for c in range(n):
        s = slice(start[c], start[c + 1])
        where[patch[s]] = turn[s]
        e = np.concatenate([pairs[first[p]:first[p + 1]] for p in patch[s]] or [np.zeros(0, int)])
        q = (where[d["nb"][e]] - where[d["na"][e]]) * d["side"][e]
        if dense is not None:
            k = np.isfinite(q) & (dense[e] >= 0)
            says, has = abs(q[k].sum()), dense[e][k].sum() / SHEET
            agrees[c] = k.sum() < 3 * FEWEST or (says >= AGREE * has if plain[c] else says <= most * has)
        q = q[np.isfinite(q)]
        up[c] = q.sum()
        q = q * np.sign(up[c])
        skipped[c], merged[c] = (np.mean(q > 1.5), np.mean(q < 0.5)) if len(q) else (1, 1)
        e = np.concatenate([firm[touch[p]:touch[p + 1]] for p in patch[s]] or [np.zeros(0, int)])
        q = np.abs(where[d["cb"][e]] - where[d["ca"][e]])
        q = q[np.isfinite(q)]
        if len(q) > FEWEST:
            whole_sheets[c] = np.mean(q < 0.5)
        where[patch[s]] = np.nan
    turn = turn * np.sign(up)[cube]
    whole = np.round(turn)
    s = np.abs(turn - whole) < 0.3
    cube, patch, whole = cube[s], patch[s], whole[s].astype(np.int32)
    other = _partners(np.searchsorted(cube, np.arange(n + 1)), patch, whole, d["centre"].astype(np.float32), many, np.where(plain, NEAREST, many))
    e, k = np.nonzero(other >= 0)
    f = other[e, k]
    i, j, t = patch[e], patch[f], whole[f] - whole[e]
    s = (i != j) & (np.abs(d["angle"][i] - d["angle"][j]) < np.pi)  # across the half line where the numbers jump nothing is said
    trust = agrees * (up != 0) * np.clip((whole_sheets - 0.75) / 0.2, 0, 1) * np.clip((0.3 - skipped) / 0.2, 0.2, 1.3) * np.where(plain, np.clip((0.2 - merged) / 0.1, 0, 1), 1)
    w = weight * trust[cube[e]] * np.where(plain[cube[e]], NEAR[np.minimum(np.abs(t), len(NEAR) - 1)], SURE[np.minimum(np.abs(t), len(SURE) - 1)])
    s &= w > 0
    log(f"  {n} cubes, {s.sum()} relations between patches that are {np.median(np.abs(t[s])) if s.any() else 0:.0f} turns apart (the middle one); it counts inwards in {np.mean(up < 0) if n else 0:.0%} of the cubes"
        + (f"; in {(~agrees).sum()} it does not agree with the map of the density of the sheets, and is not believed" if not agrees.all() else ""))
    a, b = d["ca"], d["cb"]
    f = (seams > SEAM) & (np.abs(d["angle"][a] - d["angle"][b]) < np.pi)
    return (np.concatenate([i[s], a[f]]).astype(np.int32), np.concatenate([j[s], b[f]]).astype(np.int32),
            np.concatenate([t[s], np.zeros(f.sum())]).astype(np.float32), np.concatenate([w[s], seams[f] * (TIMES - 1)]).astype(np.float32))
