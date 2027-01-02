"""From one turn of the scroll to the next there is a back, and then a face. Where there is not, it is no other turn.

A sheet of papyrus is two layers of strips glued across each other. In the written face the fibres run along the wrap, in the back they stand up. So on the way outwards, from the face of
one turn to the face of the next, they have to stand up somewhere and lie down again. In two kinds of places they do not, and ``number``, which sees one line behind another, counts a turn that is none:

* where the scroll was glued. It is made of sheets some 17 cm long, and where one ends the next lies on it for a centimetre. There the upper one is all face: no fibre stands up between its face and
  that of the sheet below. (The idea is Axel's, the author of this program: as if every sheet had been made with a face a centimetre longer than its back, and stuck to the next one by that rim.)
* where a sheet has come apart into its two layers. The line further out runs along the back of the sheet, and has no face.

Far from the core that is a small part of a turn, and everything around it says so. In the core both together can go all the way round, and every number further in, or further out, is one off: in PHerc. 332
the twelfth turn was counted twice, by this program and by others.

``look`` asks the scan, behind every patch of a line and at every depth, which way the fibres run: how much the brightness changes along the wrap, and how much up and down. One patch says little. But a rim is
straight, and as high as the scroll. So the scroll is laid out as one strip, and what is seen is averaged over tall and narrow pieces of it (``Strip``); and a back is missing where much less of it is seen than in the
same sheet to both sides: where fibres cannot be seen at all, nothing is said. ``apart`` then takes back what was said of those places: that two lines beside each other there are a turn apart. It does not say that they are
one turn. That is tempting, and worse: where it is wrong a turn is lost. Everything else has to say it, and ``number`` solves it again. In the twelve innermost turns of PHerc. 332, of every 100 points on fibres that
people followed 93 had a wrong number before, and 4 have one now.

It is only asked where it can matter and where it can be seen: in turns shorter than 45 mm, of a region 25 mm high or higher. And where it is true of more than four fifths of a turn it is taken to be true of all of
it: what is left would hold the false turn in its place.

A joint takes up less than a tenth of a sheet. Where in most turns more than a quarter has no back or no face, it is not joints that are found: there the fibres are not seen well enough, and nothing is changed. So it
is in the core of PHerc. Paris 4.

How long the sheets are, and where the joints of five scrolls lie, AndreasHad has listed from the fibres that the Vesuvius Challenge team followed (https://huggingface.co/datasets/andreashad/kollema-windings,
JOINTS.md). The list was used to check this, not by it."""
from __future__ import annotations

import re
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as nd

from .known import along
from .region import angle_of
from .surface import no_card
from .volume import Volume, open_volume

TURN = 2 * np.pi
DEPTHS = np.arange(-4, 21)     # voxels: from a little inside of the line to the next sheet
SIDE, REACH = 128, 46          # voxels: the scan is looked at in cubes, and so far around each
BLOCK, READS = (2, 2, 8), 8    # so many cubes are read from it in one go, because what is around them overlaps, and so many times at once
GRID = np.arange(-14, 15, 4)   # a patch is looked at in 8 x 8 points
FINE, COARSE = 1.0, 6.0        # voxels: what is thinner or thicker than a fibre does not count
CELL = 0.5                     # mm: a cell of the strip,
WIDE, TALL = 1.5, 12.0         # the bell over which what is seen is averaged, along the wrap and upwards (one sigma),
BESIDE = 20.0                  # and so far to both sides it is compared
NEAREST, FURTHEST = 6, 15      # voxels: the back is looked for from behind the face to the next sheet, but not nearer nor further than this
HALF, SEEN = 0.5, 0.05         # a back is missing where less than half of the usual one is seen, and a face as well (half: then the edge of a rim stays where it is, in spite of the bell); and only where the usual one is more than this.
#                                And where there is less than half as much papyrus behind a line as at the line, less is seen of its fibres, too
MOST = 0.8                     # and where more than this part of a whole turn is like that, the rest of it is, too: then there is one line too many all the way round
UNSEEN = 0.25                  # and where in most turns more than this part is like that, it is the fibres that cannot be seen: then nothing is said at all
HIGH = 25.0                    # mm: and only in a region that is as high as this. In a lower one a gap between two fibres looks like a rim
LONG = 45.0                    # mm: only turns that are shorter than this are asked. A joint is 10 to 14 mm wide: in a longer turn it is a small part, and what is around it says so
MICRONS = 9.0                  # of a voxel, when the scan does not say it
PAIRS = ("na", "nb", "side", "rays", "dist", "turns")  # what is known of two lines beside each other


def microns(scan) -> float:
    """The size of a voxel, from the name of a published scan."""
    m = re.search(r"-([\d.]+)um-[^/]*?(?:/(\d))?$", str(scan).replace("\\", "/").rstrip("/"))
    return float(m[1]) * 2 ** int(m[2] or 0) if m else MICRONS


def high(w, um=MICRONS) -> float:
    """From the lowest patch that has a number to the highest, in mm."""
    return np.ptp(w.centre[w.main, 0]) * um / 1000


def core(w, um=MICRONS):
    """The number, of those that grow evenly around the axis, from which on a turn is not shorter than ``LONG``; None when the region has no turn that is, or is lower than ``HIGH``."""
    if high(w, um) < HIGH:
        return None
    far, n = along(w), np.arange(w.wrap[w.main].min(), w.wrap[w.main].max() + 1, 0.25)
    short = (far(n + 0.5) - far(n - 0.5)) * um / 1000 < LONG
    short[:2] = short[2]  # nothing is further in than the first half turn, so it is not measured whole
    return None if not short[0] else n[-1] + 1 if short.all() else n[short.argmin()]


def _bell(sigma, card):
    import torch
    r = int(3 * sigma + 0.5)
    k = torch.exp(-torch.arange(-r, r + 1, device=card, dtype=torch.float32) ** 2 / (2 * sigma * sigma))
    return k / k.sum()


def _smooth(x, k):
    from torch.nn import functional as F
    r = len(k) // 2
    for d in range(3):
        size, pad = [1, 1, 1, 1, 1], [0] * 6
        size[2 + d], pad[2 * (2 - d)], pad[2 * (2 - d) + 1] = len(k), r, r
        x = F.conv3d(F.pad(x, pad, mode="replicate"), k.reshape(size))
    return x


def _behind(cube, centre, normal, depths, grid):
    """Of every patch (its centre in voxels of the cube, and the way out) and at every depth: from -1 (all fibres stand up) to 1 (all run along the wrap), and the brightness. ``cube``: the differences in z, y and x, and the scan."""
    import torch
    from torch.nn import functional as F
    n = normal / normal.norm(dim=1, keepdim=True).clamp(min=1e-6)
    up = -n[:, :1] * n
    up[:, 0] += 1
    up = up / up.norm(dim=1, keepdim=True).clamp(min=1e-3)
    on = torch.linalg.cross(up, n)
    s, t = (q.reshape(-1) for q in torch.meshgrid(grid, grid, indexing="ij"))
    p = centre[:, None] + s[None, :, None] * up[:, None] + t[None, :, None] * on[:, None]
    p = p[:, None] + depths[None, :, None, None] * n[:, None, None]
    size = torch.tensor(cube.shape[2:], device=cube.device, dtype=torch.float32)
    at = ((p + 0.5) / size * 2 - 1).flip(-1).reshape(1, len(n), -1, 1, 3)
    v = F.grid_sample(cube, at, mode="bilinear", padding_mode="border", align_corners=False)[0, :, :, :, 0].reshape(4, len(n), len(depths), -1)
    lie, stand = (((v[:3] * q.T[:, :, None, None]).sum(0) ** 2).mean(-1) for q in (up, on))  # the brightness changes upwards across fibres that lie, and along the wrap across those that stand
    return (lie - stand) / (lie + stand + 1e-6), v[3].mean(-1)


def _cubes(volume, block, parts):
    """For each of the ``parts`` (patches of one cube, in the order of their ``block``): itself, the first voxel of its cube with what is around it, and the scan there."""
    first = np.array([block[g[0]] for g in parts])
    groups = np.split(np.arange(len(parts)), np.flatnonzero(np.diff(first // BLOCK, axis=0).any(1)) + 1)

    def fetch(k):
        lo = first[k].min(0) * SIDE - REACH
        v = volume.box(lo, (first[k].max(0) + 1) * SIDE + REACH)
        return [(parts[i], first[i] * SIDE - REACH, v[tuple(slice(a, a + SIDE + 2 * REACH) for a in first[i] * SIDE - REACH - lo)]) for i in k]
    with ThreadPoolExecutor(READS) as reads:
        waiting, n = [reads.submit(fetch, k) for k in groups[:READS + 2]], READS + 2
        while waiting:
            yield from waiting.pop(0).result()
            if n < len(groups):
                waiting.append(reads.submit(fetch, groups[n]))
                n += 1


def look(w, scan, file=None, um=MICRONS, log=print, at_once=4096) -> dict:
    """What is seen behind every patch of the core: ``patch`` (which one), ``wave`` (at each of ``DEPTHS``, from -127, fibres that stand up, to 127, fibres along the wrap) and ``light``. ``scan``: the level of it that the
    patches are measured in (path, URL or array). With a ``file`` it is kept there, patch by patch: what is in it is not asked again, also when the numbers are others by now, and what was stopped goes on."""
    import torch
    last = core(w, um)
    patch = np.flatnonzero((w.size > 0) & w.main & (w.wrap + w.sense * angle_of(w.centre, w.axis) / TURN < last + 1)) if last is not None else np.zeros(0, int)  # one turn more, to compare with
    about = np.array([len(w.K), zlib.crc32(np.ascontiguousarray(w.K))])
    seen, had = dict(patch=patch, wave=np.zeros((len(patch), len(DEPTHS)), np.int8), light=np.zeros((len(patch), len(DEPTHS)), np.uint8)), np.zeros(len(patch), bool)
    before = {k: v[:0] for k, v in seen.items()}
    if file and Path(file).exists():
        with np.load(file) as z:
            if "about" not in z or (z["about"][:2] != about).any():
                raise SystemExit(f"{file} has what was seen in another region, or behind other lines: give the name of a new file")
            before, done = {k: z[k] for k in seen}, z["done"] if "done" in z else None
        if done is not None:  # 1.4.0 wrote down all of them, and how many cubes had been looked at
            cube = np.unique(np.floor(w.centre[before["patch"]] / SIDE), axis=0, return_inverse=True)[1].ravel()
            before = {k: v[cube < done] for k, v in before.items()}
        had = np.isin(patch, before["patch"])
        i = np.searchsorted(before["patch"], patch[had])
        seen["wave"][had], seen["light"][had] = before["wave"][i], before["light"][i]
    block, new = np.floor(w.centre[patch] / SIDE).astype(np.int64), np.flatnonzero(~had)
    order = new[np.lexsort((*block[new].T[::-1], *(block[new] // BLOCK).T[::-1]))]
    todo = np.split(order, np.flatnonzero(np.diff(block[order], axis=0).any(1)) + 1) if len(new) else []

    def keep():
        if file:
            others = ~np.isin(before["patch"], patch)  # what was seen behind patches that are not asked now stays
            r = {k: np.concatenate([before[k][others], v[had]]) for k, v in seen.items()}
            up = np.argsort(r["patch"])
            part = Path(file).with_suffix(".part.npz")
            np.savez(part, about=about, **{k: v[up] for k, v in r.items()})
            part.replace(file)
        return seen
    if len(patch):
        log(f"the fibres behind {len(new)} patches are looked at, in {len(todo)} cubes of {SIDE} voxels" + (f" ({had.sum()} patches were seen before)" if had.any() else ""))
    if not todo:
        return keep()
    card = "cuda" if torch.cuda.is_available() else "cpu"
    if card == "cpu" and len(todo) > 100:
        log(f"{no_card()}: this will take hours")
    volume = open_volume(scan) if isinstance(scan, np.ndarray) else Volume(scan, cache=None)
    fine, coarse, depths, grid = _bell(FINE, card), _bell(COARSE, card), *(torch.from_numpy(q.astype(np.float32)).to(card) for q in (DEPTHS, GRID))

    t0 = said = kept = time.time()
    with torch.inference_mode():
        for i, (g, lo, v) in enumerate(_cubes(volume, block, todo), 1):
            x = torch.from_numpy(np.ascontiguousarray(v)).to(card).float()[None, None]
            x, q = _smooth(x, fine), _smooth(x, coarse)
            q = (x - q)[0, 0]
            cube = torch.zeros((1, 4, *q.shape), device=card)
            cube[0, 0, 1:-1], cube[0, 1, :, 1:-1], cube[0, 2, :, :, 1:-1], cube[0, 3] = q[2:] - q[:-2], q[:, 2:] - q[:, :-2], q[:, :, 2:] - q[:, :, :-2], x[0, 0]
            for e in np.split(g, range(at_once, len(g), at_once)):
                c, m = (torch.from_numpy(a.astype(np.float32)).to(card) for a in (w.centre[patch[e]] - lo, w.normal[patch[e]]))
                a, b = _behind(cube, c, m, depths, grid)
                seen["wave"][e], seen["light"][e] = (127 * a).round().to(torch.int8).cpu().numpy(), b.round().clamp(0, 255).to(torch.uint8).cpu().numpy()
            had[g] = True
            if time.time() - said > 60:
                said = time.time()
                log(f"  {i} of {len(todo)} cubes, {said - t0:.0f} s")
            if time.time() - kept > 600:
                keep()
                kept = time.time()
    return keep()


class Strip:
    """The scroll laid out as one strip, from its core on; its height is the height of the scroll. What is seen behind every patch goes to the cell where the patch lies."""

    def __init__(self, w, seen, inner, gap, um=MICRONS):
        """``inner``, ``gap``: patches with a line one turn further out, and how many voxels away that is."""
        self.mm, self.far = um / 1000, along(w)
        k = seen["patch"]
        ok = w.main[k]
        k, wave, light = k[ok], seen["wave"][ok], seen["light"][ok]
        self.n = w.wrap + w.sense * angle_of(w.centre, w.axis) / TURN  # grows evenly around the axis
        x, z = self.far(self.n[k]) * self.mm, w.centre[k, 0] * self.mm
        self.x0, self.z0 = x.min(), z.min()
        self.shape = int((z.max() - self.z0) / CELL) + 1, int((x.max() - self.x0) / CELL) + 1
        size, at = self.shape[0] * self.shape[1], lambda z, x: ((z - self.z0) / CELL).astype(np.int64) * self.shape[1] + ((x - self.x0) / CELL).astype(np.int64)
        bell = lambda q: nd.gaussian_filter(q.reshape(self.shape), (TALL / CELL, WIDE / CELL), mode="constant")
        cell, line = at(z, x), np.abs(DEPTHS) <= 1
        dark = 0.43 * np.median(light[:, line])  # air, and what is as dark as air, has no fibres
        sheet = bell(np.bincount(cell, np.clip(light[:, line].mean(1) - dark, 0, None), size))  # how much papyrus there is at the line
        much = np.clip(light.astype(np.float32) - dark, 0, None)                                # and behind it
        waves = np.stack([bell(np.bincount(cell, wave[:, d] / 127 * much[:, d], size)) / np.maximum(np.maximum(bell(np.bincount(cell, much[:, d], size)), HALF * sheet), 1e-6) for d in range(len(DEPTHS))])
        inside = self._inside(self.n[inner], w.centre[inner, 0])
        c = at(w.centre[inner[inside], 0] * self.mm, self.far(self.n[inner[inside]]) * self.mm)
        many = bell(np.bincount(c, minlength=size).astype(float))
        gap = np.where(many > 1e-3, bell(np.bincount(c, gap[inside], size)) / np.maximum(many, 1e-9), DEPTHS[-1])
        self.known = sheet > 0.05 * np.median(sheet[sheet > 0.01 * sheet.max()])
        d = DEPTHS[:, None, None]
        self.back = np.where((d >= 2) & (d <= np.clip(gap, NEAREST, FURTHEST)), waves, 9).min(0)  # the most that fibres stand up between this line and the next
        self.face = np.where(np.abs(d) <= 3, waves, -9).max(0)                                    # the most that they run along the wrap at the line
        n = 2 * int(BESIDE / CELL) + 1
        usual = nd.percentile_filter(np.where(self.known, self.back, 0), 25, size=(1, n), mode="nearest")
        faces = nd.percentile_filter(np.where(self.known, self.face, 0), 75, size=(1, n), mode="nearest")
        self.no_back = self.known & (usual < -SEEN) & (self.back > HALF * usual)
        self.no_face = self.known & (faces > 2 * SEEN) & (self.face < HALF * faces)
        self.n0, last = self.n[k].min(), self.n[k].max()          # the same, by the number instead of the length: a column for every hundredth of a turn
        n = self.n0 + np.arange(int((last - self.n0) * 100) + 1) / 100
        at = lambda what, n: what[:, np.clip(((self.far(n) * self.mm - self.x0) / CELL).astype(int), 0, self.shape[1] - 1)] & (n <= last)
        none = at(self.no_back, n) | at(self.no_face, n + 1)      # between the sheet that is here and the next one further out there is no whole turn
        part = np.cumsum(np.pad(none, ((0, 0), (1, 100))), 1)     # how much of the turn that begins here is like that
        ring = np.pad((part[:, 100:] - part[:, :-100])[:, :len(n)] > 100 * MOST, ((0, 0), (99, 0)))
        part = np.cumsum(np.pad(ring, ((0, 0), (1, 0))), 1)
        self.none = none | (part[:, 100:] - part[:, :-100] > 0)

    def _inside(self, n, z):
        i, j = ((z * self.mm - self.z0) / CELL).astype(int), ((self.far(n) * self.mm - self.x0) / CELL).astype(int)
        return (i >= 0) & (i < self.shape[0]) & (j >= 0) & (j < self.shape[1])

    def same(self, n, z):
        """Whether from the sheet that passes the number ``n`` at the height ``z`` to the next one further out it is no whole turn."""
        s, r = self._inside(n, z), np.zeros(len(n), bool)
        r[s] = self.none[((z[s] * self.mm - self.z0) / CELL).astype(int), np.clip((n[s] - self.n0) * 100, 0, self.none.shape[1] - 1).astype(int)]
        return r


def apart(w, d: dict, seen: dict, um=MICRONS, log=print):
    """The relations ``d`` of a region that has been numbered, without those of the core that say of two lines beside each other that they are a turn apart where the fibres say that they are not; None when there are none of them."""
    last = core(w, um)
    if last is None or not len(seen["patch"]):
        log(f"  this region is {high(w, um):.0f} mm high. Where a scroll was glued can be told from {HIGH:.0f} mm on: nothing is changed" if high(w, um) < HIGH else f"  no turn of this region is shorter than {LONG:.0f} mm: there is nothing to ask")
        return None
    a, b = (np.where(d["side"] > 0, *q) for q in ((d["na"], d["nb"]), (d["nb"], d["na"])))  # further in, further out
    turn = d["angle"][b] - d["angle"][a]
    jump = np.where(turn < -np.pi, 1, np.where(turn > np.pi, -1, 0)) * w.sense
    next_ = w.main[a] & w.main[b] & (w.wrap[b].astype(int) - w.wrap[a] - jump == 1)
    strip = Strip(w, seen, a[next_], d["dist"][next_], um)
    near = next_ & (strip.n[a] < last)
    out = np.zeros(len(a), bool)
    out[near] = strip.same(strip.n[a[near]], w.centre[a[near], 0])
    n = np.floor(strip.n[a[near]])
    many = near.any() and np.median(nd.mean(out[near], n, np.unique(n))) > UNSEEN
    log(f"  the {max(int(np.ceil(last - w.wrap[w.main].min())), 1)} innermost turns are shorter than {LONG:.0f} mm; of every 100 places in them where a line has another behind it there are {100 * out.sum() / max(near.sum(), 1):.1f} with no back or no face in between"
        + (". So many joints there cannot be: the fibres are not seen well enough there, and nothing is changed" if many else ": they are not counted as a turn"))
    return {k: v[~out] if k in PAIRS else v for k, v in d.items()} if out.any() and not many else None
