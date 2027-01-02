import json
import os
import subprocess
import sys
from types import SimpleNamespace

import cv2
import numpy as np
import pytest
import tifffile
import torch
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import linprog
from scipy.sparse import bmat, csr_matrix, identity
from scipy.spatial import cKDTree
from synthetic import crushed, directions, glued, spiral, stack, to_zarr

from axwraps import Axis, Wraps, cli, export, frame, gaps, grain, joints, known, levels, passes, patches, sheets, solve, surface, tifxyz, turns, unroll, volume
from axwraps.axis import _Core, bends, estimate, through
from axwraps.check import check
from axwraps.join import join
from axwraps.other import surfaces
from axwraps.picture import picture
from axwraps.region import angle_of, orient, relations
from axwraps.sheets import build
from axwraps.solve_cpu import _relations_of
from axwraps.surface import NETWORK, mark
from axwraps.volume import ArrayVolume, made_of, open_volume

quiet = lambda *_: None


class Bright(torch.nn.Module):
    """Stands in for the network that marks the sheets: a voxel is on one when it is bright."""
    together, precision = 3, torch.bfloat16

    def prepare(self, x):
        return x / 255

    def forward(self, x):
        return (x[:, 0] > 0.6).float()


@pytest.fixture(scope="module", params=[1, -1])
def solved(request):
    vol, axis, truth = spiral(sense=request.param)
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    return request.param, vol, axis, truth, w


def right(w, truth, s):
    d = w.wrap[s] - truth(w.centre[s])
    return (d == np.bincount(d - d.min()).argmax() + d.min()).mean()


def test_direction_is_measured(solved):
    assert solved[4].sense == solved[0]


def test_rounding_costs_nothing():
    r = np.random.default_rng(0)
    i, j, lo = r.integers(0, 300, 4000), r.integers(0, 300, 4000), r.integers(-2, 3, 4000).astype(np.float32)
    hi, w, x = lo + r.integers(0, 3, 4000).astype(np.float32), r.random(4000).astype(np.float32), r.normal(0, 3, 300)
    v = solve.rounded(x, i, j, lo, hi, w, lo)
    assert np.abs(v - x).max() < 1.5 and solve._cost(v, i, j, lo, hi, w, lo) < solve._cost(x, i, j, lo, hi, w, lo)


def test_no_count_costs_less():
    """The whole numbers that come out cost what the best solution there is costs, whole or not: linear programming finds that one, slowly."""
    r = np.random.default_rng(0)
    n, m = 150, 900
    i, j = r.integers(0, n, m).astype(np.int32), r.integers(0, n, m).astype(np.int32)
    i, j = i[i != j], j[i != j]
    m = len(i)
    lo = r.integers(-2, 3, m).astype(np.float32)
    hi, w = lo + r.integers(0, 3, m).astype(np.float32), (0.1 + r.random(m)).astype(np.float32)
    x = levels.least_absolute(n, i, j, lo, hi, lo, w)
    v = levels.whole(x, i, j, lo, hi, lo, w, solve._cost)
    # least of w e + 0.03 w f with e >= lo - (x[j] - x[i]), e >= (x[j] - x[i]) - hi, f >= +-((x[j] - x[i]) - lo)
    k = np.arange(m)
    D = csr_matrix((np.r_[np.ones(m), -np.ones(m)], (np.r_[k, k], np.r_[j, i])), (m, n))
    I, O = identity(m), csr_matrix((m, m))
    A = bmat([[-D, -I, O], [D, -I, O], [D, O, -I], [-D, O, -I]]).tocsr()
    best = linprog(np.r_[np.zeros(n), w, 0.03 * w], A, np.r_[-lo, hi, lo, -lo], bounds=[(None, None)] * n + [(0, None)] * (2 * m)).fun
    assert v.dtype == np.int64 and best - 1e-3 < solve._cost(v, i, j, lo, hi, w, lo) < 1.002 * best


def test_a_long_sheet_takes_a_few_steps():
    """What is known at one end of a sheet of 100,000 patches has to reach the other: conjugate gradients alone would take 100,000 steps."""
    n = 100_000
    i, j = np.arange(n - 1, dtype=np.int32), np.arange(1, n, dtype=np.int32)
    start, rel, other = _relations_of(n, i, j)
    net, val, own = levels.Levels(start, other), np.ones(len(rel), np.float32), np.full(n, 1e-6)
    net.choose(val, own)
    net.fill(val, own)
    truth, b, x = np.cumsum(np.random.default_rng(0).normal(0, 0.1, n)), np.zeros(n), np.zeros(n)
    levels._left(*net.A[0], -truth, b.copy(), b)  # b = A truth
    assert net.solve(b, x, 1e-5) < 40 and np.abs(x - truth).max() < 0.05


def test_both_ways_to_count_find_every_wrap(solved):
    """With the marks of ``surface`` the count is solved to the end; with a published prediction it is that of version 1.2."""
    sense, vol, axis, truth, _ = solved
    d, depth = relations(ArrayVolume(vol), *((0, n) for n in vol.shape), processes=1, cache=None, log=quiet)
    d["bend"] = bends(d)
    d = orient(d, axis, depth, quiet)
    for network, way in (("", "polished"), (NETWORK, "groups")):
        said = []
        wrap, _, main, found = solve.number(d, None, said.append, network=network)
        assert found == sense and main.mean() > 0.95 and right(SimpleNamespace(wrap=wrap, centre=d["centre"]), truth, main) > 0.97
        assert [q for q in ("polished", "groups") if any(q in line for line in said)] == [way]


def test_every_wrap_gets_its_number(solved):
    sense, vol, axis, truth, w = solved
    assert w.main.mean() > 0.95
    assert right(w, truth, w.main) > 0.97
    assert right(w, truth, w.main & (w.confidence > 0.9)) > 0.985


@pytest.mark.parametrize("sense", [1, -1])
def test_the_grain_leads_past_a_gap(sense, tmp_path):
    vol, axis, truth = spiral(sense=sense, holes=0, glued=0, loose=0)
    p = np.argwhere(vol)
    x, y = axis(p[:, 0])
    gap, below = np.abs(p[:, 1] - y) < 45, p[:, 1] > y
    q = p[gap | (below & (truth(p) == 8))]  # nothing is left to both sides of the axis, and one wrap is missing in the whole lower half
    vol[tuple(q.T)] = 0
    maps = directions(truth.phase, vol.shape, tmp_path)
    with_maps, without = (Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet, sense=sense, directions=m) for m in (maps, ""))
    assert with_maps.main.mean() > 0.95 and right(with_maps, truth, with_maps.main) > 0.97
    assert without.main.mean() < 0.8  # two halves that have nothing to do with each other
    with_maps.save(tmp_path / "w.npz")
    assert Wraps.load(tmp_path / "w.npz").directions == str(maps)
    # and the sheets keep to their place all the way across
    shift, off = np.round(np.median(with_maps.wrap - truth(with_maps.centre))).astype(int), []
    for m in (str(maps), ""):
        with_maps.directions, out = m, tmp_path / f"sheets{len(off)}"
        build(with_maps, out, which=[11 + shift], processes=1, at_once=1, support=-1.0, log=quiet)
        G = [tifxyz.read(f)[0] for f in out.iterdir()]
        P = np.concatenate([g[np.isfinite(g).all(-1)][:, ::-1] for g in G]).astype(float)
        P = P[np.abs(P[:, 1] - axis(P[:, 0])[1]) < 45]
        off.append((np.abs(truth.phase(*P.T) - 11) * 13 < 3).mean())
    assert off[0] > 0.97 and off[1] < 0.9


def test_the_density_tells_that_a_sheet_is_missing(tmp_path):
    vol, axis, truth = spiral(holes=0, glued=0, loose=0)
    p = np.argwhere(vol)
    a = np.abs(np.degrees(np.arctan2(p[:, 2] - axis(p[:, 0])[0], axis(p[:, 0])[1] - p[:, 1])))
    vol[tuple(p[(truth(p) == 8) & (a > 60)].T)] = 0  # two thirds of a turn are missing: on most of the way round, the 9th line comes right after the 7th
    maps = directions(truth.phase, vol.shape, tmp_path)
    d, depth = relations(ArrayVolume(vol), *((0, n) for n in vol.shape), processes=1, cache=None, log=quiet)
    d["bend"] = bends(d)
    d = orient(d, axis, depth, quiet)
    t, n = grain.between(d, grain.Directions(maps), quiet)["turns"], truth(d["centre"])
    real = np.abs(n[d["nb"]] - n[d["na"]])
    assert (t >= 0).mean() > 0.99 and np.abs(t - real)[real == 1].mean() < 0.15 and np.abs(t - real)[real == 2].mean() < 0.25
    assert abs(grain.marked(dict(turns=t)) / grain.SHEET - 1 / real.mean()) < 0.1 and np.isnan(grain.marked({})) and grain.marked(dict(turns=np.array([-1, 2 * grain.SHEET]))) == 0.5
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet, directions=maps)
    assert right(w, truth, w.main) > 0.97
    nothing = dict(turns=np.full(len(d["na"]), -1, np.float32), crowd=np.zeros(len(d["ca"]), np.float32))  # a map that has nothing in this region is no map
    for q in ("", NETWORK):
        assert all((u == v).all() for u, v in zip(solve.constraints(d, 1, q), solve.constraints({**d, **nothing}, 1, q)))


def test_walks_stay_on_their_sheet(solved, tmp_path):
    sense, vol, axis, truth, w = solved
    d = dict(centre=w.centre, normal=w.normal, size=w.size, ca=np.zeros(0, int), cb=np.zeros(0, int))
    r = grain.relations(d, axis, grain.Directions(directions(truth.phase, vol.shape, tmp_path)), quiet)
    n = truth(w.centre)
    assert len(r["ga"]) > len(n) and (n[r["gb"]] - n[r["ga"]] == sense * r["gt"]).mean() > 0.97


def test_numbers_at_points(solved):
    sense, vol, axis, truth, w = solved
    p = np.argwhere(vol)[::501].astype(float)
    n, dist, which = w.at(p + 0.3)
    s = n > -9999
    assert s.mean() > 0.9 and dist[s].max() <= 5
    d = n[s] - truth(p[s])
    assert (d == np.bincount(d - d.min()).argmax() + d.min()).mean() > 0.95


def test_a_line_just_across_the_face_of_a_block_is_found():
    vol = np.zeros((128, 300, 300), np.uint8)
    for y in (236, 253, 270):
        vol[:, y:y + 3] = 1
    w = Wraps.compute(ArrayVolume(vol), flat=True, processes=1, cache=None, log=quiet)
    n, dist, which = w.at([[60.0, y, x] for y in (254.0, 257.5) for x in (100.0, 200.0, 257.0)])  # the blocks meet at 256: the last voxel of that line is at 255
    assert (n == n[0]).all() and n[0] > -9999 and dist.max() < 3


def test_round_trip(solved, tmp_path):
    w = solved[4]
    w.save(tmp_path / "w.npz")
    v = Wraps.load(tmp_path / "w.npz")
    assert (v.wrap == w.wrap).all() and v.sense == w.sense and np.allclose(v.axis.x, w.axis.x) and v.flat is False


def test_axis_file(tmp_path):
    a = Axis([(0, 10, 20), (100, 30, 40)])
    a.save(tmp_path / "umbilicus.json")
    assert json.loads((tmp_path / "umbilicus.json").read_text())["control_points"][0] == {"z": 0.0, "y": 20.0, "x": 10.0}
    assert Axis.load(tmp_path / "umbilicus.json")(50) == (20, 30)
    b = Axis([(z, 100 + z / 10 + 900 * (z == 300), 50) for z in range(0, 800, 100)]).steady()  # one point far from where the others say
    assert len(b.z) == 7 and b(300) == (130, 50) and len(Axis([(z, 100 + z / 2, 50 + 30 * (z == 300)) for z in range(0, 800, 100)]).steady().z) == 8


def test_sheets_follow_one_wrap_and_check_sees_a_jump(solved, tmp_path):
    sense, vol, axis, truth, w = solved
    s = w.main
    shift = np.round(np.median(w.wrap[s] - truth(w.centre[s]))).astype(int)
    folder = build(w, tmp_path / "sheets", which=[8 + shift, 9 + shift], step=10, processes=1, at_once=1, log=quiet)
    for f, wrap in zip(folder, (8, 9)):
        G, step = tifxyz.read(f)
        ok = np.isfinite(G).all(-1)
        P = G[ok][:, ::-1]
        assert abs(step - 10) < 1e-3 and ok.sum() > 2000
        # the sheet passes through the +-180 degree line nowhere (it is one turn), so a single number is right everywhere
        assert (truth(P) == wrap).mean() > 0.97
        d = np.linalg.norm(np.diff(G, axis=1), axis=-1)
        assert abs(np.nanmedian(d) - 10) < 0.5
        # its winding coordinate: the wrap, plus the turn made on it
        t = tifffile.imread(f / "turn.tif")
        assert t.shape == ok.shape and not np.isfinite(t[~ok]).any()
        assert (np.abs(t[ok] - (truth(P) + shift + sense * angle_of(P, axis) / (2 * np.pi))) < 0.01).mean() > 0.97
    G, step = tifxyz.read(folder[0])
    x, y = axis(G[..., 2])
    r = np.hypot(G[..., 0] - x, G[..., 1] - y)[..., None]
    H = G.copy()
    c = slice(G.shape[1] // 3, G.shape[1] // 3 + 40)
    H[:, c, :2] = (np.stack([x, y], -1) + (G[..., :2] - np.stack([x, y], -1)) * (r + 13) / r)[:, c]  # moved to the next sheet out
    tifxyz.write(tmp_path / "bad" / "jump", H, step)
    good = check(w, [folder[0]], processes=1, log=quiet)[0]
    bad = check(w, [tmp_path / "bad"], out=tmp_path / "maps", processes=1, log=quiet)[0]
    assert good["consistent"] > 0.97
    q = bad["switches"][0]
    assert q["offset"] == 1 and abs(q["columns"][0] - c.start) <= 3 and abs(q["columns"][1] - c.stop) <= 3
    assert q["gap"] > 0.65  # it was the mesh that moved
    assert (tmp_path / "maps" / "jump.wrap.tif").exists()
    # the same place with a good mesh and a wrong number: the mesh never leaves the papyrus
    m = np.nanmedian(G[:, c].reshape(-1, 3), 0)[::-1]
    v = Wraps(**{**w.__dict__, "wrap": w.wrap + (np.abs(w.centre - m).max(1) < 70)})
    q = check(v, [folder[0]], processes=1, log=quiet)[0]["switches"][0]
    assert q["offset"] == 1 and q["gap"] < 0.4


def test_a_region_with_no_number_around_it_has_no_border():
    from axwraps.check import NONE, _across
    G = np.stack([*np.meshgrid(np.arange(60.0), np.arange(60.0), indexing="ij"), np.zeros((60, 60))], -1)
    grid = np.full((60, 60), NONE)
    grid[20:30, 20:30] = 1
    p = _across(G, grid, dict(offset=1, rows=(20, 30), columns=(20, 30), mask=np.ones((10, 10), bool)), 10.0)
    assert len(p) == 0 and p.ndim == 3


def test_sheets_of_a_crushed_scroll(tmp_path):
    vol, axis, truth, points = crushed()  # most of its sheets run towards the axis somewhere, or are met twice in the same direction
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    s = w.main
    v, n = np.unique(w.wrap[s] - truth(w.centre[s]), return_counts=True)
    folder = build(w, tmp_path, which=[k + v[n.argmax()] for k in range(3, 7)], processes=1, at_once=1, log=quiet)
    G = [tifxyz.read(f)[0] for f in folder]
    tree = cKDTree(np.concatenate([g[np.isfinite(g).all(-1)][:, ::-1] for g in G]))
    for k in (4, 5):
        assert (tree.query(points(k))[0] < 6).mean() > 0.9


def test_a_sheet_takes_the_lines_that_pass_by(tmp_path, monkeypatch):
    vol, axis, truth = spiral(holes=0, glued=0, loose=0)
    p = np.argwhere(vol)
    p = p[truth(p) == 9]
    away = p[:, 1:] - np.stack(axis(p[:, 0])[::-1], 1)
    c = p[np.argmin(np.abs(p - [128, 150, 330]).sum(1))]
    far = np.linalg.norm(p - c, axis=1)
    vol[tuple(p.T)] = 0  # one sheet has a bulge, 4 voxels high, and the lines there have no number
    p[:, 1:] = np.round(p[:, 1:] + away / np.linalg.norm(away, axis=1)[:, None] * 4 * np.exp(-0.5 * (far / 30) ** 2)[:, None])
    vol[tuple(p.T)] = 1
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    n = 9 + round(np.median((w.wrap - truth(w.centre))[w.main]))
    w.main &= (np.linalg.norm(w.centre - c, axis=1) > 75) | (w.wrap != n)
    line, off = cKDTree(p[far < 90]), []
    for rounds in ((), sheets.AGAIN):
        monkeypatch.setattr(sheets, "AGAIN", rounds)
        G = tifxyz.read(build(w, tmp_path / f"{len(off)}", which=[n], processes=1, at_once=1, support=-1.0, log=quiet)[0])[0][..., ::-1]
        G = G[np.isfinite(G).all(-1)]
        off.append(np.percentile(line.query(G[np.linalg.norm(G - c, axis=1) < 45])[0], 95))
    assert off[1] < 1 < 2 < off[0]
    monkeypatch.setattr(sheets, "_memory", lambda: 0.5)
    with pytest.raises(SystemExit, match="256 slices at a time"):  # rather than filling the memory of the computer
        build(w, tmp_path / "none", processes=1, log=quiet)


def test_a_sheet_ends_where_the_papyrus_is_broken():
    """Sheets that lie on each other, 12 voxels apart, and one that goes over from the third to the eleventh between x = 400 and 480, as if its broken ends were joined there."""
    from axwraps.sheets import _across
    z = np.arange(0, 400, 5.0)
    x = np.tile(np.arange(0, 1000, 5.0), (len(z), 1))
    y = np.interp(x, [400, 480], [36, 132])
    c = np.stack(np.meshgrid(np.arange(0, 400, 6.0), np.arange(0, 200, 12.0), np.arange(0, 1000, 6.0), indexing="ij"), -1).reshape(-1, 3)
    tree, normal = cKDTree(c), np.tile(np.float32([0, 1, 0]), (len(c), 1))
    usable = np.ones(x.shape, bool)
    cut = _across(x, y, z, usable, tree, normal)
    assert cut[:, (x[0] > 410) & (x[0] < 470)].all() and not cut[:, (x[0] < 340) | (x[0] > 540)].any()
    assert not _across(x, np.full_like(y, 36), z, usable, tree, normal).any()                       # one that stays on its own
    assert not _across(x, np.interp(x, [300, 700], [36, 60]), z, usable, tree, normal).any()        # one that comes slowly to the next but one: no break
    assert not (_across(x, y, z, x < 440, tree, normal) & (x >= 440)).any()
    x = np.tile(np.arange(600, 1600, 5.0), (len(z), 1))
    cut = _across(x, np.full_like(x, 36), z, np.ones(x.shape, bool), tree, normal)                 # one that goes on where there is no papyrus any more
    assert cut[:, x[0] > 1040].all() and not cut[:, x[0] < 1000].any()


def test_an_island_in_a_hole_is_left_out():
    """A piece with a hole, and in the hole a few places that hang together with nothing: they could lie anywhere on the plane."""
    z, x = np.meshgrid(np.arange(60) * 10.0, np.arange(80) * 10.0, indexing="ij")
    X = np.stack([x, 0.2 * x, z], -1)
    use = np.ones(x.shape, bool)
    use[15:45, 20:60] = False
    ring = use.copy()
    use[28:33, 37:42] = True
    whole = sheets._in_one(use)
    assert (whole == ring).all()
    U, stretch = sheets.flatten(X, whole)
    assert np.isfinite(U[ring]).all() and abs(stretch[0] - 1) < 0.01 and abs(stretch[2] - 1) < 0.01


def test_the_angle_goes_on_across_a_corner_that_is_broken_off(monkeypatch):
    """Rings around a core and an arm beside it that has lost its end, where every ring turned back. Nothing is left there that says how the angle goes on from one side of the arm to the other."""
    pitch, core, corner, end = 12.0, np.array([484, 309]), np.array([310, 466]), np.array([298, 108])
    y, x = np.meshgrid(np.arange(720.0), np.arange(800.0), indexing="ij")

    def far(a, b):
        t = np.clip(((y - a[0]) * (b - a)[0] + (x - a[1]) * (b - a)[1]) / ((b - a) @ (b - a)), 0, 1)
        return np.hypot(y - a[0] - t * (b - a)[0], x - a[1] - t * (b - a)[1])
    D = np.minimum(np.hypot(y - core[0], x - core[1]) - 60, np.minimum(far(core, corner), far(corner, end)) - 30)
    n, g = np.round(D / pitch), np.stack(np.gradient(D), -1)
    to_end = ((y - end[0]) * (end - corner)[0] + (x - end[1]) * (end - corner)[1]) / np.linalg.norm(end - corner)
    q = np.argwhere((np.abs(D - n * pitch) < 0.5) & (n >= 0) & (n < 12) & (np.linalg.norm(g, axis=-1) > 0.7) & (to_end < -60))
    normal, num = g[tuple(q.T)] / np.linalg.norm(g[tuple(q.T)], axis=1)[:, None], n[tuple(q.T)].astype(int)
    zs = np.arange(-60, 200, 12.0)
    m = len(q) * len(zs)
    w = SimpleNamespace(main=np.ones(m, bool), confidence=np.ones(m), size=np.full(m, 96), wrap=np.tile(num, len(zs)), sense=1, flat=False, axis=Axis([(0, *core[::-1]), (200, *core[::-1])]),
                        centre=np.column_stack([np.repeat(zs, len(q)), np.tile(q, (len(zs), 1))]), normal=np.tile(np.column_stack([np.zeros(len(q)), normal]), (len(zs), 1)))
    side = (q - end) @ np.array([(end - corner)[1], -(end - corner)[0]]) / np.linalg.norm(end - corner)
    last, gap = np.abs(to_end[tuple(q.T)] + 100) < 40, []
    for rounds in (0, frame.ROUNDS):
        monkeypatch.setattr(frame, "ROUNDS", rounds)
        a = np.degrees(frame.follow(w, 0, 128, log=quiet)(np.column_stack([np.full(len(q), 60), q])))
        both = [(a[last & (num == k) & (side > 0)], a[last & (num == k) & (side < 0)]) for k in range(2, 11)]
        gap.append(np.median([max(u.min() - v.max(), v.min() - u.max()) for u, v in both]))
    assert gap[0] < -20 and 5 < gap[1] < 60  # the two sides shared their angles, and now one begins after the other ends


def test_a_hole_is_as_wide_as_in_the_sheet_beside_it():
    """The corner that the outer sheets have lost takes as much room as the one of the last sheet that has it, and a little more, as those sheets are longer."""
    from axwraps.picture import BINS, _missing
    r, corner = 300.0 + 10 * np.arange(12), np.ones(BINS)
    corner[40:44] = 3
    true, some = r[:, None] * corner, np.ones((12, BINS), bool)
    some[8:, 38:46] = False
    k, s = np.arange(true.size), some.ravel()
    wide = np.interp(k, k[s], true.ravel()[s]).reshape(true.shape)
    assert wide[11, 38:46].sum() < 0.6 * true[11, 38:46].sum()
    out = _missing(wide, some)
    assert np.allclose(out[some], true[some]) and np.allclose(out[8:, 38:46].sum(1), true[8:, 38:46].sum(1), rtol=0.01)


def test_air_is_not_painted():
    """Papyrus of 120 with fibres, a hole of 50 in it, and a dark thread that is only one pixel wide."""
    from axwraps.picture import PAPER, paint
    rng = np.random.default_rng(0)
    out, some = rng.normal(120, 12, (200, 300)).astype(np.float32), np.ones((200, 300), np.float32)
    some[:, :20] = 0
    yy, xx = np.ogrid[:200, :300]
    hole = (yy - 90) ** 2 + (xx - 180) ** 2 < 25**2
    out[hole], out[150] = 50, 60
    white = (paint(out, some) == PAPER).all(-1)
    assert white[:, :20].all() and white[hole].mean() > 0.95 and white[~hole & (some > 0)].mean() < 0.01
    assert not (paint(np.full_like(out, 120), some)[:, 20:] == PAPER).all(-1).any()


@pytest.mark.parametrize("sense", [1, -1])
def test_a_gap_goes_to_the_scraps_of_its_line(sense):
    n, i, j = np.meshgrid(np.arange(6), np.arange(60), np.arange(sheets.NA), indexing="ij")
    a = (j + 0.5) * sheets.DA - np.pi
    t = np.where(n == 3, j - sheets.NA, np.where(n == 3 + sense, j, 999))  # along the sheet, from where one wrap ends and the next one begins
    true = 300 + 14 * (n + sense * (j + 0.5) / sheets.NA)
    V = (np.abs(i - 30) > 25) | (np.abs(t) > 30)
    guess, true = true, true + 5 * np.exp(-((i - 30) ** 2 + t.astype(float) ** 2) / 150)  # there it has a bulge, in a gap
    R = [(guess * q(a)).astype(np.float32) for q in (np.cos, np.sin)]
    rng = np.random.default_rng(0)
    at, wrong = (np.flatnonzero(~V.ravel() & (rng.random(V.size) < q)) for q in (0.06, 0.005))
    r = np.r_[true.ravel()[at], true.ravel()[wrong] + 10]  # some of its line is left, and a little of another one
    at = np.r_[at, wrong]
    c, u, w = np.full(len(at), 30, np.uint16), *((r * q(a.ravel()[at])).astype(np.float32) for q in (np.cos, np.sin))
    gaps.pull(R, V, np.ones(V.shape[1:], bool), (at.astype(np.int32), c, u, w), sense=sense, log=quiet)
    r = np.hypot(*R)
    before, after = (np.percentile(np.abs(q - true)[~V], (50, 90)) for q in (guess, r))
    assert np.abs(r - guess)[V].max() < 1e-2 and (after < before / 1.5).all() and before[1] > 2.5
    ends = np.hypot(*(q[3 + sense, :, 0] - q[3, :, -1] for q in R))
    assert ends.max() < 2.5  # and it goes on from one wrap to the next


@pytest.mark.parametrize("sense", [1, -1])
def test_a_network_shows_the_way_in_a_gap(sense, tmp_path, monkeypatch):
    n, i, j = np.meshgrid(np.arange(8), np.arange(50), np.arange(sheets.NA), indexing="ij")
    zc, along = (np.arange(50) + 0.5) * sheets.DZ, (np.arange(sheets.NA) - sheets.NA // 2 + 0.5) * sheets.DA
    down = lambda a: np.angle(np.exp(1j * (a - np.pi)))  # from straight down, where the numbers jump
    bulge = lambda z, a: 9 * np.exp(-(((z - 125) / 35) ** 2) - (down(a) / 0.25) ** 2)
    radius = lambda n, a: 130 + 14 * (n + sense * a / (2 * np.pi))
    z, a = zc[i], along[j]
    hole, turned = (np.abs(z - 125) < 75) & (np.abs(down(a)) < 0.5), (n == 4) & (np.abs(z - 125) < 40) & (np.abs(down(a) - 0.75) < 0.12)
    true, V = radius(n, a) + bulge(z, a), ~hole
    guess = np.where(hole, radius(n, a), np.where(turned, true + 14, true))  # the sheets are filled in without their bulge, and a piece of one has the line of the next
    R = [(guess * q).astype(np.float32) for q in (np.sin(a), -np.cos(a))]
    w = SimpleNamespace(axis=lambda z: (np.full(len(z), 300.0), np.full(len(z), 310.0)), K=np.arange(9), wrap=np.arange(9), sense=sense)
    asked = []

    def look(net, volume, corners, zoom, log):  # it knows where the sheets are, but starts anywhere, and in half of the cubes it counts inwards
        for q in corners:
            asked.append(tuple(q))
            z, y, x = np.meshgrid(*(c + (np.arange(96) + 0.5) * 128 / 96 - 0.5 - o for c, o in zip(q, (0, 310, 300))), indexing="ij")
            middle = np.arctan2(q[2] + 64 - 300, 310 - q[1] - 64)
            a = middle + np.angle(np.exp(1j * (np.arctan2(x, -y) - middle)))  # in a cube it goes on past the place where our numbers jump
            count = (np.hypot(x, y) - 130 - bulge(z, a)) / 14 - sense * a / (2 * np.pi)
            yield torch.from_numpy((3.3 - len(asked) + (count if len(asked) % 2 else -count)).astype(np.float32))[None, None]
    monkeypatch.setattr(turns, "look", look)
    ask = lambda w, first=0: passes.ask(R, V, np.ones(V.shape[1:], bool), w, first, zc, along, np.zeros((1, 1, 1), np.uint8), tmp_path / "said", SimpleNamespace(side=192), quiet)
    at, c, x, y, wrong = ask(w)
    full = c == passes.FULL
    assert np.abs(np.hypot(x, y) - true.ravel()[at])[full].max() < 0.6 and full.mean() > 0.9
    middle, answered, let_go = (n > 0) & (n < 7), np.isin(np.arange(V.size), at).reshape(V.shape), np.isin(np.arange(V.size), wrong).reshape(V.shape)
    assert answered[hole & middle].mean() > 0.95 and not answered[V & ~let_go].any()
    assert let_go[turned].mean() > 0.95 and let_go[~turned].sum() < 100
    many = len(asked)
    again = ask(w)
    assert len(asked) == many and all((p == q).all() for p, q in zip(again, (at, c, x, y, wrong)))  # nothing is asked twice
    np.put(V, wrong, False)
    gaps.pull(R, V, np.ones(V.shape[1:], bool), (at, c, x, y), sense=sense, log=quiet)
    assert np.percentile(np.abs(np.hypot(*R) - true)[(hole | turned) & middle], 95) < 1
    for other in ((w, 1), (SimpleNamespace(**{**vars(w), "wrap": w.wrap + 1}), 0)):
        with pytest.raises(SystemExit):  # and never the answers for other wraps, or for other numbers
            ask(*other)


def test_axis_is_found(solved):
    sense, vol, axis, truth, w = solved
    a = estimate(ArrayVolume(vol), 0, len(vol), slices=3, log=quiet)
    for z in (32, 128, 224):
        assert np.hypot(*np.subtract(a(z), axis(z))) < 13  # less than one wrap


def test_the_axis_keeps_its_place_from_slice_to_slice():
    """In the middle one of three slices more papyrus goes round the middle of a lobe than round the axis, which has moved a little."""
    rng = np.random.default_rng(1)

    def rings(centre, radii, noise):
        """Patches every 20 voxels along circles, with outward normals that are off by some radians."""
        r = np.repeat(radii, (2 * np.pi * radii / 20).astype(int)).astype(float)
        a = rng.uniform(-np.pi, np.pi, len(r))
        b = a + rng.normal(0, noise, len(r))
        return np.array(centre) + r[:, None] * np.stack([np.sin(a), np.cos(a)], 1), np.stack([np.sin(b), np.cos(b)], 1)
    true, lobe, cores = [(800, 800), (820, 800), (840, 810)], (1200, 1100), []
    for k, c in enumerate(true):
        p, n = rings(c, np.arange(60, 700, 20), 1.2)
        if k == 1:
            q = np.linalg.norm(p - lobe, axis=1) > 280
            p, n = (np.concatenate(u) for u in zip((p[q], n[q]), rings(lobe, np.arange(20, 280, 20), 0.1)))
        cores.append(_Core(64 + 128 * k, np.full((100, 100), 10, np.float32), p, n))
    alone = cores[1].points[cores[1].score(cores[1].points).argmax()]
    assert np.hypot(*(alone - lobe)) < 40
    a = through(cores, quiet)
    for core, c in zip(cores, true):
        assert np.hypot(*np.subtract(a(core.z), c[::-1])) < 60


def test_solid_blocks_are_not_papyrus():
    cells = np.array([[5, 5, 5], [5, 5, 6], [5, 5, 7], [5, 6, 6], [9, 9, 9]])
    size = np.array([32**3, 3000, 3000, -500, 32**3 // 2])
    assert patches.in_solid(cells, size).tolist() == [True, True, False, True, False]


def test_flat_pieces():
    vol, truth = stack()
    w = Wraps.compute(ArrayVolume(vol), flat=True, processes=1, cache=None, log=quiet)
    assert w.flat and right(w, lambda p: -truth(p), w.main) > 0.98  # outwards, away from the axis, is towards smaller y here
    vol[:] = 0
    vol[:, 80:83] = 1  # one sheet and nothing else
    w = Wraps.compute(ArrayVolume(vol), flat=True, processes=1, cache=None, log=quiet)
    assert w.main.all() and len(np.unique(w.wrap)) == 1


def test_the_layers_of_a_flat_piece(tmp_path):
    """One surface for every layer; and in the picture whole layers, one after the other."""
    vol, truth = stack()
    w = Wraps.compute(ArrayVolume(vol), flat=True, processes=1, cache=None, log=quiet)
    shift = np.median(w.wrap[w.main] + truth(w.centre[w.main]))
    folder = build(w, tmp_path / "s", processes=1, at_once=1, log=quiet)
    assert len(folder) == 12
    for f in folder:
        P = tifxyz.read(f)[0]
        P = P[np.isfinite(P).all(-1)][:, ::-1]
        assert len(P) > 4000 and (truth(P) == shift - json.loads((f / "meta.json").read_text())["wrap"]).mean() > 0.97
    P, T, pixel, rows = picture(tmp_path / "s", tmp_path / "p.png", np.where(vol > 0, 220, 90).astype(np.uint8), width=1200, log=quiet)
    row = (cv2.imread(str(tmp_path / "p.png")).shape[1] - 80) * pixel / 5
    assert len(rows) > 1 and np.isnan(T[:, [int(k * row) for k in range(1, len(rows))]]).all()  # no row ends in the middle of a layer
    each = [np.unique(np.round(t[np.isfinite(t)])) for t in np.array_split(T, 12, axis=1)]
    assert [q.tolist() for q in each] == [[k] for k in range(int(np.nanmax(np.round(T))), int(np.nanmax(np.round(T))) - 12, -1)]


def test_crossings_count_wraps_outwards(solved, tmp_path):
    sense, vol, axis, truth, w = solved
    r = export.rays(w, per_block=40, half=40, processes=1, log=quiet)
    assert len(r) > 50
    good = total = 0
    for o, d, t, level, _ in r:
        assert (np.diff(t) > 0).all() and (np.diff(level) > 0).all()
        p = o + t[:, None] * d
        x, y = axis(p[:, 0])
        a = np.arctan2(p[:, 2] - x, -(p[:, 1] - y))
        if np.ptp(a) < np.pi:  # truth() has its jump at +-180 degrees too: compare rays that do not cross it
            k = np.diff(truth(p))
            good, total = good + (k == np.diff(level)).sum(), total + len(k)
    assert good / total > 0.97
    m = export.crossings(r, tmp_path / "winding_inference")
    assert m["num_rays"] == len(r) and (tmp_path / "winding_inference" / "manifest.json").exists()
    export.point_collections(r, tmp_path / "relative_windings.json")
    c = json.loads((tmp_path / "relative_windings.json").read_text())["collections"]["1"]
    assert min(q["wind_a"] for q in c["points"].values()) == 1


def test_join_corrects_both_counts(tmp_path):
    """A whole turn is missing in the prediction, so this count says one wrap less from there outwards. The other one knows, but is a wrap off in a corner."""
    vol, axis, truth = spiral()
    p = np.argwhere(vol)
    vol[tuple(p[truth(p) == 8].T)] = 0
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    n = truth(w.centre)
    in_corner = lambda p: (p[:, 1] < 300) & (p[:, 2] > 340)
    corner = in_corner(w.centre)
    other = Wraps(**{**w.__dict__, "wrap": (50 + n + corner).astype(np.int16), "main": np.ones(len(n), bool), "confidence": np.ones(len(n), np.float32)})
    assert right(w, truth, w.main) < 0.8 and right(other, truth, other.main) < 0.9
    for rays in (30, 200):  # however many rays it has
        export.crossings(export.rays(other, rays, least_confidence=0, processes=1, log=quiet), tmp_path / "winding_inference")
        if rays == 200:  # a number per crossing, as sheetwalk writes them: it starts elsewhere, counts the other way and its turn ends at -2 radians, not at 180 degrees
            f = tmp_path / "winding_inference" / "part_0000"
            o, d, first, t = (np.load(f / f"{q}.npy") for q in ("ray_origin_zyx", "ray_step_zyx", "crossing_offsets", "crossing_t"))
            k = np.repeat(np.arange(len(o)), np.diff(first))
            p = (o[k] + t[:, None] * d[k]).astype(float)
            x, y = axis(p[:, 0])
            m = truth(p) + in_corner(p) - w.sense * (np.arctan2(p[:, 2] - x, -(p[:, 1] - y)) > -2.0)
            np.save(f / "crossing_winding.npy", (40 - m).astype(np.int16))
        j = join(w, [tmp_path], processes=1, cache=None, log=quiet)
        assert (j.K == w.K).all() and right(j, truth, j.main) > 0.97 and right(j, truth, corner & j.main) > 0.97
    j = join(w, [other], processes=1, cache=None, log=quiet)
    assert right(j, truth, j.main) > 0.97


def test_join_reads_other_kinds_of_count(tmp_path):
    """The same missing turn; the other count comes as chains of points with their turn, or as one surface per turn, drawn at half the resolution."""
    vol, axis, truth = spiral()
    p = np.argwhere(vol)
    vol[tuple(p[truth(p) == 8].T)] = 0
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    n = truth(w.centre)
    other = Wraps(**{**w.__dict__, "wrap": (20 + n).astype(np.int16), "main": np.ones(len(n), bool), "confidence": np.ones(len(n), np.float32)})
    assert right(w, truth, w.main) < 0.8
    r = export.rays(other, 100, least_confidence=0, processes=1, log=quiet)
    q = np.concatenate([o + t[:, None] * d for o, d, t, _, _ in r])
    np.savez(tmp_path / "constraints.npz", position=q.astype(np.float32), turn=(20 + truth(q)).astype(np.int32), constraint=np.repeat(np.arange(len(r)), [len(k[2]) for k in r]))
    build(other, tmp_path / "surfaces", processes=1, log=quiet)
    for f in (tmp_path / "surfaces").glob("*/[xyz].tif"):
        g = tifffile.imread(f)
        tifffile.imwrite(f, np.where(g > 0, g / 2, g).astype(np.float32))
    for f in (tmp_path / "surfaces").glob("*/meta.json"):
        f.write_text(json.dumps({**json.loads(f.read_text()), "scale": [0.2, 0.2]}))
    for q in ("constraints.npz", "surfaces*2"):
        j = join(w, [f"{tmp_path / q}"], processes=1, cache=None, log=quiet)
        assert right(j, truth, j.main) > 0.97, q
    both = join(w, [f"{tmp_path / q}" for q in ("constraints.npz", "surfaces*2")], processes=1, cache=None, log=quiet)
    assert right(both, truth, both.main) > 0.97


def on_wraps(w, truth, wraps, angles, heights=(96, 160)):
    """Places on the lines of these wraps, between two directions (degrees), at half the height; in the order of the wraps and of the directions."""
    a, n = np.degrees(angle_of(w.centre, w.axis)), truth(w.centre)
    s = np.flatnonzero(w.main & np.isin(n, wraps) & (a > angles[0]) & (a < angles[1]) & (w.centre[:, 0] > heights[0]) & (w.centre[:, 0] < heights[1]))
    s = s[np.lexsort((a[s], n[s]))]
    return w.centre[s].astype(float), n[s], np.radians(a[s])


@pytest.mark.parametrize("sense", [1, -1])
@pytest.mark.parametrize("extra", [False, True])
def test_marks_at_one_height_correct_the_count_at_all_heights(tmp_path, sense, extra):
    """A whole turn is missing in the prediction, or there is one too many. People have counted it in a few places, all of them at half the height."""
    vol, axis, truth = spiral(sense=sense)
    if extra:  # from the 8th on there is one wrap less than it looks: the 7th and the 8th are two sheets that were glued together
        real = lambda p: truth(p) - (truth(p) > 7)
    else:
        real, p = truth, np.argwhere(vol)
        vol[tuple(p[truth(p) == 8].T)] = 0
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    far = w.main & ((truth(w.centre) < 5) | (truth(w.centre) > 11))  # on which of the wraps between the marks the one too many is, or the missing one, nobody has said
    assert right(w, real, far) < 0.8
    point = lambda p, n=None: {"p": p[::-1].tolist(), "creation_time": 0, "wind_a": n}
    # along a line across the sheets, as people count in VC3D; the numbers begin anywhere
    p, n, _ = on_wraps(w, truth, (3, 4, 5, 11, 12, 13), (30, 50), (128, 160))
    lines = {"vc_pointcollections_json_version": "1", "collections": {"7": {"name": "counted", "metadata": {"winding_is_absolute": False}, "points": {str(k): point(q, float(m) + 40) for k, (q, m) in enumerate(zip(p, real(p)))}}}}
    (tmp_path / "relative_windings.json").write_text(json.dumps(lines))
    # two fibres, with the winding counted from the core, that grows evenly around the axis
    r = []
    for k, wrap in enumerate((4, 12)):
        p, n, a = on_wraps(w, truth, (wrap,), (-70, 50))
        r += [dict(source_fiber=f"fibre {k}", src_index=i, p=q[::-1].tolist(), w_cont=100 + float(m) + sense * b / (2 * np.pi)) for i, (q, m, b) in enumerate(zip(p, real(p), a))]
    (tmp_path / "anchors.json").write_text(json.dumps(r))
    # by hand, and on a scan four times finer
    p, n, _ = on_wraps(w, truth, (3, 4, 5, 11, 12, 13), (-65, -45), (128, 160))
    (tmp_path / "marks.txt").write_text("# z y x winding\n" + "\n".join("{:.1f}, {:.1f}, {:.1f}, {}".format(*(4 * q + 1.5), -m) for q, m in zip(p, real(p))))  # somebody who counts inwards
    for file in ("relative_windings.json", "anchors.json", "marks.txt*0.25"):
        said = []
        k = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=said.append, known=known.together([f"{tmp_path / file}"]))
        assert (k.K == w.K).all() and right(k, real, far) > 0.97, (file, said)
        for z in (range(0, 64), range(192, 256)):
            assert right(k, real, far & np.isin(k.centre[:, 0].astype(int), z)) > 0.95, file
        assert "; 0 of " in said[-1] or "are on another one" not in said[-1]
    both = known.together([f"{tmp_path / q}" for q in ("relative_windings.json", "anchors.json", "marks.txt*0.25")])
    assert len(np.unique(both.zero)) == 3 and len(np.unique(both.line)) == 1 + 2 + len(p)  # of those written by hand each stands alone
    k = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet, known=both)
    assert right(k, real, far) > 0.97


def test_marks_that_agree_change_nothing(solved, tmp_path):
    """And a few wrong ones, between many that are right, are left out and named."""
    sense, vol, axis, truth, w = solved
    p, n, a = on_wraps(w, truth, range(2, 14), (-20, 60))
    (tmp_path / "a.json").write_text(json.dumps([dict(source_fiber=f"{m}", p=q[::-1].tolist(), w_cont=float(m) + sense * b / (2 * np.pi)) for q, m, b in zip(p, n, a)]))
    marks, said = known.together([tmp_path / "a.json"]), []
    assert known.relations(w, marks, said.append) is None and "0 of these are on another wrap" in said[0]
    wrong = marks._replace(n=marks.n + np.where(marks.line == marks.line[0], 1, 0))  # one fibre in twelve has the number of the next wrap
    off, good = known.report(w, wrong, said.append)
    assert np.mean(off[good] != 0) < 0.15 and "1 of 12 lines are on another one" in said[1] and len(said) == 3


def test_a_fibre_that_stands_up_is_in_the_back_of_its_sheet(solved, tmp_path):
    """There it is nearer to the face of the next sheet than to that of its own, and still has the number of its own."""
    sense, vol, axis, truth, w = solved
    rows = []
    for m in (5, 8, 11):
        p, _, a = on_wraps(w, truth, (m,), (29, 31), (20, 236))
        out = p[:, 1:] - np.stack(axis(p[:, 0])[::-1], 1)
        p[:, 1:] += 8 * out / np.linalg.norm(out, axis=1, keepdims=True)  # the sheets are 13 voxels apart
        rows += [dict(source_fiber=f"{m}", src_index=i, p=q[::-1].tolist(), w_cont=m + sense * b / (2 * np.pi)) for i, (q, b) in enumerate(zip(p, a))]
    (tmp_path / "a.json").write_text(json.dumps(rows))
    marks, said = known.together([tmp_path / "a.json"]), []
    on = lambda which: np.mean(truth(w.centre[which]) == np.round(marks.n))
    assert on(w.at(marks.p)[2]) < 0.1 and on(known.lies_on(w, marks)) > 0.98
    assert known.relations(w, marks, said.append) is None and "0 of these are on another wrap" in said[0]


def test_marks_without_a_number_are_on_one_sheet(tmp_path):
    """A line that somebody drew along a sheet, across a tear where the count slips."""
    vol, axis, truth = spiral(holes=0, glued=0, loose=0)
    (tmp_path / "same.json").write_text(json.dumps({"vc_pointcollections_json_version": "1", "collections": {"1": {"name": "", "metadata": {}, "points": {}}}}))
    with pytest.raises(SystemExit, match="no mark"):
        known.read(tmp_path / "same.json")
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    p, n, a = on_wraps(w, truth, (6,), (-90, 90))
    (tmp_path / "same.json").write_text(json.dumps({"collections": {"1": {"points": {str(k): {"p": q[::-1].tolist()} for k, q in enumerate(p)}}}}))
    marks = known.read(tmp_path / "same.json")
    assert np.isnan(marks.n).all() and known.relations(w, marks, quiet) is None
    half = Wraps(**{**w.__dict__, "wrap": w.wrap + (angle_of(w.centre, axis) > 0).astype(np.int16)})  # the numbers of half of the scroll, one off
    off, good, _ = known.differences(half, marks, half.at(marks.p)[2])
    assert good.mean() > 0.9 and set(np.unique(off[good])) in ({0, 1}, {0, -1})
    i, j, e, u = known.relations(half, marks, quiet)
    assert np.isfinite(e).all() and (u > 0).all() and i.max() < len(w.K) and j.max() < len(w.K)
    (tmp_path / "other.txt").write_text("1 2\n")
    with pytest.raises(SystemExit, match="every line has to say"):
        known.read(tmp_path / "other.txt")


def test_the_orders_follow_each_other(solved, tmp_path, capsys):
    """``number`` takes what ``surface`` has written, by the name that was given to it, also when more has been added since."""
    sense, vol, axis, truth, _ = solved
    axis.save(tmp_path / "umbilicus.json")
    scan, name = np.where(vol > 0, 220, 90).astype(np.uint8), tmp_path / "20260101000000-surface.zarr"  # digits like those of a scan in its name must not hide the note in it
    order = ["number", "--surface", f"{name}", "--axis", f"{tmp_path / 'umbilicus.json'}", "--sense", f"{sense}", "--no-directions", "--processes", "1", "-o", f"{tmp_path / 'w.npz'}"]
    for z in (112, vol.shape[0]):
        f = mark(scan, name, z=(0, z), net=Bright(), log=quiet)
        assert made_of(f)["network"] == NETWORK
        cli.main(order)
        w = Wraps.load(tmp_path / "w.npz")
        assert z - 40 < w.centre[:, 0].max() < z and right(w, truth, w.main) > 0.95
    n = f"{np.bincount(w.wrap[w.main] - w.wrap.min()).argmax() + w.wrap.min()}"
    left = tmp_path / "4" / "w999" / "meta.json"  # a surface that an earlier run has left in the folder
    left.parent.mkdir(parents=True)
    left.write_text("{}")
    os.utime(left, (0, 0))
    for k in ("1", "4"):  # the same sheet, on the grid of the prediction and on a scan four times finer
        cli.main(["sheets", f"{tmp_path / 'w.npz'}", f"{tmp_path / k}", "--wraps", n, "--step", "10", "--processes", "1", "--mesh-scale", k])
    assert "from an earlier run, and not written again: w999." in capsys.readouterr().out
    left.unlink()
    left.parent.rmdir()
    (one, step), (four, wide) = (tifxyz.read(next((tmp_path / k).iterdir())) for k in "14")
    assert abs(wide - 4 * step) < 1e-3 and four.shape == one.shape and np.nanmax(np.abs(four - 4 * one - 1.5)) < 0.1  # the middle of a voxel stays its middle
    with pytest.raises(SystemExit):
        cli.main(["number"])
    assert "number" in subprocess.run([sys.executable, "-m", "axwraps", "--help"], capture_output=True, text=True).stdout


def test_a_name_that_windows_keeps_for_itself(monkeypatch):
    """What is written to ``con.npz`` is lost there, without an error: it is said before the work begins."""
    monkeypatch.setattr(sys, "platform", "win32")
    for name in ("con.npz", "folder/NUL", "Aux.tar.gz"):
        with pytest.raises(SystemExit, match="name of a device"):
            cli.main(["number", "--scroll", "PHerc0332", "-o", name])


def test_the_scroll_in_one_picture(solved, tmp_path):
    """Every place of the picture is where its winding and its height say, nothing is stretched or mirrored, and what is on the papyrus is seen there."""
    sense, vol, axis, truth, w = solved
    build(w, tmp_path / "s", processes=1, at_once=1, mesh_scale=4.0, log=quiet)
    c = w.centre[w.main & (np.abs(w.centre[:, 0] - 90) < 4) & (np.abs(truth(w.centre) - 11) < 1)][0]
    scan = np.full(vol.shape, 140, np.uint8)
    scan[tuple(slice(int(q) - 14, int(q) + 14) for q in c)] = 230  # a letter, in ink with metal
    P, T, pixel, rows = picture(tmp_path / "s", tmp_path / "p.png", scan, width=700, log=quiet)
    ok = np.isfinite(T)
    d = np.round(T[ok]) - truth(P[ok])
    assert ok.mean() > 0.6 and (d == np.median(d)).mean() > 0.97
    t = np.diff(T, axis=1)
    assert (t[np.isfinite(t)] < 0).mean() > 0.97  # the outer end is to the left
    right, down = P[1:, 1:] - P[1:, :-1], P[1:, 1:] - P[:-1, 1:]
    q = np.isfinite(right[..., 0]) & np.isfinite(down[..., 0])
    for step in (right, down):
        far = np.linalg.norm(step[q], axis=1)
        assert abs(np.median(far) - 5) < 0.2 and (far < 10).mean() > 0.99  # also from one sheet to the next
    away = P[1:, 1:][q][:, ::-1] - np.stack([*axis(P[1:, 1:, 0][q]), P[1:, 1:, 0][q]], 1)  # seen from the axis, as a letter written there has to be read: x, y, z
    assert (np.einsum("ij,ij->i", np.cross(right[q][:, ::-1], down[q][:, ::-1]), away) > 0).mean() > 0.97
    I = cv2.imread(str(tmp_path / "p.png")).astype(int).sum(2)
    i, j = np.unravel_index(np.nanargmin(np.linalg.norm(P - c, axis=2)), ok.shape)
    n = I.shape[1] - 80
    x, y = int(j * 5 / pixel), int(i * 5 / pixel)
    F = lambda x, y: I[rows[x // n][1] + y - rows[x // n][0], 40 + x % n]
    assert F(x, y) > 540 > 480 > np.median([F(x + s, y) for s in (-60, -45, 45, 60)])


def test_the_pieces_of_a_broken_sheet_stay_in_their_place(solved, tmp_path):
    """Every sheet in two pieces with a hole between them, and the smaller one askew on a grid of its own: in the picture all of them go on at the same height."""
    sense, vol, axis, truth, w = solved
    build(w, tmp_path / "s", processes=1, at_once=1, log=quiet)
    for f in tifxyz.find([tmp_path / "s"]):
        g, step = tifxyz.read(f)
        t, meta = tifffile.imread(f / "turn.tif"), json.loads((f / "meta.json").read_text())
        part = np.where(np.isfinite(g[..., 0]), t - meta["wrap"], np.nan)
        for name, here, lean in ((f, part < 0.1, 0.0), (f.with_name(f.name + "b"), part > 0.2, 0.06)):
            i, j = np.meshgrid(np.arange(-20, g.shape[0] + 20), np.arange(-20, g.shape[1] + 20), indexing="ij")
            at = [q.astype(np.float32) for q in (j * np.cos(lean) - i * np.sin(lean), i * np.cos(lean) + j * np.sin(lean))]
            one, two = (cv2.remap(np.where(here if q.ndim == 2 else here[..., None], q, np.nan).astype(np.float32), *at, cv2.INTER_LINEAR, borderValue=(np.nan,) * 4) for q in (g, t))
            if np.isfinite(two).sum() > 200:
                tifxyz.write(name, one, step, wrap=meta["wrap"], sense=sense)
                for of in ("turn.tif", "along.tif"):
                    tifxyz.put(name / of, two)
    P, T, *_ = picture(tmp_path / "s", tmp_path / "p.png", vol, width=700, log=quiet)
    z = P[..., 0] - np.arange(len(P))[:, None] * 5.0 * np.sign(np.nanmedian(np.diff(P[..., 0], axis=0)))
    assert 0.5 < np.isfinite(T).mean() < 0.9 and np.nanpercentile(np.abs(z - np.nanmedian(z)), 95) < 20


def test_one_order_for_all_of_it(tmp_path, monkeypatch):
    """``unroll`` leaves the picture, does nothing twice, goes on after a step that failed, and does not mix two different commands in one folder."""
    vol, axis, truth = spiral(shape=(192, 420, 420), holes=0, glued=0, loose=0)
    to_zarr(tmp_path / "scan.zarr" / "0", np.where(vol > 0, 220, 90).astype(np.uint8), 64)
    did, bad = [], ["sheets"]

    def run(order):
        did.append(order[0])
        return bad.pop() if bad == [order[0]] else cli.main(order)
    monkeypatch.setattr(unroll, "run", run)
    monkeypatch.setattr(unroll, "_card", lambda: 0.0)
    monkeypatch.setattr(surface, "network", lambda **_: Bright())
    order = ["unroll", f"{tmp_path / 'scan.zarr' / '0'}", f"{tmp_path / 'all'}", "--processes", "1"]
    with pytest.raises(SystemExit, match="goes on from there"):
        cli.main(order)
    assert did == ["surface", "number", "sheets"]
    cli.main(order)
    assert did[3:] == ["sheets", "picture"]
    w = Wraps.load(tmp_path / "all" / "wraps.npz")
    assert right(w, truth, w.main) > 0.95 and cv2.imread(str(tmp_path / "all" / "unrolled.jpg")).shape[1] > 500
    cli.main(order)
    assert len(did) == 5
    with pytest.raises(SystemExit, match="other options"):
        cli.main([*order, "--z", "0", "100"])
    for _ in range(2):
        cli.main([*order, "--joints"])                                                        # so low a piece of a scroll says nothing about joints: the count is the same, and no sheet is made again
    assert did[5:] == ["number"] and not (tmp_path / "all" / "sheets_joints").exists()
    monkeypatch.setattr(unroll, "_same", lambda *_: False)                                     # had it been another one,
    cli.main([*order, "--joints"])
    assert did[6:] == ["sheets", "picture"] and (tmp_path / "all" / "unrolled_joints.jpg").exists()
    with pytest.raises(SystemExit, match="lie flat"):
        cli.main([*order, "--flat", "--joints"])
    monkeypatch.setattr(unroll, "published_surface", lambda *_: "https://b/PHerc0332/representations/predictions/surfaces/20251211183505-surface-m7-L2-th0.2.zarr/0")
    for card, most in ((16, ["surface", "number --turns", "sheets --turns", "picture"]), (7.8, ["surface", "number --turns", "sheets --turns", "picture"]), (4, ["number", "sheets", "picture"]), (0, ["number", "sheets", "picture"])):
        todo = unroll.steps("PHerc0332", tmp_path, card=card)
        assert [n + " --turns" * ("--turns" in q) for n, q, _ in todo] == most and todo[-2][1][3:5] == ["--mesh-scale", "4"]
    for card in (16, 0):
        todo = unroll.steps("PHerc0332", tmp_path, card=card, joints=True)[-3:]
        assert ["--joints" in q for _, q, _ in todo] == [True, False, False] and all("_joints" in made for _, _, made in todo) and ("--turns" in todo[0][1]) == (card > 0)
    assert unroll.steps("PHerc0332", tmp_path, known=["a.json"], joints=True)[-1][2].endswith("unrolled_joints_known.jpg")
    todo = unroll.steps(f"{tmp_path / 'scan.zarr' / '0'}", tmp_path, card=16, flat=True)
    assert [n + " --flat" * ("--flat" in q) for n, q, _ in todo] == ["surface", "number --flat", "sheets", "picture"] and not any("--turns" in q for _, q, _ in todo)


def test_a_scroll_without_a_published_prediction(monkeypatch):
    """Then it says which scan to take: one with maps of its layers, at the level nearest to 9 microns."""
    scans, maps = "PHercX/volumes/", "PHercX/representations/predictions/lasagna/"
    there = {scans: [scans[:-1], f"{scans}20250101000000-2.399um-0.2m-masked.zarr", f"{scans}20250101000000-2.399um-0.2m-masked{volume.FAST}", f"{scans}20260101000000-1.129um-0.2m-masked{volume.FAST}"],
             maps: [f"{maps}20250101000000-lasagna-L2"]}
    monkeypatch.setattr(volume, "list_prefixes", lambda prefix: there.get(prefix, []))
    monkeypatch.setattr(volume, "_height", lambda url, um: 8.0)
    assert volume.scan_to_take("PHercX") == f"{volume.BUCKET}/{scans}20250101000000-2.399um-0.2m-masked{volume.FAST}/2"
    del there[maps]
    with pytest.raises(SystemExit, match="unroll .*/20260101000000-1.129um-.*/3 FOLDER"):
        volume.published_surface("PHercX")
    with pytest.raises(SystemExit, match="no such scan"):
        volume.published_surface("PHercY")


def test_of_two_scans_the_better_one(monkeypatch):
    """A scroll that was predicted on two scans: the finest, at the level nearest to 9 microns; but not when it shows only a part of the scroll, or when it is the other one that has published
    maps of its layers."""
    sheets, scans, maps = (f"PHercX/{q}/" for q in ("representations/predictions/surfaces", "volumes", "representations/predictions/lasagna"))
    there = [f"{sheets}20250101000000-surface-20260413222639-surface-m7-L0-th0.2.zarr", f"{sheets}20260101000000-surface-20260203205514-surface-recto-2um-ps192-L0-th0.5.zarr",
             f"{scans}20250101000000-9.362um-1.2m-masked.zarr", f"{scans}20260101000000-2.399um-0.2m-masked.zarr"]
    high = {"20250101000000": 18.2, "20260101000000": 17.9}
    monkeypatch.setattr(volume, "list_prefixes", lambda prefix: [q for q in there if q.startswith(prefix)])
    monkeypatch.setattr(volume, "_height", lambda url, um: high[url.split("/")[-1][:14]])
    said, old, fine = [], f"{volume.BUCKET}/{there[0]}/0", f"{volume.BUCKET}/{there[1]}/2"
    assert volume.published_surface("PHercX", log=said.append) == fine and "--volume takes that of 20250101000000 (9.362 um, 18.2 cm" in said[0]
    assert volume.published_surface("PHercX", "20250101000000", said.append) == old and len(said) == 1
    assert volume.scan_to_take("PHercX") == f"{volume.BUCKET}/{there[3]}/2"
    high["20260101000000"] = 3.6
    assert volume.published_surface("PHercX") == old and volume.scan_to_take("PHercX") == f"{volume.BUCKET}/{there[2]}/0"
    high["20260101000000"] = 17.9
    there.append(f"{maps}20250101000000-lasagna-L0")
    assert volume.published_surface("PHercX") == old


def test_surface_marks_what_the_network_says(tmp_path):
    class Bright(torch.nn.Module):  # this one is wrong near the faces of its cube, and where there is nothing in it
        together, precision, seen = 3, torch.bfloat16, 0

        def prepare(self, x):
            assert x.shape[1:] == (1, 128, 128, 128)
            self.seen += len(x)
            return x / 255

        def forward(self, x):
            p = (x[:, 0] > 0.6).float()
            p[:, :5] = p[:, :, -5:] = 1
            p[x.flatten(1).std(1) < 5 / 255] = 1
            return p
    vol, axis, truth = spiral(shape=(150, 420, 420), holes=0, glued=0, loose=0)
    scan = np.where(vol > 0, 220, 90).astype(np.uint8)
    scan[:, :70] = 0  # no papyrus there
    scan[:, 300:, 300:] = np.random.default_rng(0).integers(47, 54, (150, 120, 120))  # nor there, but it is not cut away
    net = Bright()
    f = mark(scan, tmp_path / "s.zarr", z=(0, 100), net=net, log=quiet, air=8)
    a, one = open_volume(f), net.seen
    assert a.shape == vol.shape and a.box((112, 0, 0), vol.shape).max() == 0  # the second floor of cubes was not asked for
    assert (a.box((0, 0, 0), (112, 420, 420)) == np.where(scan[:112] > 200, 255, 0)).all()
    assert mark(scan, tmp_path / "s.zarr", z=(0, 100), net=net, log=quiet, air=8) == f and net.seen == one  # nothing is done twice
    assert surface.marked(f) == surface.marked(tmp_path / "s.zarr") == [(0, 112), (0, 448), (0, 448)] and surface.marked("https://b/x.zarr/0") is None  # so far ``number`` will go
    mark(scan, tmp_path / "s.zarr", net=net, log=quiet, air=8)
    assert net.seen > one and (a.box((0, 0, 0), vol.shape) == np.where(scan > 200, 255, 0)).all()
    even = np.random.default_rng(0).integers(47, 54, (240, 240, 240)).astype(np.uint8)  # in a scan that is not known this may be papyrus
    assert open_volume(mark(even, tmp_path / "t.zarr", *[(112, 224)] * 3, net=net, log=quiet)).box([112] * 3, [224] * 3).all()
    assert solve.LINES[made_of(f)["network"]] != solve.LINES[made_of("")["network"]]  # ``number`` will know where it comes from
    w = Wraps.compute(f, axis, processes=1, cache=None, log=quiet, sense=1, directions="")
    assert w.path == f and right(w, truth, w.main) > 0.97


def _papyrus(folder, faces, sheets=18, thick=16, n=500):
    """Sheets that lie on each other, all made of fibres along the wrap over upright ones, and surfaces on them: ``faces`` says how many sheets up each of them runs."""
    rng = np.random.default_rng(0)
    smooth = lambda: np.clip(120 + 30 * (lambda x: x / x.std())(gaussian_filter1d(rng.normal(size=n), 2)), 1, 255)
    vol = np.zeros((n, 30 + sheets * thick, n), np.uint8)
    for a in range(10, 10 + sheets * thick, thick):
        m = a + thick // 2
        vol[:, a:m], vol[:, m:a + thick] = smooth()[:, None, None], smooth()[None, None]
    z, x = np.meshgrid(np.arange(5, n - 5, 5.0), np.arange(5, n - 5, 5.0), indexing="ij")
    for w, k in enumerate(faces):
        g, turn = np.stack([x, np.full_like(x, 14 + k * thick), z], -1), w + 0.9 * x / n
        if w == 6:  # one that another program has written the other way round
            g, turn = g.swapaxes(0, 1), turn.T
        tifxyz.write(folder / "sheets" / f"w{w:03d}", g, 5, wrap=w)
        tifxyz.put(folder / "sheets" / f"w{w:03d}" / "turn.tif", turn)
    to_zarr(folder / "scan" / "0", vol, 100)
    return ["fibres", str(folder / "sheets"), "-o", str(folder / "map.png"), "--scan", str(folder / "scan" / "0")]


def test_the_fibres_tell_where_a_sheet_was_passed_over(tmp_path):
    cli.main(_papyrus(tmp_path, sorted([k for k in range(18) if k != 3] + [10.5])))  # wrap 2 comes to 3 past a sheet, 9 and 10 share one
    says = [tifffile.imread(tmp_path / "sheets" / f"w{w:03d}" / "between.tif") for w in range(17)]
    assert all(s.shape == (98, 98) and np.isfinite(s).mean() > 0.5 for s in says)
    share = np.array([[np.mean(s[np.isfinite(s)] == v) for v in (0.5, 1, 2)] for s in says])
    assert share[2, 2] > 0.9 and (share[[9, 10], 0] > 0.9).all()
    assert (np.delete(share[:, 1], [2, 9, 10]) > 0.95).all()
    assert cv2.imread(str(tmp_path / "map.png")) is not None
    places = json.loads((tmp_path / "map.json").read_text())["collections"]
    assert [len(c["points"]) for c in places.values()] == [1, 2]
    p = places["1"]["points"]["1"]["p"]
    assert abs(p[1] - (14 + 2 * 16)) < 3 and 100 < p[0] < 400 and 100 < p[2] < 400


@pytest.mark.parametrize("sense", [1, -1])
def test_the_fibres_tell_where_the_scroll_was_glued(tmp_path, monkeypatch, sense):
    """One sheet stuck on the next, with a rim that is all face, and the next one come apart: one line more, all the way round. Nobody has marked anything."""
    vol, scan, axis, looks, truth = glued(sense)
    monkeypatch.setattr(joints, "MICRONS", 25.0)  # a turn is 2 cm there, as in the core of a real one,
    monkeypatch.setattr(joints, "HIGH", 2.0)      # but it is a low one
    w = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=quiet)
    assert right(w, looks, w.main) > 0.95 and right(w, truth, w.main) < 0.8
    said, file, told, apart = [], tmp_path / "joints.npz", [], joints.apart
    monkeypatch.setattr(joints, "apart", lambda *a: told.append(a) or apart(*a))
    k = Wraps.compute(ArrayVolume(vol), axis, processes=1, cache=None, log=said.append, joints=file, scan=scan)
    assert right(k, truth, k.main) > 0.95, said
    (first, pairs, eyes, um, _), = told
    blind = np.cos(angle_of(first.centre[eyes["patch"]], first.axis)) > 0.3                  # no back is seen in two fifths of every turn: so many joints there are not
    eyes = {**eyes, "wave": np.where(blind[:, None] & (joints.DEPTHS > 1), 0, eyes["wave"]).astype(np.int8)}
    assert apart(first, pairs, eyes, um, said.append) is None and "nothing is changed" in said[-1], said[-1]
    with np.load(file) as z:
        seen = {q: z[q] for q in z.files}
    assert len(seen["patch"]) > 1000 and w.main[seen["patch"]].all()
    n = looks(w.centre[seen["patch"]])
    deep = lambda s: [seen["wave"][s][:, joints.DEPTHS == q].mean() / 127 for q in (2, 7)]
    assert deep(n == 3)[0] > 0.5 and deep(n == 3)[1] < -0.5                               # a face, and its back
    same = lambda a: all((a[q] == seen[q]).all() for q in ("patch", "wave", "light"))
    about, half = seen.pop("about"), seen["patch"] % 200 < 100
    for stopped in (dict(about=about, **{q: v[half] for q, v in seen.items()}), dict(about=[*about, 0], done=3, **seen)):  # on its way, as it is kept now and as 1.4.0 kept it
        np.savez(file, **stopped)
        assert same(joints.look(w, scan, file, 25.0, quiet))
    other = Wraps(**{**w.__dict__, "main": w.main & (np.arange(len(w.main)) % 2 > 0)})      # other numbers, as with windings that people gave: nothing is asked again, and nothing is lost
    assert (joints.look(other, None, file, 25.0, quiet)["patch"] % 2).all() and same(joints.look(w, None, file, 25.0, quiet))
    with pytest.raises(SystemExit, match="another region"):
        joints.look(Wraps(**{**w.__dict__, "K": w.K + 1}), scan, file, 25.0, quiet)
    far = joints.core(w, 50.0)                                                               # where a turn is longer than a few joints, nothing is asked
    some = joints.look(w, scan, um=50.0, log=quiet)["patch"]
    assert w.wrap[w.main].min() < far < w.wrap[w.main].max() and len(some) < len(seen["patch"]) and w.wrap[some].max() <= far + 1.5
    assert joints.core(w, 500.0) is None and joints.apart(w, {}, joints.look(w, scan, um=500.0, log=quiet), 500.0, quiet) is None
    monkeypatch.setattr(joints, "HIGH", 4.0)                                                  # nor in a slab where a rim cannot be told from a gap between two fibres
    low = joints.look(w, scan, um=25.0, log=quiet)
    assert joints.core(w, 25.0) is None and not len(low["patch"]) and joints.apart(w, {}, low, 25.0, said.append) is None and "mm high" in said[-1]


def test_surfaces_that_float_between_the_sheets_are_not_judged(tmp_path):
    with pytest.raises(SystemExit, match="nothing is said about these surfaces"):  # four sheets for every three surfaces, shared out evenly: no step has two
        cli.main(_papyrus(tmp_path, np.arange(0, 17, 4 / 3)))
    assert not (tmp_path / "map.png").exists()


def test_a_contact_between_two_sheets_is_doubted():
    y, x, s = (q.ravel() for q in np.meshgrid(range(6), range(6), range(2), indexing="ij"))  # two flat sheets, six voxels from one another
    at = {k: i for i, k in enumerate(zip(y, x, s))}
    good = [(i, at[q]) for (a, b, c), i in at.items() for q in ((a + 1, b, c), (a, b + 1, c)) if q in at]
    a, b = np.array([*good, (at[2, 2, 0], at[2, 3, 1])]).T  # the last one goes from one sheet to the other
    d = dict(K=((x + (y << 10)).astype(np.int64) << 8) + s, centre=np.stack([10 + 6 * s, 32 * y + 16, 32 * x + 16], 1).astype(np.float32),
             normal=np.tile(np.float32([1, 0, 0]), (len(x), 1)), size=np.full(len(x), 1000, np.float32), ca=a, cb=b, cn=np.r_[np.full(len(good), 90), 10])
    for more in ({}, dict(crowd=np.full(len(a), 1 / 6, np.float32)), dict(crowd=np.r_[np.full(len(good), 1 / 6), 0].astype(np.float32))):  # the last: not known right there
        w = solve.seams({**d, **more})
        assert w[:-1].min() > 0.9 and w[-1] < 0.3


def test_surfaces_that_go_on_past_their_turn(tmp_path):
    y, x = np.meshgrid(np.arange(40) * 5.0, np.arange(60) * 5.0, indexing="ij")
    for k, v in dict(x=x + 1, y=y + 1, z=np.full(x.shape, 9.0), turn=np.where(x < 200, 3.4, 4.1), sure=np.full(x.shape, 51)).items():
        tifffile.imwrite(tmp_path / f"{k}.tif", v.astype(np.float32))
    (tmp_path / "meta.json").write_text(json.dumps(dict(scale=[0.2, 0.2], turn=7, winding=3)))
    r = surfaces(tmp_path, (0, 0, 0), (99, 999, 999))
    assert len(r["p"]) and (r["n"] == 7).all() and r["p"][:, 2].max() < 202 and np.allclose(r["sure"], 0.2)


def test_close_sheets_are_looked_at_enlarged(tmp_path):
    class Large(torch.nn.Module):  # sees nothing at the size of the scan, and everything when it is enlarged
        together, precision, seen = 2, torch.bfloat16, 0

        def prepare(self, x):
            self.seen += x.shape[1:] == (1, 192, 192, 192)
            return x / 255

        def forward(self, x):
            return ((x[:, 0] > 0.7) & (x.shape[-1] == 192)).float()
    vol, axis, truth = spiral(shape=(112, 420, 420), holes=0, glued=0, loose=0)  # the sheets are 13 voxels apart
    scan, maps = np.where(vol > 0, 255, 90).astype(np.uint8), directions(truth.phase, vol.shape, tmp_path)
    for close, again in ((10, False), (16, True)):
        net = Large()
        a = open_volume(mark(scan, tmp_path / f"{close}.zarr", net=net, log=quiet, close=close, directions=maps)).box((0, 0, 0), vol.shape) > 0
        assert again == (net.seen > 0) and (a[vol > 0].mean() > 0.95 and a[vol == 0].mean() < 0.05 if again else not a.any())


def test_an_older_graphics_card_gets_the_numbers_that_it_has(monkeypatch):
    from axwraps.sheetnet import SheetNet
    net = SheetNet.__new__(SheetNet)
    for card, major, there, numbers in ((False, 0, None, torch.bfloat16), (True, 7, None, torch.float16), (True, 8, None, torch.bfloat16), (True, 0, "7.1", torch.bfloat16)):
        monkeypatch.setattr(torch.cuda, "is_available", lambda: card)
        monkeypatch.setattr(torch.cuda, "get_device_properties", lambda i: SimpleNamespace(major=major))
        monkeypatch.setattr(torch.version, "hip", there)
        assert net.precision is numbers


def test_the_networks_leave_what_they_are_given():
    """They write over what they have made themselves, to save memory, but never over the crop; and the same crop is the same answer."""
    from axwraps.sheetnet import SheetNet
    from axwraps.turnnet import TurnNet
    torch.manual_seed(0)
    for net in (SheetNet().eval(), TurnNet().eval()):
        x = torch.rand(1, 1, 32, 32, 32) * 255
        before = x.clone()
        with torch.inference_mode():
            a, b = (q[0] if isinstance(q, tuple) else q for q in (net(x), net(x)))
        assert torch.equal(x, before) and torch.equal(a, b) and a.isfinite().all()


def test_a_file_in_use_is_left_for_later(tmp_path, monkeypatch):
    from pathlib import Path
    from axwraps.surface import _drop
    a, b, said, unlink = tmp_path / "a", tmp_path / "b", [], Path.unlink
    a.touch()
    b.touch()

    def windows(f, *q, **k):
        if f == a:
            raise PermissionError(13, "in use")
        unlink(f, *q, **k)
    monkeypatch.setattr(Path, "unlink", windows)
    _drop(a, b, log=said.append)
    assert a.exists() and not b.exists() and len(said) == 1 and str(a) in said[0]


def test_what_another_process_is_just_putting_there_is_made_again(tmp_path, monkeypatch):
    """Windows does not let anybody read a file at the moment in which it gets its name."""
    from pathlib import Path
    from axwraps import region
    vol = spiral()[0]
    to_zarr(tmp_path / "scan", vol)
    v = volume.Volume(str(tmp_path / "scan"))
    v.cache = tmp_path / "kept"  # as if it came over the network
    region._start(ArrayVolume(vol), 0, tmp_path / "blocks")
    first, block = v.box((0, 0, 0), vol.shape), region._block((0, 0, 0))
    assert (first == vol).all() and any((tmp_path / "kept").iterdir()) and any((tmp_path / "blocks").iterdir())
    tried = []

    def busy(f, *_, **k):
        tried.append(str(f))
        raise PermissionError(13, "in use")
    read = Path.read_bytes
    monkeypatch.setattr(Path, "read_bytes", lambda f: busy(f) if "kept" in str(f) else read(f))
    monkeypatch.setattr(region.np, "load", busy)
    again = region._block((0, 0, 0))
    assert (v.box((0, 0, 0), vol.shape) == vol).all() and all((again[k] == q).all() for k, q in block.items())
    assert any("kept" in q for q in tried) and any("blocks" in q for q in tried)


def test_what_compiling_a_network_needs_is_said_once(monkeypatch, tmp_path):
    from axwraps import sheetnet
    for triton in (None, "here"):
        said = []
        with monkeypatch.context() as m:
            m.setattr(sheetnet.os, "name", "nt")
            m.setattr(sheetnet.importlib.util, "find_spec", lambda _: triton)
            m.delenv("TORCH_COMPILE_DISABLE", raising=False)
            assert [sheetnet._compiles(said.append) for _ in range(2)] == [bool(triton)] * 2
        assert "".join(said).count("triton-windows") == len(said) == (not triton)
    if os.name == "nt":
        return
    for name in ("CPATH", "CC", "TORCH_COMPILE_DISABLE"):
        monkeypatch.delenv(name, raising=False)
    (tmp_path / "Python.h").touch()
    for compiler, headers, word in ((None, tmp_path, "compiler"), ("gcc", tmp_path / "none", "headers"), ("gcc", tmp_path, "")):
        said = []
        monkeypatch.setattr(sheetnet.shutil, "which", lambda _: compiler)
        monkeypatch.setattr(sheetnet.sysconfig, "get_path", lambda _: str(headers))
        monkeypatch.setattr(sheetnet.sysconfig, "get_config_var", lambda _: None)
        assert [sheetnet._compiles(said.append) for _ in range(2)] == [not word] * 2 and len(said) == bool(word) and word in "".join(said)


class Counts(torch.nn.Module):
    """It knows the turn of every voxel, but starts anywhere and counts inwards."""
    side, precision, seen = 192, torch.bfloat16, 0

    def forward(self, x):
        assert x.shape == (1, 1, 192, 192, 192)
        self.seen += 1
        t = 3.0 + self.seen - torch.nn.functional.avg_pool3d(x, 2) / 10
        return t, torch.ones_like(t)


def test_where_the_sheets_have_room_the_scan_is_not_enlarged(tmp_path):
    vol, axis, truth = spiral(holes=0, glued=0, loose=0, pitch=16.0, shape=(120, 560, 560))
    p = np.argwhere(vol)
    vol[tuple(p[truth(p) == 6].T)] = 0  # a turn is missing all the way round
    z, y, x = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in vol.shape), indexing="ij")
    scan = np.clip(np.round(20 + 10 * truth.phase(z, y, x)), 1, 255).astype(np.uint8)
    d, depth = relations(ArrayVolume(vol), *((0, n) for n in vol.shape), processes=1, cache=None, log=quiet)
    d["bend"] = bends(d)
    d = orient(d, axis, depth, quiet)
    plain, t = Wraps.solved(d, axis, None, ArrayVolume(vol), log=quiet), truth(d["centre"])
    assert turns.roomy(d).mean() > 0.95 and not turns.close(d).any()
    net, some = Counts(), {2.0: t > 9, 1.0: turns.roomy(d)}
    near = turns.ask(d, scan, tmp_path / "said.npz", some=some[2.0], layers=1, net=net, log=quiet)
    said = turns.ask(d, scan, tmp_path / "said.npz", some={1.0: some[1.0]}, layers=1, net=net, log=quiet)
    assert (near["zoom"] == 2).all() and (said["zoom"] == 1).all() and net.seen == len(near["zoom"]) + len(said["zoom"])
    both = turns.ask(d, scan, tmp_path / "said.npz", some=some, layers=1, net=net, log=quiet)  # all of it is in the file: nothing is asked twice
    assert net.seen == len(both["zoom"]) == both["cube"].max() + 1 and len(both["patch"]) == len(near["patch"]) + len(said["patch"])
    for q in (said, both):
        again = Wraps.solved(d, axis, None, ArrayVolume(vol), log=quiet, more=turns.relations(d, q, log=quiet))
        assert right(plain, truth, plain.main) < 0.9 < 0.97 < right(again, truth, again.main)
    # where the scroll has a map of the density of its sheets, the network has to count as many turns as the map; and with the scan enlarged, not more
    dense, contacts = np.float32(turns.SHEET * np.abs(t[d["nb"]] - t[d["na"]])), (solve.seams(d) > turns.SEAM).sum()
    n, m = (len(turns.relations(d, q, log=quiet)[0]) for q in (said, near))
    assert len(turns.relations({**d, "turns": dense}, said, log=quiet)[0]) == n and len(turns.relations({**d, "turns": 1.5 * dense}, said, log=quiet)[0]) <= contacts < n / 2
    assert len(turns.relations({**d, "turns": 1.5 * dense}, near, log=quiet)[0]) == m and len(turns.relations({**d, "turns": 0.7 * dense}, near, log=quiet)[0]) <= contacts < m
    assert len(turns.relations({**d, "turns": 0.7 * dense}, near, most=np.inf, log=quiet)[0]) == m  # (only with the marks of ``surface``)
    assert all(len(turns.relations({**d, "turns": q}, said, log=quiet)[0]) == n for q in (0.7 * dense, 0 * dense - 1))


def test_a_network_that_counts_gives_back_a_lost_turn(tmp_path):
    vol, axis, truth = spiral(holes=0, glued=0, loose=0, pitch=11.0, shape=(120, 440, 440))
    p = np.argwhere(vol)
    vol[tuple(p[truth(p) == 6].T)] = 0  # a whole turn is missing: the 7th line comes right after the 5th all the way round, and nothing says so
    z, y, x = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in vol.shape), indexing="ij")
    scan = np.clip(np.round(20 + 10 * truth.phase(z, y, x)), 1, 255).astype(np.uint8)
    d, depth = relations(ArrayVolume(vol), *((0, n) for n in vol.shape), processes=1, cache=None, log=quiet)
    d["bend"] = bends(d)
    d = orient(d, axis, depth, quiet)
    plain = Wraps.solved(d, axis, None, ArrayVolume(vol), log=quiet)
    net = Counts()
    said = turns.ask(d, scan, tmp_path / "said.npz", layers=1, net=net, log=quiet)
    i, j, n, w = turns.relations(d, said, log=quiet)
    t = truth(d["centre"])
    assert len(i) > 1000 and (t[j] - t[i] == n).mean() > 0.99
    again = Wraps.solved(d, axis, None, ArrayVolume(vol), log=quiet, more=(i, j, n, w))
    assert right(plain, truth, plain.main) < 0.9 < 0.97 < right(again, truth, again.main)
    far, m = turns.outside(plain, 3), plain.main  # it is not asked in the core; and a piece that does not reach the axis has none
    core, out = far[m & (t < t[m].min() + 2)], far[m & (t > t[m].min() + 5)]
    assert core.mean() < 0.02 and out.mean() > 0.98 and turns.outside(plain, 3, near=0.0).all()
    one = net.seen
    assert (turns.ask(d, scan, tmp_path / "said.npz", layers=1, net=net, log=quiet)["patch"] == said["patch"]).all() and net.seen == one  # nothing is asked twice
    less = turns.ask(d, scan, tmp_path / "said.npz", some=turns.close(d) & (t > 5), layers=1, net=net, log=quiet)  # of what is kept, only what is asked for
    assert 0 < len(less["origin"]) < len(said["origin"]) and set(less["patch"]) < set(said["patch"]) and less["cube"].max() == len(less["origin"]) - 1 and net.seen == one
    with pytest.raises(SystemExit):  # and never the answers about other patches
        turns.ask({**d, "K": d["K"] + 1}, scan, tmp_path / "said.npz", layers=1, net=net, log=quiet)
