import json

import numpy as np
import pytest
from synthetic import spiral, stack

from vesuvius_wraps import Axis, Wraps, export, patches, tifxyz
from vesuvius_wraps.axis import estimate
from vesuvius_wraps.check import check
from vesuvius_wraps.join import join
from vesuvius_wraps.sheets import build
from vesuvius_wraps.volume import ArrayVolume

quiet = lambda *_: None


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


def test_every_wrap_gets_its_number(solved):
    sense, vol, axis, truth, w = solved
    assert w.main.mean() > 0.95
    assert right(w, truth, w.main) > 0.97
    assert right(w, truth, w.main & (w.confidence > 0.9)) > 0.985


def test_numbers_at_points(solved):
    sense, vol, axis, truth, w = solved
    p = np.argwhere(vol)[::501].astype(float)
    n, dist, which = w.at(p + 0.3)
    s = n > -9999
    assert s.mean() > 0.9 and dist[s].max() <= 5
    d = n[s] - truth(p[s])
    assert (d == np.bincount(d - d.min()).argmax() + d.min()).mean() > 0.95


def test_round_trip(solved, tmp_path):
    w = solved[4]
    w.save(tmp_path / "w.npz")
    v = Wraps.load(tmp_path / "w.npz")
    assert (v.wrap == w.wrap).all() and v.sense == w.sense and np.allclose(v.axis.x, w.axis.x)


def test_axis_file(tmp_path):
    a = Axis([(0, 10, 20), (100, 30, 40)])
    a.save(tmp_path / "umbilicus.json")
    assert json.loads((tmp_path / "umbilicus.json").read_text())["control_points"][0] == {"z": 0.0, "y": 20.0, "x": 10.0}
    assert Axis.load(tmp_path / "umbilicus.json")(50) == (20, 30)


def test_sheets_follow_one_wrap_and_check_sees_a_jump(solved, tmp_path):
    sense, vol, axis, truth, w = solved
    s = w.main
    shift = np.round(np.median(w.wrap[s] - truth(w.centre[s]))).astype(int)
    folder = build(w, tmp_path / "sheets", which=[8 + shift, 9 + shift], processes=1, at_once=1, log=quiet)
    for f, wrap in zip(folder, (8, 9)):
        G, step = tifxyz.read(f)
        ok = np.isfinite(G).all(-1)
        P = G[ok][:, ::-1]
        assert abs(step - 10) < 1e-3 and ok.sum() > 2000
        # the sheet passes through the +-180 degree line nowhere (it is one turn), so a single number is right everywhere
        assert (truth(P) == wrap).mean() > 0.97
        d = np.linalg.norm(np.diff(G, axis=1), axis=-1)
        assert abs(np.nanmedian(d) - 10) < 0.5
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


def test_axis_is_found(solved):
    sense, vol, axis, truth, w = solved
    a = estimate(ArrayVolume(vol), 0, len(vol), slices=3, log=quiet)
    for z in (32, 128, 224):
        assert np.hypot(*np.subtract(a(z), axis(z))) < 13  # less than one wrap


def test_solid_blocks_are_not_papyrus():
    cells = np.array([[5, 5, 5], [5, 5, 6], [5, 5, 7], [5, 6, 6], [9, 9, 9]])
    size = np.array([32**3, 3000, 3000, -500, 32**3 // 2])
    assert patches.in_solid(cells, size).tolist() == [True, True, False, True, False]


def test_flat_pieces():
    vol, truth = stack()
    w = Wraps.compute(ArrayVolume(vol), flat=True, processes=1, cache=None, log=quiet)
    assert right(w, lambda p: -truth(p), w.main) > 0.98  # outwards, away from the axis, is towards smaller y here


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
