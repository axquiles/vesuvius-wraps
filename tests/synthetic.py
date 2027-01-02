"""Made-up scrolls with a known answer: a deformed spiral with holes, glued sheets and loose fragments, a spiral crushed flat and bent, and a
stack of wavy layers."""
import json

import numpy as np

from axwraps import Axis


def spiral(sense=1, shape=(256, 640, 640), pitch=13.0, r0=70.0, holes=60, glued=6, loose=12, seed=0):
    """Returns (uint8 surface prediction, axis, truth): ``truth(points)`` is the wrap number of points (z, y, x)."""
    rng = np.random.default_rng(seed)
    nz, ny, nx = shape
    ax = Axis([(0, nx / 2 - 12, ny / 2 + 5), (nz, nx / 2 + 12, ny / 2 - 5)])

    def phase(z, y, x):
        cx, cy = ax(z)
        dx, dy = x - cx, y - cy
        r, a = np.hypot(dx, dy), np.arctan2(dx, -dy)
        dent = 1 + 0.10 * np.cos(2 * a + 0.004 * z) + 0.05 * np.cos(3 * a - 1) + 0.03 * np.sin(5 * a + 0.01 * z)
        return (r / dent - r0) / pitch - sense * a / (2 * np.pi), r, a

    vol = np.zeros(shape, np.uint8)
    yy, xx = np.meshgrid(np.arange(ny, dtype=np.float32), np.arange(nx, dtype=np.float32), indexing="ij")
    for z in range(nz):
        p, r, a = phase(float(z), yy, xx)
        q = np.round(p)
        vol[z] = (np.abs(p - q) * pitch < 1.6) & (p > -0.4) & (r < min(ny, nx) / 2 - 12)
    P = np.argwhere(vol)[::97]
    for c in P[rng.integers(0, len(P), holes)]:  # missing prediction
        s = tuple(slice(max(0, i - h), i + h) for i, h in zip(c, rng.integers(10, 38, 3)))
        vol[s] = 0
    for c in P[rng.integers(0, len(P), glued)]:  # neighbouring sheets fused into one blob
        s = tuple(slice(max(0, i - 9), i + 9) for i in c)
        vol[s] = 1
    for c in P[rng.integers(0, len(P), loose)]:  # a loose layer half way between two sheets
        z, y, x = c
        s = tuple(slice(max(0, i - 24), i + 24) for i in c)
        g = np.stack(np.meshgrid(*(np.arange(q.start, min(q.stop, n)) for q, n in zip(s, shape)), indexing="ij"), -1).astype(np.float32)
        f = phase(g[..., 0], g[..., 1], g[..., 2])[0]
        k = np.floor(phase(float(z), float(y), float(x))[0]) + 0.5
        vol[s] |= (np.abs(f - k) * pitch < 1.2)

    def truth(p):
        p = np.asarray(p, float)
        return np.round(phase(p[:, 0], p[:, 1], p[:, 2])[0]).astype(int)
    truth.phase = lambda z, y, x: phase(z, y, x)[0]
    return vol, ax, truth


def glued(sense=1, shape=(128, 448, 448), pitch=13.0, r0=70.0, at=5, seed=0):
    """A scroll that was glued near its core, and its scan. Every sheet has a face, whose fibres run along the wrap, and a back, where they stand up. In wrap ``at`` one sheet ends and the next begins: over
    half a turn the two lie on each other, and the end of the first is all face; over the other half the new one has come apart into its face and its back. So there is one line more, all the way round.
    Returns (uint8 surface prediction, uint8 scan, axis, looks, truth): ``looks(points)`` is the wrap as the lines go on, ``truth(points)`` the real one."""
    rng = np.random.default_rng(seed)
    nz, ny, nx = shape
    ax = Axis([(0, nx / 2, ny / 2), (nz, nx / 2, ny / 2)])
    yy, xx = np.meshgrid(np.arange(ny, dtype=np.float64), np.arange(nx, dtype=np.float64), indexing="ij")

    def places(y, x):  # how far out, in wraps, evenly; the part of the turn, from -0.5 to 0.5; the distance to the axis
        dx, dy = x - nx / 2, y - ny / 2
        r, a = np.hypot(dx, dy), np.arctan2(dx, -dy)
        return (r / (1 + 0.04 * np.cos(2 * a) + 0.02 * np.sin(3 * a)) - r0) / pitch, sense * a / (2 * np.pi), r
    e, t, r = places(yy, xx)
    wrap, inside = np.round(e - t), (e - t > -0.4) & (r < min(ny, nx) / 2 - 10)
    line = (np.abs(e - t - wrap) * pitch < 1.6) & inside
    here, seam = t * 2 * np.pi * r, ((t % 1) - 0.5) * 2 * np.pi * r  # voxels along the wrap, from where the first sheet ends and from where the second begins
    line &= ~((wrap == at) & (np.abs(here) < 9)) & ~((np.abs(e - at - 0.5) < 0.3) & (np.abs(seam) < 9))                          # no line goes from the one to the other;
    line &= ~((wrap == at + 1) & (here > 0) & (here < 24)) & ~((np.abs(e - at - 1.5) < 0.3) & (seam < 0) & (seam > -24))         # that of the back begins and ends by itself,
    line |= (np.abs(here) < 30) & (np.abs(e - t - at - 1 + (here + 30) / 60) * pitch < 1.6)                                      # and that of the face goes on, in from where it was,
    line |= (np.abs(seam) < 30) & (np.abs(e - at - 0.5 - seam / (2 * np.pi * np.maximum(r, 1)) - (seam + 30) / 60) * pitch < 1.6)               # and out again
    own = np.floor(e - t + 0.1)
    deep = (e - t - own) * pitch  # voxels behind the face
    face, back = (deep < 5) & inside, (deep >= 5) & (deep < 10) & inside & ~(own == at)
    alone = (own == at + 1) & (t > 0)  # the back that came away
    face, back = face & ~alone, (back & ~alone) | (alone & (deep < 5) & inside)
    smooth = lambda n: (lambda q: q / q.std())(np.convolve(rng.normal(size=n + 20), np.exp(-np.arange(-10, 11) ** 2 / 8), "same")[10:-10])
    upright = 125 + 30 * smooth(20000)[((t + 0.5) * 2 * np.pi * (r0 + own * pitch) + 997 * own).astype(int) % 20000]  # the same all the way through the back
    lying = 125 + 30 * np.stack([smooth(nz) for _ in range(40)])
    scan = np.where(back, upright, 20)[None] + rng.normal(0, 3, shape)
    k = own.astype(int) % 40
    for z in range(nz):
        scan[z][face] = lying[k[face], z] + rng.normal(0, 3, face.sum())
    return np.repeat(line[None], nz, 0).astype(np.uint8), np.clip(scan, 1, 255).astype(np.uint8), ax, lambda p: _wrap(places, p), lambda p: (lambda n: n - (n > at))(_wrap(places, p))


def _wrap(places, p):
    e, t, _ = places(np.asarray(p, float)[:, 1], np.asarray(p, float)[:, 2])
    return np.round(e - t).astype(int)


def to_zarr(folder, v, chunk=32):
    """Write an array the way the published volumes are: chunks of ``chunk`` voxels, without compression."""
    folder.mkdir(parents=True)
    v = np.pad(v, [(0, -n % chunk) for n in v.shape])
    (folder / ".zarray").write_text(json.dumps(dict(zarr_format=2, shape=v.shape, chunks=[chunk] * 3, dtype="|u1", compressor=None, fill_value=0, order="C", filters=None, dimension_separator="/")))
    for i, j, k in np.ndindex(*(n // chunk for n in v.shape)):
        (folder / str(i) / str(j)).mkdir(parents=True, exist_ok=True)
        (folder / str(i) / str(j) / str(k)).write_bytes(v[i * chunk:(i + 1) * chunk, j * chunk:(j + 1) * chunk, k * chunk:(k + 1) * chunk].tobytes())


def directions(phase, shape, folder, cell=4, chunk=32):
    """The maps of a made-up scroll, written the way the published ones are: the direction across the layers, and how many there are per voxel.
    Returns the path to give."""
    n = [-(-s // (cell * chunk)) * chunk for s in shape]
    p = np.meshgrid(*(np.arange(k) * cell + (cell - 1) / 2 for k in n), indexing="ij")
    g = np.stack([np.angle(np.exp(2j * np.pi * (phase(*(a + h for a, h in zip(p, s))) - phase(*(a - h for a, h in zip(p, s)))))) for s in np.eye(3) / 2])
    size = np.linalg.norm(g, axis=0)
    g *= np.where(g[0] < 0, -1, 1) / size
    for name, v in (("nx", 128 + 127 * g[2]), ("ny", 128 + 127 * g[1]), ("grad_mag", 1000 * size / (2 * np.pi))):
        to_zarr(folder / f"{name}.zarr" / "2", np.clip(np.round(v), 0, 255).astype(np.uint8), chunk)
    f = folder / "scroll.lasagna.json"
    f.write_text(json.dumps(dict(grad_mag_encode_scale=1000, groups={k: dict(zarr=f"{k}.zarr/2", scaledown=int(np.log2(cell))) for k in ("nx", "ny", "grad_mag")})))
    return f


def stack(shape=(256, 320, 512), pitch=14.0, layers=12):
    """A flat piece: wavy layers on top of each other. Returns (uint8 surface prediction, truth)."""
    z, y, x = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in shape), indexing="ij")

    def level(z, y, x):
        return (y - 70 - 22 * np.sin(x / 90 + z / 400) - 0.12 * x) / pitch
    p = level(z, y, x)
    vol = ((np.abs(p - np.round(p)) * pitch < 1.6) & (p > -0.4) & (p < layers - 0.6)).astype(np.uint8)
    vol[96:140, :, 200:236] = 0  # missing prediction across the whole stack
    return vol, lambda q: np.round(level(q[:, 0], q[:, 1], q[:, 2])).astype(int)


def crushed(shape=(256, 320, 512), pitch=11.0, flat=0.36, bend=190.0, wraps=8, seed=0):
    """A spiral crushed to a third of its height and then bent like a horseshoe: seen from its axis, most sheets run along the radius
    somewhere and many are met more than once. Returns (uint8 surface prediction, axis, truth, points): ``points(wrap)`` are places on it."""
    nz, ny, nx = shape
    ax = Axis([(0, nx / 2, 180), (nz, nx / 2, 180)])

    def place(z, y, x):  # back to the round spiral
        dx, dy = x - nx / 2, y - 180 + bend
        a = np.arctan2(dx, dy)
        return (np.hypot(dx, dy) - bend) / flat, a * bend

    def phase(z, y, x):
        v, u = place(z, y, x)
        return (np.hypot(u, v) - 26) / (pitch / flat) - np.arctan2(u, -v) / (2 * np.pi)
    yy, xx = np.meshgrid(np.arange(ny, dtype=np.float64), np.arange(nx, dtype=np.float64), indexing="ij")
    p = phase(0, yy, xx)
    q = np.round(p)
    g = np.hypot(*(np.angle(np.exp(2j * np.pi * (phase(0, yy + dy, xx + dx) - phase(0, yy - dy, xx - dx)))) / (2 * np.pi) for dy, dx in ((0.5, 0), (0, 0.5))))
    inside = np.abs(np.arctan2(xx - nx / 2, yy - 180 + bend)) < 2.6
    one = ((np.abs(p - q) < 1.6 * g) & (p > -0.4) & (p < wraps - 0.4) & inside).astype(np.uint8)
    vol = np.repeat(one[None], nz, 0)
    rng = np.random.default_rng(seed)
    P = np.argwhere(vol)[::97]
    for c in P[rng.integers(0, len(P), 25)]:  # missing prediction
        vol[tuple(slice(max(0, i - h), i + h) for i, h in zip(c, rng.integers(8, 22, 3)))] = 0
    yx = np.argwhere(one)
    num = q[yx[:, 0], yx[:, 1]].astype(int)

    def points(n):
        s = yx[num == n].astype(float)
        return np.concatenate([np.full((len(s), 1), nz / 2), s], 1)
    return vol, ax, lambda r: np.round(phase(*np.asarray(r, float).T)).astype(int), points
