"""Made-up scrolls with a known answer: a deformed spiral with holes, glued sheets and loose fragments, and a stack of wavy layers."""
import numpy as np

from vesuvius_wraps import Axis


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
    return vol, ax, truth


def stack(shape=(256, 320, 512), pitch=14.0, layers=12):
    """A flat piece: wavy layers on top of each other. Returns (uint8 surface prediction, truth)."""
    z, y, x = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in shape), indexing="ij")

    def level(z, y, x):
        return (y - 70 - 22 * np.sin(x / 90 + z / 400) - 0.12 * x) / pitch
    p = level(z, y, x)
    vol = ((np.abs(p - np.round(p)) * pitch < 1.6) & (p > -0.4) & (p < layers - 0.6)).astype(np.uint8)
    vol[96:140, :, 200:236] = 0  # missing prediction across the whole stack
    return vol, lambda q: np.round(level(q[:, 0], q[:, 1], q[:, 2])).astype(int)
