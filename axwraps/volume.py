"""Reading boxes of voxels from OME-Zarr volumes, local or remote.

Three layouts are supported, which covers everything the Vesuvius Challenge bucket serves today:

* zarr v2, raw or numcodecs-compressed chunks (the regular ``*.ome.zarr`` / ``*.zarr`` volumes),
* zarr v3 with sharding and ``vc-delta3d`` inner chunks (the ``*-fast-q1-c64-v0.3.2.vcd3d.zarr`` copies: the same
  voxels in 5-100x fewer bytes),
* a NumPy array in memory (tests, or your own surface prediction).
"""
from __future__ import annotations

import json
import os
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

BUCKET = "https://vesuvius-challenge-open-data.s3.amazonaws.com"
FAST = "-fast-q1-c64-v0.3.2.vcd3d.zarr"
_BEFORE = Path.home() / ".cache" / "vesuvius-wraps"  # the name of this program until 1.1.0: what was downloaded then is still used
CACHE = Path(os.environ.get("AXWRAPS_CACHE") or os.environ.get("VESUVIUS_WRAPS_CACHE") or (_BEFORE if _BEFORE.exists() else Path.home() / ".cache" / "axwraps"))


def _http(connections=32):
    import urllib3
    # a connection that goes quiet is dropped and asked for again; without a limit it would be waited for for ever
    return urllib3.PoolManager(maxsize=connections, timeout=urllib3.Timeout(connect=10, read=60),
                               retries=urllib3.Retry(10, backoff_factor=0.5, backoff_max=30, status_forcelist=(429, 500, 502, 503, 504)))


def _listing(prefix: str) -> str:
    return _http().request("GET", f"{BUCKET}/?list-type=2&delimiter=/&prefix={prefix}").data.decode()


def list_prefixes(prefix: str) -> list[str]:
    """Folder names directly under ``prefix`` in the public bucket."""
    return re.findall(r"<Prefix>([^<]+)/</Prefix>", _listing(prefix))


def list_files(prefix: str) -> list[str]:
    """Files directly under ``prefix`` in the public bucket."""
    return re.findall(r"<Key>([^<]+)</Key>", _listing(prefix))


def fetch(path: str) -> bytes:
    """A small file, from a path or a URL."""
    if not str(path).startswith("http"):
        return Path(path).read_bytes()
    r = _http().request("GET", path)
    if r.status != 200:
        raise OSError(f"{path}: HTTP {r.status}")
    return r.data


class ArrayVolume:
    """A volume that is already in memory; same interface as :class:`Volume`."""

    def __init__(self, array: np.ndarray, origin=(0, 0, 0)):
        self.array, self.origin = array, np.asarray(origin, int)
        self.shape = tuple(int(o + s) for o, s in zip(origin, array.shape))

    def box(self, lo, hi) -> np.ndarray:
        out = np.zeros([int(b - a) for a, b in zip(lo, hi)], self.array.dtype)
        a = np.maximum(np.asarray(lo) - self.origin, 0)
        b = np.minimum(np.asarray(hi) - self.origin, self.array.shape)
        if (b > a).all():
            d = a + self.origin - np.asarray(lo)
            out[tuple(slice(p, p + q) for p, q in zip(d, b - a))] = self.array[tuple(slice(p, q) for p, q in zip(a, b))]
        return out


def in_place(new: Path, f: Path):
    """Give a file its name once it is whole. Two processes can come with the same one, and Windows does not let go of a file that another one is reading: then that one stays."""
    try:
        new.replace(f)
    except PermissionError:
        new.unlink(missing_ok=True)
        if not f.exists():
            raise


class Volume:
    """One resolution level of a zarr volume: ``Volume(".../something.zarr/0").box(lo, hi)`` -> uint8 ``[z, y, x]``.

    Chunks fetched over HTTP are kept (still compressed) under ``CACHE`` so that a second run needs no network.
    """

    def __init__(self, path: str, cache: Path | None = CACHE, threads: int = 24):
        self.path = str(path).rstrip("/")
        self.remote = self.path.startswith("http")
        self.http = _http(threads) if self.remote else None
        self.cache = None if cache is None or not self.remote else Path(cache) / "chunks" / re.sub(r"[^\w.-]+", "_", self.path.removeprefix(BUCKET + "/"))
        self.pool = ThreadPoolExecutor(threads)
        self.lock, self.downloaded = threading.Lock(), 0
        self.index: dict = {}
        v3 = self._read("zarr.json")
        if v3 is not None:
            meta = json.loads(v3)
            shard = meta["codecs"][0]["configuration"]
            assert meta["data_type"] == "uint8" and shard["index_location"] == "end", "unsupported zarr v3 layout"
            assert shard["codecs"][-1]["name"] == "vc-delta3d", f"unsupported codec {shard['codecs'][-1]['name']}"
            from vc_delta3d import Delta3D
            self.decode = Delta3D().decode
            self.shape = tuple(meta["shape"])
            self.chunk = shard["chunk_shape"][0]
            self.shard = meta["chunk_grid"]["configuration"]["chunk_shape"][0]
        else:
            raw = self._read(".zarray")
            if raw is None:
                raise FileNotFoundError(f"no zarr level at {self.path}")
            meta = json.loads(raw)
            assert len(set(meta["chunks"])) == 1 and meta["dtype"] in ("|u1", "uint8"), "only cubic uint8 chunks are supported"
            codec = meta["compressor"]
            if codec:
                import numcodecs
                self.decode = numcodecs.get_codec(codec).decode
            else:
                self.decode = lambda b: b
            self.shape, self.chunk, self.shard = tuple(meta["shape"]), meta["chunks"][0], 0
            self.sep = meta.get("dimension_separator", ".")

    # -- raw bytes ---------------------------------------------------------------------------------------------------
    def _read(self, name: str, span: tuple[int, int] | None = None) -> bytes | None:
        """Bytes of a file of the store; ``span`` is (start, end) or (-n, 0) for the last n bytes. None when absent."""
        if not self.remote:
            f = Path(self.path) / name
            if not f.exists():
                return None
            for wait in (0.5, 2, 8, 0):  # a shared or network drive can refuse a read for a moment
                try:
                    with open(f, "rb") as h:
                        if span is None:
                            return h.read()
                        h.seek(span[0], 2 if span[0] < 0 else 0)
                        return h.read(-span[0] if span[0] < 0 else span[1] - span[0])
                except OSError:
                    if not wait:
                        raise
                    time.sleep(wait)
        head = {} if span is None else {"Range": f"bytes={span[0]}" if span[0] < 0 else f"bytes={span[0]}-{span[1] - 1}"}
        r = self.http.request("GET", f"{self.path}/{name}", headers=head)
        if r.status in (403, 404):
            return None
        if r.status not in (200, 206):
            raise OSError(f"{self.path}/{name}: HTTP {r.status}")
        with self.lock:
            self.downloaded += len(r.data)
        return r.data

    def _cached(self, k):
        if self.cache is None:
            return None
        try:
            return (self.cache / str(k[0]) / f"{k[1]}_{k[2]}").read_bytes()
        except (FileNotFoundError, PermissionError):  # Windows refuses a file that another process is just putting in its place: then it is fetched once more
            return None

    def _keep(self, k, data: bytes):
        if self.cache is not None:
            f = self.cache / str(k[0]) / f"{k[1]}_{k[2]}"
            f.parent.mkdir(parents=True, exist_ok=True)
            t = f.with_name(f"{f.name}.{os.getpid()}.{threading.get_ident()}")
            t.write_bytes(data)
            in_place(t, f)

    def _array(self, data: bytes | None):
        return None if not data else np.frombuffer(self.decode(data), np.uint8).reshape((self.chunk,) * 3)

    # -- chunks ------------------------------------------------------------------------------------------------------
    def _plain(self, k):
        data = self._cached(k)
        if data is None:
            data = self._read(self.sep.join(map(str, k))) or b""
            self._keep(k, data)
        return k, self._array(data)

    def _shard_index(self, s):
        n = self.shard // self.chunk
        d = self._read("c/" + "/".join(map(str, s)), (-(n**3 * 16 + 4), 0))
        return s, None if d is None else np.frombuffer(d[:-4], "<u8").reshape(n, n, n, 2)

    def _run(self, job):
        """Neighbouring chunks of one shard, in a single request."""
        s, items, a, b = job
        d = self._read("c/" + "/".join(map(str, s)), (a, b))
        out = []
        for k, i, size in items:
            q = d[i - a:i - a + size]
            self._keep(k, q)
            out.append((k, self._array(q)))
        return out

    def chunks(self, keys):
        """Yield (key, array or None) for every requested chunk."""
        if not self.shard:
            yield from self.pool.map(self._plain, keys)
            return
        n, missing = self.shard // self.chunk, {}
        for k, d in zip(keys, self.pool.map(self._cached, keys)):
            if d is None:
                missing.setdefault(tuple(q // n for q in k), []).append(k)
            else:
                yield k, self._array(d)
        self.index.update(self.pool.map(self._shard_index, [s for s in missing if s not in self.index]))
        jobs, empty = [], 2**64 - 1
        for s, ks in missing.items():
            idx = self.index[s]
            if idx is None:
                yield from ((k, None) for k in ks)
                continue
            for i, size, k in sorted((*(int(v) for v in idx[tuple(q % n for q in k)]), k) for k in ks):
                if i == empty:
                    self._keep(k, b"")
                    yield k, None
                elif jobs and jobs[-1][0] == s and i - jobs[-1][3] < 60_000 and i + size - jobs[-1][2] < 2_000_000:
                    jobs[-1][1].append((k, i, size))
                    jobs[-1][3] = i + size
                else:
                    jobs.append([s, [(k, i, size)], i, i + size])
        for r in self.pool.map(self._run, jobs):
            yield from r

    def box(self, lo, hi) -> np.ndarray:
        """Voxels between ``lo`` and ``hi`` (z, y, x); zero outside the volume."""
        lo, hi, c = np.asarray(lo, int), np.asarray(hi, int), self.chunk
        out = np.zeros(hi - lo, np.uint8)
        a, b = np.maximum(lo, 0) // c, -(-np.minimum(hi, self.shape) // c)
        keys = [(z, y, x) for z in range(a[0], b[0]) for y in range(a[1], b[1]) for x in range(a[2], b[2])]
        for k, v in self.chunks(keys):
            if v is None:
                continue
            o = np.array(k) * c
            p, q = np.maximum(o, lo), np.minimum(o + c, hi)
            if (q > p).all():
                out[tuple(slice(i, j) for i, j in zip(p - lo, q - lo))] = v[tuple(slice(i, j) for i, j in zip(p - o, q - o))]
        return out


def _height(url: str, um: float) -> float:
    """How much of the height of a scroll a scan or a surface prediction shows, in centimetres; 0 when it cannot be read."""
    try:
        return Volume(f"{url}/0", cache=None, threads=2).shape[0] * um * 2 ** level_of(url) / 1e4
    except (OSError, AssertionError, KeyError):
        return 0.0


def _best(scroll: str, names: dict, um: dict, finest: bool) -> tuple[str, dict]:
    """Which of several scans of a scroll to take, by its id, and the height of each of them in centimetres. ``names`` has the zarr of each scan. One that shows the whole
    scroll (the finest ones are often of a part of it); of those, one with published maps of its layers; and then the finest, or the newest."""
    if len(names) < 2:
        return next(iter(names)), {}
    with ThreadPoolExecutor(8) as pool:
        high = dict(zip(names, pool.map(lambda q: _height(f"{BUCKET}/{names[q]}", um.get(q, 9)), names)))
    maps = " ".join(list_prefixes(f"{scroll}/representations/predictions/lasagna/"))
    return max(names, key=lambda q: (high[q] > 0.8 * max(high.values()), q in maps, -um.get(q, 9) if finest else 0, q)), high


def _microns(scroll: str, volume: str = "") -> tuple[list, dict]:
    """The scans of a scroll in the bucket, and the size of a voxel of each, by its id."""
    names = [q for q in list_prefixes(f"{scroll}/volumes/{volume}") if re.search(r"/\d{14}-[\d.]+um-[^/]*\.zarr$", q)]
    return names, {q.split("/")[-1][:14]: float(re.search(r"-([\d.]+)um-", q)[1]) for q in names}


def scan_to_take(scroll: str, volume: str = "") -> str:
    """URL of a scan of a scroll to begin with (or of the one with that id), at the level of its pyramid where a voxel is nearest to 9 microns: one of the whole scroll, with
    published maps of its layers if there is any, and the newest of them; empty when the bucket has none."""
    names, um = _microns(scroll, volume)
    if not names:
        return ""
    names = {i: min((q for q in names if f"/{i}-" in q), key=lambda q: (not q.endswith(FAST), "-masked" not in q, q)) for i in sorted(um)}
    which = _best(scroll, names, um, False)[0]
    return f"{BUCKET}/{names[which]}/{max(0, round(np.log2(9 / um[which])))}"


def published_surface(scroll: str, volume: str = "", log=None) -> str:
    """URL of the published surface prediction of a scroll, at the level where a voxel is nearest to 9 microns. When it has been predicted on several scans: one that shows the whole
    scroll, with published maps of its layers if there are any, and of those the finest; or the one with the id ``volume``."""
    names = [q for q in list_prefixes(f"{scroll}/representations/predictions/surfaces/{volume}") if re.search(r"/\d{14}-.*-surface-(m7|recto-2um)-.*\.zarr$", q)]
    if not names:
        scan = scan_to_take(scroll, volume)
        raise SystemExit(f"{scroll}: no published surface prediction{' of ' + volume if volume else ''}" + (f". With a graphics card, any scan will do: axwraps unroll {scan} FOLDER" if scan else ", and no such scan in the bucket"))
    um = _microns(scroll)[1]
    names = {i: min((q for q in names if f"/{i}-" in q), key=lambda q: ("-m7-" not in q, not q.endswith(FAST), q)) for i in sorted({q.split("/")[-1][:14] for q in names})}
    which, high = _best(scroll, names, um, True)
    if log and high:
        says = {q: f"{q} ({um.get(q, 0):g} um, {h:.1f} cm of the scroll)" for q, h in high.items()}
        log(f"{scroll}: the surface prediction of the scan {says.pop(which)}; --volume takes that of {' or '.join(says.values())}")
    return f"{BUCKET}/{names[which]}/{max(0, round(np.log2(9 / um.get(which, 9))) - level_of(f'{BUCKET}/{names[which]}'))}"


def made_of(path) -> dict:
    """What a scan or a surface prediction is or was made from: ``scroll``, ``scan`` (the 14 digits of the CT volume), ``level`` of its pyramid that has voxels of the same size and
    ``network``. The predictions of ``surface.py`` have a note of it; the published ones say it in their names (``...-surface-m7-L2-th0.2...``)."""
    path = str(path).replace("\\", "/").rstrip("/")
    scroll, scan = re.search(r"(PHerc\w+)/(?:volumes|representations/predictions/surfaces)/", path), re.search(r"/(\d{14})-", path + "/")
    made, own = re.search(r"-L(\d)[-.]", path), re.search(r"/(\d)$", path)  # the level it was made on, and the one of its own pyramid that is asked for
    r = dict(scroll=scroll[1] if scroll else "", scan=scan[1] if scan else "", level=sum(int(q[1]) for q in (made, own) if q), network="")
    if path and not (scan and path.startswith("http")):
        try:
            r.update((k, v) for k, v in json.loads(fetch(f"{path}/.zattrs")).items() if k in r)
        except (OSError, ValueError):
            pass
    return r


def volume_id(path: str) -> str:
    """The 14-digit id of the CT volume a prediction (or volume) path refers to; empty when it does not say."""
    return made_of(path)["scan"]


def level_of(path: str) -> int:
    """The pyramid level a prediction was made on; 0 when it does not say."""
    return made_of(path)["level"]


def open_volume(path) -> Volume | ArrayVolume:
    """``path`` can be a zarr level (folder or URL), a scroll name such as ``PHerc0139`` or a NumPy array."""
    if isinstance(path, np.ndarray):
        return ArrayVolume(path)
    if isinstance(path, (ArrayVolume, Volume)):
        return path
    p = str(path)
    return Volume(published_surface(*p.split(":")) if re.fullmatch(r"PHerc\w+(:\d+)?", p) else p)
