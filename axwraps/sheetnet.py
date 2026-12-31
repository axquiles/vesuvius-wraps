"""The network that marks the sheets for ``surface.py``.

It is Samir Lerognon's atlas-mini-h-3d-ink-prize (https://huggingface.co/Qualzz20/atlas-mini-h-3d-ink-prize, MIT): a vision transformer over
blocks of 8 voxels, DINOvol, which the Vesuvius Challenge taught on scans without labels, tuned together with a small 3D decoder on the patches
of ATLAS-15k. The weights are his and the team's; this is code of our own for that model, and ``states`` puts the published weights in it.
"""
from __future__ import annotations

import functools
import importlib.util
import math
import os
import shutil
import sysconfig
import warnings

import torch
import torch.nn.functional as F
from torch import nn

WIDE, HEADS, BLOCK, FIRST = 480, 10, 8, 5  # numbers per block of voxels, heads, voxels to a side of a block, tokens that stand for the whole crop
PAYS = 200  # so many inputs of one size, and compiling the network for them pays: it takes about a minute


class _Norm(nn.Module):
    """Mean 0 and deviation 1 over the channels, every voxel on its own."""

    def __init__(self, channels):
        super().__init__()
        self.weight, self.bias = nn.Parameter(torch.ones(channels)), nn.Parameter(torch.zeros(channels))

    def forward(self, x):
        y = x.float()
        y = y - y.mean(1, keepdim=True) if y is x else y.sub_(y.mean(1, keepdim=True))  # in place wherever it can be: at full size every copy is another 0.9 GB
        y = y.div_((y.square().mean(1, keepdim=True) + 1e-5).sqrt_())
        return y.mul_(self.weight[:, None, None, None]).add_(self.bias[:, None, None, None]).to(x.dtype)


class _Step(nn.Module):
    """Two convolutions and a short cut; ``half`` halves the size."""

    def __init__(self, a, b, half):
        super().__init__()
        self.half, conv = half, lambda p, k, s: nn.Conv3d(p, b, k, s, k // 2, bias=False)
        self.one, self.norm1, self.two, self.norm2 = conv(a, 3, 1 + half), _Norm(b), conv(b, 3, 1), _Norm(b)
        self.short = nn.Sequential(conv(a, 1, 1), _Norm(b)) if a != b else nn.Identity()

    def forward(self, x):
        y = self.norm2(self.two(F.relu_(self.norm1(self.one(x)))))
        return F.relu_(y.add_(self.short(F.avg_pool3d(x, 2) if self.half else x)))


class _Look(nn.Module):
    """Every block of voxels looks at all the others. Where two of them are, one from the other, enters as an angle: ``waves`` holds, for each head and each pair of numbers, how
    many turns that pair makes along z, y and x from the middle of the crop to its faces."""

    def __init__(self):
        super().__init__()
        self.norm, self.ask, self.answer, n = nn.LayerNorm(WIDE), nn.Linear(WIDE, 3 * WIDE, bias=False), nn.Linear(WIDE, WIDE), WIDE // HEADS
        self.norm_q, self.norm_k, self.waves, self.much = nn.RMSNorm(n, 1e-6), nn.RMSNorm(n, 1e-6), nn.Parameter(torch.zeros(HEADS, n // 2, 3)), nn.Parameter(torch.ones(WIDE))

    @staticmethod
    def _turn(x, c, s):
        first, x = x[:, :, :FIRST], x[:, :, FIRST:]
        a, b = x.float().chunk(2, -1)
        return torch.cat([first, torch.cat([a * c - b * s, b * c + a * s], -1).to(x.dtype)], 2)

    def forward(self, x, where):
        (n, m, _), a = x.shape, 2 * math.pi * torch.einsum("td,hpd->htp", where, self.waves.float())
        q, k, v = self.ask(self.norm(x)).reshape(n, m, 3, HEADS, -1).permute(2, 0, 3, 1, 4)
        q, k = (self._turn(norm(y).to(v.dtype), a.cos(), a.sin()) for norm, y in ((self.norm_q, q), (self.norm_k, k)))
        return x + self.much * self.answer(F.scaled_dot_product_attention(q, k, v).transpose(1, 2).reshape(n, m, -1))


class _Think(nn.Module):
    def __init__(self, wide=3456):
        super().__init__()
        self.norm, self.up, self.down, self.much = nn.LayerNorm(WIDE), nn.Linear(WIDE, 2 * wide), nn.Linear(wide, WIDE), nn.Parameter(torch.ones(WIDE))

    def forward(self, x):
        gate, y = self.up(self.norm(x)).chunk(2, -1)
        return x + self.much * self.down(F.silu(gate) * y)


class _Pair(nn.Module):
    def __init__(self, a, b):
        super().__init__()
        conv = lambda p, k: nn.Conv3d(p, b, k, padding=k // 2, bias=False)
        self.one, self.norm1, self.two, self.norm2 = conv(a, 3), nn.GroupNorm(8, b), conv(b, 3), nn.GroupNorm(8, b)
        self.short = conv(a, 1) if a != b else nn.Identity()

    def forward(self, x):
        y = self.norm2(self.two(F.silu(self.norm1(self.one(x)), inplace=True)))
        return F.silu(y.add_(self.short(x)), inplace=True)


def _less(a, b):
    return nn.Sequential(nn.Conv3d(a, b, 1, bias=False), nn.GroupNorm(8, b), nn.SiLU(inplace=True))


@functools.cache
def _compiles(log) -> bool:
    """Is what compiling a network needs here? On Linux a small library in C is built the first time; on Windows PyTorch comes without triton. What is missing is said, once."""
    if os.environ.get("TORCH_COMPILE_DISABLE") == "1":
        return True  # nothing is compiled, as it was asked for
    if os.name == "nt":
        what = "" if importlib.util.find_spec("triton") else "triton is missing: pip install triton-windows"
    else:
        headers = os.environ.get("CPATH") or any(f and os.path.exists(os.path.join(f, "Python.h")) for f in (sysconfig.get_path("include"), sysconfig.get_config_var("INCLUDEPY")))
        compiler = os.environ.get("CC") or shutil.which("gcc") or shutil.which("clang")
        what = "" if headers and compiler else f"{'the headers of Python are' if compiler else 'a C compiler is'} missing; on Ubuntu: sudo apt install gcc python3-dev"
    if what:
        log(f"  NOTE: the network could be compiled and go twice as fast, but {what}")
    return not what


class DinoVol(nn.Module):
    """What both networks begin with. ``look`` takes crops ``[n, 1, d, d, d]`` with mean 0 and deviation 1 and gives what the transformer makes of every block of 8 voxels, and
    what the convolutions before it saw at 1, 1/2, 1/4 and 1/8 of the size."""
    widths = 32, 64, 128, 256

    def __init__(self):
        super().__init__()
        self.stem, self.norm = nn.Conv3d(1, self.widths[0], 3, padding=1), _Norm(self.widths[0])
        self.steps = nn.ModuleList(nn.Sequential(_Step(a, b, i > 0), *(_Step(b, b, False) for _ in range(n - 1)))
                                   for i, (a, b, n) in enumerate(zip((32, *self.widths), self.widths, (1, 2, 2, 1))))
        self.blocks, self.first = nn.Conv3d(self.widths[-1], WIDE, 1), nn.Parameter(torch.zeros(FIRST, WIDE))
        self.layers = nn.ModuleList(nn.ModuleList((_Look(), _Think())) for _ in range(10))
        self.last = nn.LayerNorm(WIDE)

    @property
    def precision(self):
        """bfloat16, or float16 on a graphics card from before 2020: they do not have the other one, and the networks say the same in both."""
        card = torch.cuda.get_device_properties(0) if torch.cuda.is_available() and not torch.version.hip else None
        return torch.float16 if card and card.major < 8 else torch.bfloat16

    def quick(self, x, log=print):
        """The same as calling it, but on a graphics card, after ``PAYS`` inputs of one size, it is compiled for them and goes twice as fast, where that is possible."""
        known = self.__dict__.setdefault("known", {})  # by size: what to call, and how many times it was
        call, n = known.get(x.shape, (self, 0))
        y = None
        if n == PAYS and x.is_cuda and _compiles(log):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")  # what triton has to say is for programmers
                    # without trying several shapes of every piece: that takes locked memory of the computer, of which there is little in WSL, and is no faster
                    call = torch.compile(self, dynamic=False, options={"triton.autotune_pointwise": False})
                    y = call(x)
            except Exception as e:
                call = self
                log(f"  the network was not compiled, and goes on as it was: {type(e).__name__} {str(e).strip().partition(chr(10))[0][:100]}")
        known[x.shape] = call, n + 1
        return call(x) if y is None else y

    def look(self, x):
        y, kept = F.relu_(self.norm(self.stem(x))), []
        for step in self.steps:
            y = step(y)
            kept.append(y)
        y = self.blocks(y)
        shape, at = y.shape, [(torch.arange(n, device=x.device).float() + 0.5) / n * 2 - 1 for n in y.shape[2:]]
        where = torch.stack(torch.meshgrid(*at, indexing="ij"), -1).reshape(-1, 3)
        y = torch.cat([self.first.expand(len(x), -1, -1).to(y.dtype), y.flatten(2).transpose(1, 2)], 1)
        for look, think in self.layers:
            y = think(look(y, where))
        return self.last(y[:, FIRST:]).transpose(1, 2).reshape(shape), kept


class SheetNet(DinoVol):
    """``[n, 1, 128, 128, 128]`` as ``prepare`` leaves it -> how likely each voxel is on the written face of a sheet, ``[n, 128, 128, 128]``."""
    side, together = 128, 2

    def __init__(self):
        super().__init__()
        out = 32, 56, 88, 120
        self.deep = nn.Sequential(_less(WIDE, out[3]), _Pair(out[3], out[3]))
        self.sides = nn.ModuleList(_less(a, b) for a, b in zip(self.widths, out[:3]))
        self.up = nn.ModuleList(nn.ConvTranspose3d(b, a, 2, 2) for a, b in zip(out, out[1:]))
        self.join = nn.ModuleList(_Pair(2 * b + (i == 0), b) for i, b in enumerate(out[:3]))
        self.end = nn.Sequential(_Pair(out[0], out[0]), nn.Conv3d(out[0], 1, 1))

    @staticmethod
    def prepare(x):
        """Brightness 0 to 255 -> mean 0 and deviation 1 in every crop."""
        axes = (1, 2, 3, 4)
        return (x - x.mean(axes, keepdim=True)) / x.std(axes, keepdim=True).clamp(min=1)

    def forward(self, x):
        y, kept = self.look(x)
        y = self.deep(y)
        del kept[3]
        for i in (2, 1, 0):
            small = kept[i].dtype  # as the next convolution takes it anyway
            y = [self.up[i](y), self.sides[i](kept.pop()).to(small)]
            y = torch.cat(y if i else [*y, x.to(small)], 1)
            y = self.join[i](y)
        return self.end(y)[:, 0].float().sigmoid()


def _seen(s: dict) -> dict:
    """The parameters of ``DinoVol`` from a state of the team's DINOvol."""
    out = {"first": torch.cat([s["cls_token"][0], s["reg_token"][0]])}
    pair = lambda new, old, parts: out.update({f"{new}.{p}": s[f"{old}.{p}"] for p in parts.split()})
    pair("stem", "down_projection.stem.convs.0.conv", "weight bias"), pair("norm", "down_projection.stem.convs.0.norm", "weight bias")
    for i, n in enumerate((1, 2, 2, 1)):
        for j in range(n):
            new, old = f"steps.{i}.{j}", f"down_projection.stages.{i}.blocks.{j}"
            for a, b in (("one", "conv1.conv"), ("two", "conv2.conv"), ("short.0", "skip.1.conv"), ("norm1", "conv1.norm"), ("norm2", "conv2.norm"), ("short.1", "skip.1.norm")):
                if f"{old}.{b}.weight" in s:
                    pair(f"{new}.{a}", f"{old}.{b}", "weight bias" if "norm" in b else "weight")
    pair("blocks", "down_projection.final_proj", "weight bias"), pair("last", "norm", "weight bias")
    n = WIDE // HEADS // 2
    t = 2 * math.pi * torch.arange(n).double().outer(torch.arange(n).double()) / n
    mix = (t.cos() + t.sin()) / math.sqrt(n)
    for i in range(10):
        look, think, old = f"layers.{i}.0", f"layers.{i}.1", f"blocks.{i}"
        pair(f"{look}.norm", f"{old}.norm1", "weight bias"), pair(f"{think}.norm", f"{old}.norm2", "weight bias"), pair(f"{look}.ask", f"{old}.attn.qkv", "weight")
        pair(f"{look}.answer", f"{old}.attn.proj", "weight bias"), pair(f"{think}.up", f"{old}.mlp.fc1", "weight bias"), pair(f"{think}.down", f"{old}.mlp.fc2", "weight bias")
        out |= {f"{look}.norm_q.weight": s[f"{old}.attn.q_norm.weight"], f"{look}.norm_k.weight": s[f"{old}.attn.k_norm.weight"], f"{look}.much": s[f"{old}.gamma_1"], f"{think}.much": s[f"{old}.gamma_2"]}
        around, down = s[f"{old}.rope_embed.angles"].double().unbind(-1)  # a direction and a length for each wave, and then every head mixes its own
        way = torch.stack([down.sin() * around.cos(), down.sin() * around.sin(), down.cos()], -1)
        out[f"{look}.waves"] = (mix @ (s[f"{old}.rope_embed.radii"].double()[..., None] * way)).float()
    return out


def _named(s: dict, simple, pairs) -> dict:
    """What comes after it: ``simple`` parts keep their weights and biases, ``pairs`` are ``_Pair``."""
    out = {}
    for new, old in (*simple, *((f"{new}.{a}", f"{old}.{b}") for new, old in pairs
                                for a, b in (("one", "first"), ("two", "second"), ("short", "skip"), ("norm1", "norm_first"), ("norm2", "norm_second")))):
        out |= {f"{new}.{p}": s[f"{old}.{p}"] for p in ("weight", "bias") if f"{old}.{p}" in s}
    return out


def states(base: dict, tuned: dict) -> dict:
    """The parameters of ``SheetNet``, from a training checkpoint of DINOvol (g256_compass_qknorm) and from what was tuned on top of it."""
    base = base["method"]["state"] if base.get("format_version", 1) == 2 else base
    base = next(base[k] for k in ("teacher", "student") if k in base and any(q.startswith("backbone.") for q in base[k]))
    s = {k.removeprefix("backbone."): v for k, v in base.items() if k.startswith("backbone.")} | {k.removeprefix("backbone."): v for k, v in tuned.items()}
    simple = (("deep.0.0", "tokens.0"), ("deep.0.1", "tokens.1"), *((f"sides.{i}.{j}", f"skip{i}.{j}") for i in range(3) for j in range(2)), *((f"up.{i}", f"up{i}") for i in range(3)), ("end.1", "band"))
    pairs = ("deep.1", "bottom"), *((f"join.{i}", f"block{i}") for i in range(3)), ("end.0", "refine")
    return _seen(s) | _named({k.removeprefix("decoder."): v for k, v in s.items() if k.startswith("decoder.")}, simple, pairs)
