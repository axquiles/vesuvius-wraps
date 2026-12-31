"""The network that says how many wraps lie between any two places of a crop.

It is the Vesuvius Challenge's winding surface model v3 (https://huggingface.co/scrollprize/winding_surface_model_v3): DINOvol again, taught on sheets
that people followed to say, for every voxel of a cube of 192, which turn of the scroll it is on: a number that grows by one from the written face of a sheet to the
next one. Where it starts and which way it grows differs from cube to cube. The weights are the team's; this is code of our own for that model, and ``states`` puts
the published weights in it.
"""
from __future__ import annotations

import math

import torch
import torch.nn.functional as F
from torch import nn

from .sheetnet import WIDE, DinoVol, _less, _named, _Pair, _seen

TURN = 2 * math.pi


def _grow(x, n):
    return F.interpolate(x, size=(n,) * 3, mode="trilinear", align_corners=False)


class _Settle(nn.Module):
    """How much is left to turn, here and there, for every written face to fall on a whole number: at most ``MOST``, worked out on a grid of 16 x 16 x 16 and smooth in between."""
    GRID, MOST = 16, 0.55

    def __init__(self, wide=48, seen=12):
        super().__init__()
        self.pick, self.out = nn.Conv3d(32, seen, 1), nn.Conv3d(wide, 1, 1)
        self.one, self.two, self.three = _Pair(3 * (4 + seen) + 8, wide), _Pair(wide, 2 * wide), _Pair(3 * wide, wide)

    def forward(self, y, x, full, turn, half, on):
        """``y`` what the decoder made of every voxel, ``x`` the crop, ``full`` where there is papyrus, ``turn`` and ``half`` the turns so far, ``on`` how likely it is a written face."""
        n = self.GRID
        s, parts = turn.shape[-1] // n, []
        for a in range(0, n, 4):  # four layers of the grid at a time, for the memory
            c = lambda v: v[:, :, a * s:(a + 4) * s].float()
            p, angle, pool = c(on), TURN * c(turn), lambda v: F.avg_pool3d(v, s, s)
            plain, seen = torch.cat([(p - 0.5).clamp(min=0).square(), p, c(x), torch.ones_like(p)], 1), self.pick(c(y))
            parts.append([pool(q) for q in (plain * angle.cos(), plain * angle.sin(), plain, seen * angle.cos(), seen * angle.sin(), c(full))])
        a, b, plain, e, f, full = (torch.cat(q, 2) for q in zip(*parts))
        size = lambda p, q: (p.square() + q.square() + 1e-6).sqrt()
        m, k, rough = size(a, b), size(e, f), F.interpolate(half, size=(n,) * 3, mode="area")
        slope = torch.cat(torch.gradient(rough, dim=(2, 3, 4)), 1) * (n / 24)
        y = self.one(torch.cat([a / (m + 0.05), b / (m + 0.05), m, e / (k + 0.05), f / (k + 0.05), k, plain, slope, full], 1))
        z = self.two(F.avg_pool3d(y, 2))
        z = z + z.mean((2, 3, 4), keepdim=True)
        z = self.MOST * torch.tanh(self.out(self.three(torch.cat([_grow(z, n), y], 1))))
        for d in (2, 3, 4):
            z = (torch.cat([z.narrow(d, 0, 1), z.narrow(d, 0, n - 1)], d) + 4 * z + torch.cat([z.narrow(d, 1, n - 1), z.narrow(d, n - 1, 1)], d)) / 6
        return _grow(z, half.shape[-1])


class TurnNet(DinoVol):
    """Cubes of brightness ``[n, 1, 192, 192, 192]`` -> the turn of every other voxel, ``[n, 1, 96, 96, 96]``: whole numbers on the written faces."""
    side = 192

    def __init__(self):
        super().__init__()
        self.deep = nn.Sequential(_less(WIDE, 256), _Pair(256, 256), _Pair(256, 256))
        self.narrow, self.sides = (nn.ModuleList(_less(a, b) for a, b in q) for q in (((64, 32), (128, 64), (256, 128)), ((33, 32), (64, 64), (128, 128))))
        self.join = nn.ModuleList(_Pair(2 * b, b) for b in (32, 64, 128))
        self.face, self.turns, self.settle = nn.Conv3d(32, 1, 1), nn.ModuleList(nn.Conv3d(a, 1, 1, bias=False) for a in (64, 128, 256)), _Settle()

    @staticmethod
    def prepare(v):
        """Mean 0 and deviation 1 of the papyrus of every crop; what is empty stays 0."""
        axes, full = (1, 2, 3, 4), v != 0
        n = full.sum(axes, keepdim=True).clamp(min=1)
        mean = v.sum(axes, keepdim=True) / n
        x = torch.where(full, v - mean, 0)
        return x / (x.square().sum(axes, keepdim=True) / n).sqrt().add(1e-6)

    def forward(self, v):
        x, n = self.prepare(v), v.shape[-1]
        y, kept = self.look(x)
        y = self.deep(y)
        del kept[3]
        with torch.autocast(v.device.type, enabled=False):
            turn = self.turns[2](y.float())
        for i in (2, 1, 0):
            side, small = n >> i, kept[i].dtype  # as the next convolution takes it anyway
            y = _grow(self.narrow[i](y), side).to(small)
            y = torch.cat([y, self.sides[i](kept.pop() if i else torch.cat([kept.pop(), x.to(small)], 1)).to(small)], 1)
            y = self.join[i](y)
            if i:
                with torch.autocast(v.device.type, enabled=False):
                    turn = _grow(turn, side) + self.turns[i - 1](y.float())
        on = self.face(y).float().sigmoid()
        with torch.autocast(v.device.type, enabled=False):
            turn = turn - turn.mean((2, 3, 4), keepdim=True)
            fine, w = _grow(turn, n), (on - 0.5).clamp(min=0).square()
            a, b, w = ((w * q).sum((2, 3, 4), keepdim=True) for q in ((TURN * fine).sin(), (TURN * fine).cos(), 1))
            off = torch.where(w > 1e-4, torch.atan2(a, b) / TURN, 0)
            fine, turn = fine - off, turn - off
            return turn + self.settle(y, x, v > 0, fine, turn, on), on


def states(s: dict) -> dict:
    """The parameters of ``TurnNet``, from the published checkpoint (its averaged weights)."""
    s = s.get("ema_model") or s["model"]
    part = lambda name: {k.removeprefix(name): v for k, v in s.items() if k.startswith(name)}
    simple = (*((f"deep.0.{j}", f"decoder.tokens_proj.{j}") for j in range(2)), ("face", "heads.band"), ("settle.pick", "heads.phasor.ev_proj"), ("settle.out", "heads.phasor.out_proj"),
              *((f"{new}.{i}.{j}", f"decoder.{old}.{j}") for new, names in (("narrow", ("proj_96", "proj_48", "proj_24")), ("sides", ("skip0_proj", "skip1_proj", "skip2_proj")))
                for i, old in enumerate(names) for j in range(2)), *((f"turns.{i}", f"heads.{q}") for i, q in enumerate(("delta_phi_96", "delta_phi_48", "phi_24"))))
    pairs = (("deep.1", "decoder.bottom1"), ("deep.2", "decoder.bottom2"), *((f"join.{i}", f"decoder.block_{q}") for i, q in enumerate((192, 96, 48))),
             *((f"settle.{a}", f"heads.phasor.{b}") for a, b in (("one", "e0"), ("two", "e1"), ("three", "u0"))))
    return _seen(part("backbone.")) | _named(s, simple, pairs)
