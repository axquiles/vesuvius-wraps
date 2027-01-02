"""What does it help to know a few windings? Some of the fibres that people followed are given to the program, and it is asked about the others.

    python bench/known.py give RECORDS.json FOLDER                       # writes what to give: part0.json to part4.json (every time another fifth is left out), few9.json, all.json
    axwraps number ... -o wraps.npz                               # without any of it
    axwraps number ... --known FOLDER/part0.json -o part0.npz     # and so on
    python bench/known.py ask RECORDS.json wraps.npz FOLDER/part0.json=part0.npz [FOLDER/part1.json=part1.npz ...]

* RECORDS.json: anchors_train_records.json (172 fibres of PHerc. 332), see anchors.py

A point is wrong if it is half a winding off or more, by the middle value of the eleven around it on its fibre (``steady`` in anchors.py), once the one shift for the whole scroll is taken
out. Only the fibres that were not in the file that was given are asked; for a file with all of them, all. A fibre that stands up, as 74 of them do, is in the back of its sheet, and where the
papyrus is pressed together it is nearer to the next one: it is asked 4 voxels further in, where the face of its own sheet is.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from anchors import off, steady
from paris4 import Ours

BANDS = (0, 12), (12, 30), (30, 54), (54, 70)  # windings
BACK = 4.0  # voxels


class Fibres:
    def __init__(self, file):
        self.r = sorted(json.loads(Path(file).read_text()), key=lambda q: (q["source_fiber"], q["src_index"]))
        self.p, self.w = np.array([q["p"][::-1] for q in self.r], float), np.array([q["w_cont"] for q in self.r])
        self.names, f = np.unique([q["source_fiber"] for q in self.r], return_inverse=True)
        self.f, self.order, self.all = f.ravel(), np.array([q["src_index"] for q in self.r]), np.arange(len(self.names))
        size = np.array([np.ptp(self.p[self.f == k], axis=0) for k in self.all])
        self.stands = size[:, 0] > size[:, 1] + size[:, 2]

    def parts(self, n=5):
        """All of them but one in ``n``, drawn at random; ``n`` times, and each is left out once."""
        s = np.random.default_rng(0).permutation(self.all)
        return [np.setdiff1d(s, s[k::n]) for k in range(n)]

    def few(self, n):
        """``n`` of them, from the core to the edge: in every ``n``-th of the windings the one with the most points."""
        middle, many = np.array([np.median(self.w[self.f == k]) for k in self.all]), np.bincount(self.f)
        q = np.quantile(middle, np.linspace(0, 1, n + 1))
        return np.unique([max(np.flatnonzero((middle >= a) & (middle <= b)), key=lambda k: many[k]) for a, b in zip(q[:-1], q[1:])])

    def give(self, fibres, file):
        Path(file).write_text(json.dumps([q for q, s in zip(self.r, np.isin(self.f, fibres)) if s]))

    def wrong(self, wraps):
        """1 where a point is on another winding than the numbers say, 0 where it is on its own, nan where there is no number."""
        ours, p = Ours(str(wraps)), self.p.copy()
        out = p[:, 1:] - np.stack(ours.w.axis(p[:, 0])[::-1], 1)
        s = self.stands[self.f]
        p[s, 1:] -= BACK * (out / np.linalg.norm(out, axis=1, keepdims=True))[s]
        with np.errstate(all="ignore"):
            e = steady(off(ours.at(p), self.w), self.f, self.order)
        return np.where(np.isfinite(e), np.abs(e) >= 0.5, np.nan)

    def row(self, wrong, fibres):
        """Points, points that are wrong, fibres, the sum of their shares, those with more than half of it wrong; and the share in every band of windings."""
        s = np.isin(self.f, fibres) & np.isfinite(wrong)
        each = np.array([wrong[s & (self.f == k)].mean() for k in fibres if (s & (self.f == k)).any()])
        q = [s & (self.w >= a) & (self.w < b) for a, b in BANDS]
        return np.array([s.sum(), wrong[s].sum(), len(each), each.sum(), (each > 0.5).sum(), *(v for k in q for v in (k.sum(), wrong[k].sum()))], float)


def said(name, r):
    return f"{name:>28}: {r[1] / r[0]:6.1%} of the points | " + " ".join(f"{b / a:6.1%}" if a else "     -" for a, b in zip(r[5::2], r[6::2])) + f" | {r[3] / r[2]:6.1%} of every fibre | {r[4]:.0f} of {r[2]:.0f} fibres"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("give", "ask"))
    p.add_argument("records", type=Path)
    p.add_argument("files", nargs="+", help="give: the folder; ask: the numbers without marks, and GIVEN.json=WRAPS.npz")
    p.add_argument("--few", type=int, nargs="*", default=[9])
    a = p.parse_args()
    F = Fibres(a.records)
    if a.what == "give":
        out = Path(a.files[0])
        out.mkdir(parents=True, exist_ok=True)
        for name, fibres in [(f"part{k}", q) for k, q in enumerate(F.parts())] + [(f"few{n}", F.few(n)) for n in a.few] + [("all", F.all)]:
            F.give(fibres, out / f"{name}.json")
            print(f"{out / name}.json: {len(fibres)} of {len(F.all)} fibres")
        return
    before, both = F.wrong(a.files[0]), []
    print("on another winding than the numbers say; the four columns: windings " + ", ".join(f"{x}-{y}" for x, y in BANDS) + "; fibres: with more than half of their points wrong")
    print(said("without marks, all fibres", F.row(before, F.all)))
    for given, _, wraps in (q.rpartition("=") for q in a.files[1:]):
        told = np.unique([q["source_fiber"] for q in json.loads(Path(given).read_text())])
        rest = F.all[~np.isin(F.names, told)]
        rest = rest if len(rest) else F.all
        now = F.wrong(wraps)
        print(f"{Path(given).stem}: {len(told)} given, {len(rest)} asked"), print(said("before", F.row(before, rest))), print(said("after", F.row(now, rest)))
        both += [(F.row(before, rest), F.row(now, rest))] if Path(given).stem.startswith("part") else []
    if len(both) > 1:
        print(f"{len(both)} parts together"), print(said("before", sum(q[0] for q in both))), print(said("after", sum(q[1] for q in both)))


if __name__ == "__main__":
    main()
