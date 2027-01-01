# AxWraps

**It unrolls a whole Herculaneum scroll from its scan, with one command, on a desktop PC.** Every line of papyrus gets the number of the wrap that it is on, with one count for the whole scroll, and from those numbers it writes one flat surface per wrap. Nobody traces or marks anything, and no spiral fit comes first.

```sh
axwraps unroll PHerc0332 folder/
```

***Updated to version 1.3.0 on December 31, 2026** (20:37, Pacific time), and work goes on. My entry for the monthly prize of December was sent in the day before, with version 1.2.0. Since then the sheets end where the papyrus is broken off (1.2.1), the count is better, and the fibres show where to look for what is still wrong (1.3.0). One argument of that entry did not hold, and [is corrected here](docs/results.md#correction). [Everything that changed](docs/changes.md).*

**Against the other programs,** at places that people traced, counted or followed by hand. As of 31 December 2026 ([every table](docs/results.md); [where each number comes from, and its margin](docs/measurements.md)):

| | AxWraps | the others |
|---|---|---|
| **How close its sheets stay to the papyrus:** points of 313 fibres within 38 microns of the sheet of their turn, in a part of PHerc. Paris 4 where nothing was chosen | **85.0%** | scrollturns 67.4%, VOLUTA 64.1%, sheetwalk 62.3%, TurnLinks 59.7% |
| the same, for the 22 fibres that the team holds out in PHerc. 332 | **87.0%** | scrollturns 84.9%, Forrest 78.3% |
| **The team's own benchmark of PHerc. 332,** where it is ahead of all eleven spiral fits of the team in all four figures: points of the hand-drawn lines within a quarter of a winding | **79.3%** (80.5% ᵇ) | scrollturns 75.4% (80.6% ᵇ), Forrest 73.7% (74.2% ᵇ), the best of those fits 60.0% |
| **The count, along a sheet:** 1,040 pairs of traced patches of PHerc. 211, 800 and 1447 with the right number of turns between them | **96.1%** | TurnLinks 86.8%, sheetwalk 82.8% |
| **Sheets that it marks,** of every 100 that there are: in slices 1792-4608 of PHerc. 332, by the lines that people drew | **93** | the published prediction 81 |
| **Turns that it counts,** of every 100 that there are in PHerc. 211, 800 and 1447, [by the weight of the papyrus](docs/results.md#turns) | **105, 95 and 105** | TurnLinks 80, 82 and 91 |
| *Not first:* the same in the outer half of a part of PHerc. Paris 4, where ours counts many a sheet twice | 121 | scrollturns 104, TurnLinks 99 |
| *Not first:* the count on the whole, from the published prediction alone: points of 1,378 traced patches of thirteen scrolls on the right wrap | 89.5% | TurnLinks 91.2% (twelve of the scrolls, with sheetwalk's count as a second opinion), sheetwalk 81.5% |
| *Not first:* held-out patches of PHerc. 332, grown on the published prediction: the area on one winding | 81.1% (86.3% if our sheets are moved onto its lines ᵃ) | TurnLinks 91.3%, sheetwalk 88.1% (both in the table of TurnLinks), Forrest 86.9% |
| *Not first:* surfaces traced on the published prediction of PHerc. Paris 4, points covered with the right number | 69.0% (76.1% ᵃ) | sheetwalk 75.1%, scrollturns 65.8%, VOLUTA 63.6% |

The count along a sheet is that of version 1.3.0, the other rows are 1.2: of what was asked again with the sheets of 1.3.0, nothing got worse by more than 0.2 points ([both, side by side](docs/changes.md)).

ᵃ Both were made on the lines of the published prediction. With our sheets moved onto those lines we get the figure in brackets (tried with version 1.2.0), but then they lie further from the fibres that people followed in the scan itself (85.2% became 81.3% in the first row), so they stay where they are.

ᵇ With the lines moved back onto the papyrus: all 51 of them [lie 18 µm beside it](https://github.com/protonjls/villa/tree/pherc0332-slice-line-offset), as Junlong Shen found. There AxWraps and scrollturns are level (within half a winding, 94.0% against 93.2%). Every program is asked by the surfaces that it has published; for its volume of winding numbers scrollturns gives 83.1%, on the lines as they are.

![PHerc. 332 unrolling, from its turn 62 to the core](docs/unrolling.webp)

*PHerc. 332, drawn from the sheets that the program wrote: 2.6 m of papyrus, from turn 62 to the core. Nothing was traced or marked by hand.*

![All of PHerc. 332 unrolled from the numbers](docs/unrolled.jpg)

*All of PHerc. 332, with version 1.2.0: 65 turns, 2,019 cm² (1,399 of them seen, the rest filled in between). The number above each stretch is its turn. The same cracks come back once a turn, a little changed every time: it is one sheet, followed all the way around. Below, turns 30 and 29, enlarged.*

More scrolls, the places where it went wrong as well: [docs/gallery.md](docs/gallery.md).

## Everything it does

| you have | you get | command |
|---|---|---|
| a scan | the scroll unrolled: one flat surface per wrap, and a picture of all of them side by side | `unroll` (it runs the next four by itself) |
| a scan, with or without a published prediction | its sheets, marked anew | `surface` |
| marked sheets, these or the published ones | the wrap number of every line, with one count for the whole scroll | `number` |
| the numbers | one flat tifxyz surface per wrap, with the gaps filled in | `sheets` |
| the surfaces, or the numbers | pictures: the scroll unrolled, or slices with every line in the colour of its wrap | `picture`, `draw` |
| a surface that anybody has traced | the places where it moves to another sheet | `check` |
| one surface for every wrap, from this program or another | the places where a sheet was passed over, and those where two surfaces run on one sheet: the fibres of the papyrus tell | `fibres` |
| a spiral fit to start | its inputs, without any human geometry | `export` |
| counts of one scroll by several programs | one count out of all of them | `join` |
| a piece that is no scroll but a stack of flat layers | one surface per layer | `unroll --flat` |

[Examples](docs/uses.md) · [all options](docs/usage.md)

## What it does that was missing

**It finds the sheets that the published predictions leave out.** A sheet that is not marked gets no number, and no program can unroll it. AxWraps marks the scan again, with a newer network. In PHerc. 332, by the lines that people drew, the published prediction marks 81 of every 100 sheets, and AxWraps 93.

**So fewer turns are passed over.** Where a sheet has no line over a long way, a whole turn is missing from the count, and nothing in the numbers shows it. The papyrus does. A sheet is two layers of strips, one with its fibres along the wrap and one with them upright, so one sheet can be told from the next; and every sheet on the way through a stack adds its weight to what the scan shows. Weighed like that, TurnLinks, which starts from the published predictions, counts 80, 82 and 91 of every 100 turns that there are in PHerc. 211, 800 and 1447, and AxWraps 105, 95 and 105. It is not right everywhere: in PHerc. Paris 4, far from the axis, it counts many a sheet twice ([limits](#limits)).

![Five sheets of PHerc. 800, one after the other, each with its own fibres; and below, for five scrolls, how many sheets every program counts for every 100 that there are](docs/layers.jpg)

*Above: a stack that I counted by eye before I knew what any program says about it: the same five sheets. Below: `bench/weight.py` asks this of the sheets of any program, in any scroll, and needs no marks ([how, and by what margin](docs/results.md#turns)).*

**And it shows where to look** (new in 1.3.0). `fibres` asks this between every surface and the next, all over the scroll. Nobody has to mark anything: what one sheet looks like it learns from the scroll itself. It corrects nothing, and where it cannot tell it says so.

![A map of a thousand slices of PHerc. 800: a strip for every wrap, grey where there is one sheet from this surface to the next, blue where two surfaces run on one sheet, red where a sheet was passed over](docs/fibres.jpg)

*A thousand slices of PHerc. 800. Every strip is a wrap, once around from left to right. Grey: surely one sheet, 77.5% of the places. Pale: it cannot be told. Blue, 2.3%: two surfaces run on one sheet. Red, 0.2%: a sheet was passed over ([how sure that is](docs/results.md#fibres)).*

**It ends a sheet where the papyrus is broken off.** Crushed scrolls have lost their corners. The sheets come to the break, end there, and go on behind it. Whoever fills that like any other gap goes straight across, through all the sheets that lie in between, and unrolled it looks like the grain of wood. Here a sheet ends where it would run across the lines of others, or where there is no papyrus near it any more; both sides of the break get their own place along the turn, and the gap between them is as wide as the same corner in the nearest sheet that still has it.

![A broken corner of PHerc. MANB. Left, what comes out when the gap is filled like any other: the two ends of every sheet joined straight across the others. Right, what AxWraps does: the sheets end at the break and go on behind it. Below, the same turns unrolled, both ways](docs/corner.jpg)

*In a thousand slices of PHerc. 800 0.6% of its surface runs across other sheets. In that of TurnLinks it is 2.0%, in that of Forrest's strips 3.7% and in that of sheetwalk 4.2% ([how that is asked](docs/measurements.md#broken-corners); ours are cut by the same rule, so this says that the cutting works, not that the rest is right).*

**It needs nothing prepared:** no umbilicus, no traced sheet, no spiral fit. Two thirds of the scrolls in the open data have no published umbilicus; it finds the axis by itself.

## Quick start

```sh
pip install git+https://github.com/axquiles/AxWraps        # Python 3.12 or newer, tested on Linux and Windows

# to see it work: 512 slices of PHerc. 139, a quarter of an hour without a graphics card
axwraps unroll PHerc0139 first/ --volume 20250728140407 --z 4864 5376 --quick

# a whole crushed scroll: five to six hours with a GeForce RTX 5070 Ti; it needs 25 GB of memory
axwraps unroll PHerc0332 pherc332/
```

It leaves a picture of the scroll unrolled, one tifxyz surface per wrap, ready for VC3D and for ink detection, and the wrap number of every line. It prints every step before it runs it, and goes on where it was stopped. A graphics card with 8 GB is enough (on Windows, install PyTorch with CUDA first).

Every step is a command of its own, with more options: [docs/usage.md](docs/usage.md). A first session, with what every command prints and what to look at: [docs/walkthrough.md](docs/walkthrough.md).

## How it works

![Six steps in a piece of a slice of PHerc. 139: the scan, the patches, what they say about each other, one number for every patch, the sheets, the scroll unrolled](docs/how_it_works.jpg)

Every two patches that touch, or that face each other, or that the grain of the papyrus leads to from one another, say something about the difference of their numbers: 0, 1, or "one is missing here". Many of these relations are wrong: sheets that are glued, layers that
peel off, holes. Following a surface step by step, one wrong step is enough to end up on the neighbour, and everything after it is wrong as well. Here all of them are solved at once, over millions of patches, for the numbers that break the least of them, and a wrong one loses against the
many paths that go around it. How much each kind of relation is believed was learnt from short stretches of two scrolls where people have traced the sheets; for every other scroll it stays the same. Step by step: [docs/method.md](docs/method.md).

## Limits

* **It is slow.** For PHerc. 332 scrollturns needs two hours; sheetwalk takes two for all of PHerc. Paris 4, on four cores.
* **It goes wrong at one place, and carries on.** Where sheets are pressed together or glued over some centimetres, one of them can slip to its neighbour, and every number behind that place is one off.
* **It counts some sheets twice.** Where a sheet has come apart into its two layers, the new marks have a line on each of them. Mostly the count sees that it is one sheet. In PHerc. Paris 4, slices 13328-14448, more than a centimetre from the axis, it often does not, and has some 16 to 21 turns too many for every hundred. scrollturns and TurnLinks count right there ([how that was found](docs/results.md#correction)).
* **It is not always ahead.** Two of three blind tests in PHerc. Paris 4 came out behind sheetwalk ([both are told](docs/results.md#blind-tests)).
* **PHerc. 332 is not a blind test.** The settings of `--turns` were chosen on it, and the network that it asks has most likely learnt from fibres of that scroll, as for every program that asks it.

## More

| page | what is in it |
|---|---|
| [docs/results.md](docs/results.md) | how right it is: every table, next to the other programs |
| [docs/gallery.md](docs/gallery.md) | more scrolls, one command each |
| [docs/uses.md](docs/uses.md) | flat pieces, checks of traced surfaces, inputs of the spiral fit, two counts joined |
| [docs/usage.md](docs/usage.md) | all commands, options, limits and files |
| [docs/walkthrough.md](docs/walkthrough.md) | a first session, step by step |
| [docs/method.md](docs/method.md) | how it works, step by step |
| [docs/measurements.md](docs/measurements.md) | where every number comes from, its margin, and how to repeat it |
| [docs/changes.md](docs/changes.md) | what is new in 1.3.0, 1.2.1 and 1.2.0 |
| [docs/credits.md](docs/credits.md) | data, networks and ideas that come from others, and related programs |

## Status, licence and credits

Started on 21 December 2026, public since the 25th, and worked on every day since. If it goes wrong on your scroll, please [open an issue](https://github.com/axquiles/AxWraps/issues): that is the quickest way to make it better. Until version 1.1.0 it was called `vesuvius-wraps`; the old address and the old command still work.

The code is MIT, and all of it was written for this repository. The scans, predictions and annotations are from the [Vesuvius Challenge open data](https://scrollprize.org/data) (CC BY-NC 4.0, and so are the pictures in `docs/`). `surface` runs a network by Samir Lerognon (MIT), and `--turns` the team's winding surface model; two ideas come from [scrollturns](https://github.com/NikhilGogu/scrollturns) by Nikhil Gogu. The whole list: [docs/credits.md](docs/credits.md).

Who did what: Claude (Claude Code) wrote the code, the measurements and this text. I direct the work and decide what gets published. Three of the ideas in it are mine: that a count has to come out the same in whatever direction you cross the scroll, which is how the missing sheets came to light; that the fibres can tell one sheet from the next, so that sheets can be counted where nobody has marked them; and that a sheet has to end where its papyrus is broken off, and not be joined to anything.

axquiles, `.axlg` on Discord
