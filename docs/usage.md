# Using it

## The commands

| command | what you get |
|---|---|
| `unroll` | *new:* everything, with one command. It runs `surface`, `number`, `sheets` and `picture` one after the other, prints each of them first, and goes on where it was stopped. Without a graphics card it does what can be done without one. With `--flat` it takes [a stack of flat layers](uses.md#flat-pieces) apart |
| `number` | the wrap number of every line, in one file. *New:* `--turns` asks a second network, so that no turn gets lost where the sheets are pressed together or where the prediction leaves some out (optional; needs a graphics card). `--joints` finds where the scroll was glued, in the core, and does not count the layer too many (graphics card). `--known` puts the count right with windings that people [have followed or counted](#what-people-know) |
| `surface` | *new:* the sheets of a scan, marked with a newer network than the one of the published predictions, which [leave many of them out](results.md#sheets), and looked at twice where they are pressed together (optional; needs a graphics card) |
| `sheets` | one flattened tifxyz surface per wrap, ready for VC3D and for ink detection. *New:* it fills the gaps; and with `--turns` the second network shows it the way there (optional; needs a graphics card) |
| `picture` | *new:* the scroll unrolled, as above: its sheets side by side, read from the scan, with the number of every turn |
| `export` | inputs for the [spiral fit](https://github.com/ScrollPrize/villa/tree/main/spiral-fitting): a `winding_inference` store, relative windings, the umbilicus and the winding direction |
| `check` | the places where a traced surface (by hand, automatic, anybody's) moves to another sheet, and whether it is the surface or the numbering that is wrong |
| `fibres` | *new:* the places where a sheet was passed over, and those where two surfaces run on one sheet. The fibres of the papyrus tell, nobody has to mark anything (faster with a graphics card) |
| `join` | one count out of several: what other programs say about the same scroll goes into the same global problem |
| `draw` | slices like these |

![Twelve scrolls, one slice of each, every line in the colour of its wrap](section.jpg)

*Colour goes from the inside to the outside. Below each scroll, how many wraps were found.*

<a name="quick-start"></a>
## Installing and running

```sh
pip install git+https://github.com/axquiles/AxWraps        # Python 3.12 or newer, tested on Linux and Windows
# on Windows, for the graphics card, first PyTorch with CUDA (https://pytorch.org/get-started/locally; pip brings the one without) and `pip install triton-windows`

# to see it work: 512 slices of PHerc. 139, a quarter of an hour without a graphics card (--volume: the scan on which people have traced it; there is a finer one, too)
axwraps unroll PHerc0139 first/ --volume 20250728140407 --z 4864 5376 --quick

# a whole crushed scroll: five to six hours with a GeForce RTX 5070 Ti; it needs 25 GB of memory
axwraps unroll PHerc0332 pherc332/

# any other scan, by the path or the URL of one level of it, best at 8 to 10 microns: here PHerc. 1667 (graphics card)
S=https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc1667/volumes/20251217075048-2.399um-0.2m-78keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
axwraps unroll $S/2 pherc1667/ --z 5040 5264
```

It leaves the picture (`unrolled.jpg`), the surfaces (`sheets/`) and the numbers (`wraps.npz`). Every command that it runs also works alone, and has more options:

```sh
# number a region: here 1024 slices of PHerc. 139
axwraps number --scroll PHerc0139 --volume 20250728140407 --z 4608 5632 -o wraps.npz

# or mark its sheets with the newer network first (graphics card)
axwraps surface --scroll PHerc0139 --volume 20250728140407 --z 4608 5632 -o surface.zarr
axwraps number --surface surface.zarr --z 4608 5632 -o wraps.npz

# a crushed scroll: ask the team's winding model as well, where the sheets are pressed together (graphics card)
axwraps number --surface surface.zarr --turns turns.npz -o wraps.npz

# and do not count the joints of the core as a turn: the fibres of the papyrus tell where they are (graphics card). And the same for all that `unroll` leaves
axwraps number --surface surface.zarr --turns turns.npz --joints joints.npz -o wraps_joints.npz
axwraps unroll PHerc0332 pherc332/ --joints

# somebody has followed or counted a few windings: everything is solved again with them. And the same for all that `unroll` leaves
axwraps number --surface surface.zarr --turns turns.npz --joints joints.npz --known marks.json -o wraps_known.npz
axwraps unroll PHerc0332 pherc332/ --known marks.json

axwraps sheets wraps.npz sheets/ --wraps -21 -20 -19 -18          # one surface per wrap
axwraps sheets wraps.npz sheets/ --turns gaps/                    # all of them, and the winding model is asked in the gaps too (graphics card)
axwraps picture sheets/ unrolled.jpg                              # all of them side by side
axwraps check wraps.npz path/to/surfaces -o maps/                 # any tifxyz folder, or a folder full of them
axwraps fibres sheets/ -o fibres.png                              # is there one sheet from every surface to the next? A map, and the places as points for VC3D
axwraps export wraps.npz spiral-inputs/                           # inputs of the spiral fit
axwraps join wraps.npz path/to/sheetwalk/PHerc1218 -o joined.npz  # together with another count of the same scroll, on the same scan
axwraps draw wraps.npz 5120 slice.png --side-by-side --level 2 --scale 0.25 --scan https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr
```

* Step by step, with what every command prints and what to look at: [docs/walkthrough.md](walkthrough.md).
* `--scroll` works today with the 36 scrolls of the open data bucket that have a published surface prediction, and streams only what it needs. When a scroll was predicted on several scans, it takes the finest one that shows the whole of it, and says so; `--volume` takes another. Without `--z` the whole scroll is numbered.
* `--surface PATH_OR_URL` takes any other binary surface prediction (zarr v2, or v3 with `vc-delta3d`). `unroll --flat` (and `number --flat`) is for [pieces that are a stack of layers](uses.md#flat-pieces) and never go round.
* The axis is the published umbilicus when there is one; otherwise it is found in the surface prediction. `--axis FILE --no-directions` works without a connection.
* `--turns` keeps what the second network says (`number` in a file, `sheets` in a folder), so that it is asked only once. It downloads 1.2 GB the first time (`surface` 2.7, of which it keeps 0.13) and needs a graphics card with 8 GB, as `surface` does. (With their memory held to 5.3 GB both of them ran, too, at a third of the speed.) For all of PHerc. 332, on a GeForce RTX 5070 Ti and with the scan on disk, that is about an hour and a quarter in each of them; `number --turns` on a
  thousand slices of a scroll with more room between its sheets, from the published prediction, three to ten minutes.
* On a graphics card the networks are compiled once they have seen 200 cubes. That takes a minute or two, and then they are twice as fast. It needs a C compiler and the headers of Python (on Ubuntu, `sudo apt install gcc python3-dev`), on Windows only `pip install triton-windows`; without them the program says so and goes on. `TORCH_COMPILE_DISABLE=1` turns it off.
* What it streams stays in `~/.cache/axwraps`, so nothing is downloaded twice. `AXWRAPS_CACHE` puts it elsewhere, and the folder can be deleted at any time.
* The numbers are relative: the origin is arbitrary. `sheets --offset` shifts the names to match an existing numbering.
* The winding direction is measured, and the program says when it is not clear. Tried on 36 scrolls and pieces of scrolls: clear in 21. The open data catalogue has the direction of 16 of those, and 13 agree; the other three are PHerc. 343P, 483A and 500P2.

It is not the fastest. An Intel i9-10900 with 64 GB of memory numbers 1,024 slices of PHerc. 139 in 22 minutes without a graphics card, once they are downloaded. From the scan to the picture, with a GeForce RTX 5070 Ti and both networks, 256 slices of it take 31 minutes, and all of PHerc. 332
five to six hours. scrollturns gives two hours for that scroll, and sheetwalk two for all of PHerc. Paris 4 on four cores.

## What people know

`--known FILE [FILE ...]` takes windings that somebody has followed or counted, on a few places or on many, in the voxels of the surface prediction (`FILE*0.25` when they are in those of the whole scan):

* **point collections of VC3D** (JSON). With a winding at every point, they are compared within the collection, or with those of all the others when it is marked as absolute. Without any, all the points of a collection lie on one sheet, whichever it is: a line drawn along the papyrus is enough.
* **the anchors of the team's spiral datasets** (`anchors_train_records.json`): points on fibres, with the winding counted from the core.
* **a text file**, one mark to a line: `z y x winding`. Whole numbers hold for the direction of the mark; numbers with a fraction grow evenly around the axis. A fifth word is the name of the line of marks it belongs to, when every line was counted from a zero of its own.

The numbers may begin anywhere, and count outwards or inwards. A mark that lies between two lines of papyrus, or that those before and after it on its fibre contradict, is left out. Marks that go up the scroll rather than along the wrap follow a fibre of the back of the sheet, and the back of a sheet can be nearer to the next one than to its own written face: they look for their line four voxels further in. At the end it says how many are on their wrap now, and names the lines that are not: the mistake can be theirs.

*Where to put them.* Count across the sheets, from the core outwards, at one height. A mark speaks for all of its wrap, up and down the scroll, as far as the next one; on both sides of a place where the count goes wrong there has to be one, and the nearer they are to it, the better it is known where the turn too many, or the missing one, lies.

`unroll --known` leaves what was there and writes `wraps_known.npz`, `gaps_known/`, `sheets_known/` and `unrolled_known.jpg` next to it. What the networks said about the scan is used again. `unroll --joints` does the same, with `_joints` in the names; and where the count comes out as it was, it stops there. On PHerc. 332 that takes nearly as long again as the first time: the scan behind the core is read once more (8,146 cubes of 128 voxels, some 30 GB; six a second over a line of 200 Mbit/s), the count is solved anew, and so are the sheets. What was seen is kept in `joints.npz`, line by line: when it was stopped on its way, or when `--known` is added afterwards, only what is missing is looked at.

## Limits

* **It sees what the prediction sees.** Where two sheets are glued for a long way, or many lines are missing, the number can be one off on one side. `confidence` marks the doubtful patches. Without a graphics card it starts from the published prediction, and the sheets that this one leaves out are missing from the result.
* **It goes wrong at one place, and carries on.** Where sheets are pressed together over some centimetres, one of them can slip to its neighbour, and every number behind that place is one off (`--turns` is there for that, and [`--known`](#what-people-know) when somebody can count there). So two far points of one sheet are the hardest question: more than two
  centimetres apart, 56.6% of the pairs come out right with `--turns`, 37.8% without it, and 55.1% in sheetwalk.
* **Size of the region.** A sheet that is glued to its neighbour here is often free a few millimetres above. Give it 1,024 slices or more, 3,000 if the scroll is crushed. The first and last hundred slices rest on fewer relations.
* **Winding direction in crushed scrolls.** Few sheets can be followed all the way round, so it may stay unclear. `--sense` gives it by hand.
* **`check` compares, it does not decide alone.** With a small region or a poor prediction the numbering can be the one that is wrong. That is what the verdict of every zone is for: *the surface moved*, *doubt the numbering*, or *unclear*.

## Files

* **What `unroll` leaves** in its folder: `unrolled.jpg`, `sheets/` and `wraps.npz`; and `surface.zarr`, `turns.npz`, `joints.npz` and `gaps/`, which are what the networks and the fibres have said. Keep those as long as you may want to go on or to do a step again.
* **Wrap numbers** (`number`, a NumPy `.npz`): one row per patch: `K` (cell and label), `wrap`, `confidence`, `main` (connected to the main piece), `centre` (z, y, x), `normal`, `size`; plus the axis, the winding direction and the path of the
  prediction. In Python, `Wraps.load(file).at(points)` gives the wrap number at any points and `.slice(z, y0, y1, x0, x1)` a labelled slice.
* **Surface prediction** (`surface`, zarr v2): 255 on a sheet, 0 elsewhere, on the grid of the scan; `.zattrs` says which scan and which network.
* **Maps** (`check -o`): per surface, `<name>.wrap.tif`, on the grid of the surface: 0 on its main wrap, ±n on another one, -9999 where no line is near; and the same as a picture.
* **What the fibres say** (`fibres`): a map of the whole scroll (`-o`); next to it, as `.json`, the places as points for VC3D (*two sheets*, *half a sheet*), the largest first; and in the folder of every surface `between.tif`, on its grid: how many sheets there are from there to the surface of the next wrap, 1, 2 or 0.5, and nan where that cannot be said. The surfaces of other programs need `turn.tif`, or the number of their wrap as `wrap` or `winding` in `meta.json`, and `--scan`; `PATH*0.25` when they are in voxels of the whole scan. The surfaces have to lie closely on the papyrus, as `unroll` makes them with a graphics card. Those of `--quick` do not: then it says so and writes no map.
* **Sheets**: tifxyz (`x.tif`, `y.tif`, `z.tif`, `meta.json`) with a point every 5 voxels (`--step`), written face towards the axis, and `turn.tif` with the winding coordinate of every point: the wrap plus the part of the turn that has been made, so that it goes on
  evenly from one wrap to the next. The surfaces of other programs carry the same file, and `bench/held.py` measures them all alike. The coordinates are voxels of the surface prediction. For the scans at 2.4 µm that one is made on their level 2: `--mesh-scale 4` writes the
  sheets on the full scan (the middle of voxel *i* is 4 *i* + 1.5 there; `meta.json` has both numbers, `mesh_scale` and `mesh_offset`). `along.tif` is the same as `turn.tif` with the angle that the program itself uses: it goes on evenly where a sheet turns back at a corner, and `picture` lays the pieces out by it.
* **In VC3D**: the object store of the team takes the sheets, the relative windings and the umbilicus (*Import from Folder*, or `vc_object_ingest`) without a problem reported, and `vc_render_tifxyz` draws the sheets as they are.
* **Spiral-fit inputs**: `winding_inference/` (type `winding_inference_crossings`), `relative_windings.json` (VC3D point collections), `umbilicus.json`. Winding direction +1 is `spiral_outward_sense: CW`, -1 is `ACW`.

`pip install -e .[test] && pytest` solves made-up scrolls with a known answer (deformed, crushed, with holes, glued sheets and loose layers, wound both ways) and compares everything with the truth.
