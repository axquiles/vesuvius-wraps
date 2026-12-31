# Walkthrough

From nothing to papyrus laid flat. Everything here was typed as it stands, with the package installed by `pip`, on 512 slices of PHerc. 139: few enough
that every step takes minutes on a desktop PC. For real work give it a thousand or more ([why](../README.md#limits)). No graphics card is needed before the last section.

## All of it with one command

```sh
python3 -m venv env && . env/bin/activate
pip install git+https://github.com/axquiles/AxWraps

axwraps unroll PHerc0139 first/ --volume 20250728140407 --z 4864 5376 --quick
```

```
[1 of 3] axwraps number --scroll PHerc0139 --volume 20250728140407 --z 4864 5376 --processes 6 -o first/wraps.npz
  ...
  winding direction: -1 (ACW); the other one costs 3.89% more, 16.9 sigma
  ...
first/wraps.npz: 476409 patches, wraps -61 to 61
[2 of 3] axwraps sheets first/wraps.npz first/sheets --mesh-scale 1 --processes 6
  ...
[3 of 3] axwraps picture first/sheets first/unrolled.jpg
  143 surfaces on one table: 1116570 x 795 voxels, 23 s; 35 rows, a pixel of the picture is 10.6 voxels
first/unrolled.jpg: 3080 x 3807 pixels, 67 s
first/unrolled.jpg: the scroll unrolled
first/sheets: one surface for every wrap (tifxyz)
first/wraps.npz: the wrap of every line, for ``draw``, ``check``, ``join`` and ``export``
```

![512 slices of PHerc. 139 unrolled](walk_unrolled.jpg)

*122 wraps, 4.8 mm high: a strip of ten metres, cut into rows, and nothing in it was traced by hand. The outer end of the scroll is at the top left, its core at the bottom right, and the number above a stretch is its wrap. On the outside only a part of every turn is left of this scroll; the rest is missing, and stays white.*

`--quick` takes the published surface prediction as it is, and leaves the networks out. Without it, and with a graphics card, the sheets are marked again first and the winding model is asked as well: that is what a crushed scroll needs, and it takes hours instead of minutes ([below](#6-a-crushed-scroll-whole)).

For a piece that is no scroll but a stack of flat layers, add `--flat` ([PHerc. 1592](../README.md#flat-pieces)); if no surface prediction has been published for it, give the path or the URL of its scan instead of the name.

It prints every command before it runs it. The rest of this page goes through them one by one, looks at what each leaves, and shows what else can be done with the numbers.

## 1. Number the lines

```sh
axwraps number --scroll PHerc0139 --volume 20250728140407 --z 4864 5376 -o wraps.npz
```

```
  winding direction: -1 (ACW); the other one costs 3.87% more, 16.8 sigma
  ...
  polished 496 patches; broken relations 1.50%; wraps -61 to 61
wraps.npz: 476409 patches, wraps -61 to 61
```

It streams the published surface prediction of these slices, and the maps that go with it if the team has published them for that scan: 270 MB here, in 11 minutes, on a PC that was busy with other things. That stays in `~/.cache/axwraps`,
so the second time nothing is downloaded; `AXWRAPS_CACHE` sets another place, and the folder can be deleted at any time.

It has found the axis and the winding direction by itself, and says how clear the direction is: solved the other way round, 3.87% more goes wrong. *Broken relations* is how many of the links between neighbours the numbers do not respect: glued sheets, loose layers.
The numbers are relative: 0 is an arbitrary wrap. Another run can differ from this one in the last digits.

## 2. Look at them

```sh
SCAN=https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr

axwraps draw wraps.npz 5120 slice.png --side-by-side --level 2 --scale 0.25 --scan $SCAN
```

![Slice 5120 of PHerc. 139, the scan and every line in the colour of its wrap](walk_slice.jpg)

*Neighbours always have different colours, and there are eight of them. A sheet that is followed correctly keeps its colour all the way round, and changes it only straight below the axis, where the count goes up by one.* `--box Y0 Y1 X0 X1 --scale 1 --numbers 60`
shows a part of it from close by, with the numbers written on the lines.

## 3. Take sheets out

```sh
axwraps sheets wraps.npz sheets/ --wraps -21 -20
```

```
  ...
  w-21: 140 x 1098 points, 2.8 Mvoxel, 90% on the prediction, stretch [0.98, 1.0, 1.021]
  w-21b: 111 x 246 points, 0.6 Mvoxel, 96% on the prediction, stretch [0.987, 1.0, 1.012]; 79 s
  w-20: 145 x 1475 points, 3.8 Mvoxel, 95% on the prediction, stretch [0.983, 1.0, 1.018]; 79 s
```

Every folder is a tifxyz surface, and without `--wraps` it writes all of them. A wrap that is torn comes in pieces (`w-21`, `w-21b`). *On the prediction* is the part where a line was seen; the rest is filled in between, and `seen.npz` says which points those are.
*Stretch* says how much longer or shorter flattening has made the distances between neighbouring points: 98 of 100 are changed by some 2% at most.

The renderer of the team takes them as they are. It comes with [VC3D](https://github.com/ScrollPrize/villa/releases):

```sh
./VC3D-*.AppImage vc_render_tifxyz -v $SCAN -g 0 --scale 1 -s sheets/w-21 --tif-output w-21 \
    --composite-collapse --accum-type max --composite-start=-4 --composite-end=4
```

![Wrap -21: the papyrus with its fibres](walk_sheet.jpg)

In VC3D itself they go into the project with *File → Object Store → Import from Folder*. It wants a namespace for them, because they have names and no UUID: any one will do, if you keep using the same.

And `picture` puts all the sheets of a folder side by side, as above. It also shows a part of the scroll alone, from close by (`--wraps`, `--z`, `--rows`, `--width`):

```sh
axwraps picture first/sheets part.jpg --wraps -21 -18 --rows 4
```

## 4. Check a surface that somebody traced

This is one of the published surfaces of the scroll, as it is in the open data:

```sh
S=https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc0139/segments/20260206000000-w042_2026020613/mesh/20260206000000-on-20250728140407-9.362um.tifxyz
mkdir -p w042 && for f in meta.json x.tif y.tif z.tif; do curl -s -o w042/$f $S/$f; done

axwraps check wraps.npz w042 -o maps/
```

```
  w042        wrap  -20  covered 94%  on that wrap 51.7%  changes per grid step 1.23%
      +1 wrap: 4299 points, rows 120-152, columns 95-292; 85% of the border crosses a gap: THE SURFACE MOVED
      +2 wrap: 59 points, rows 142-151, columns 127-148; 83% of the border crosses a gap: THE SURFACE MOVED
      -1 wrap: 51 points, rows 129-139, columns 284-294; 96% of the border crosses a gap: THE SURFACE MOVED
```

![The map of that surface: where it is on its main wrap, and where on another one](walk_check.png)

*Grey: on its main wrap. Blue: on the next one. White: no line near enough to say.* In these slices half of the surface is on one sheet and half on its neighbour. And to get there it goes through the empty space between the two, on 85% of the border: so it is
the surface that has moved, not the numbering. When only the numbering is wrong, a surface never leaves the papyrus, and the verdict is *doubt the numbering*.

## 5. Feed the spiral fit

```sh
axwraps export wraps.npz spiral-inputs/
```

```
spiral-inputs: winding_inference (23609 rays, 262744 crossings), relative_windings.json, umbilicus.json
```

In the manifest that `fit_spiral.py --inputs` reads, with paths relative to the manifest:

```json
"umbilicus": {"path": "spiral-inputs/umbilicus.json"},
"winding_inference": "spiral-inputs/winding_inference"
```

with `"dense_spacing_mode": "winding_model"` in the configuration, and `"spiral_outward_sense"` in the facts of the scroll: `"CW"` or `"ACW"`, as `number` has printed it. A service takes the same folder with `--winding-inference`.
`relative_windings.json` goes into the object store, with `vc_object_ingest --point-collections`.

## 6. A crushed scroll, whole

Here a graphics card pays off. This is how the picture in the README was made, all of PHerc. 332:

```sh
axwraps unroll PHerc0332 pherc332/
```

It runs these four, and they can be typed one by one just as well:

```sh
axwraps surface --scroll PHerc0332 -o surface.zarr                                              # less than two hours
axwraps number --scroll PHerc0332 --surface surface.zarr --turns turns.npz -o wraps.npz         # about an hour and three quarters, most of it on the card
axwraps sheets wraps.npz sheets/ --turns gaps/ --mesh-scale 4                                   # about two hours, most of it on the card; 22 GB of memory
axwraps picture sheets/ unrolled.jpg                                                            # two minutes
```

The times are those of a GeForce RTX 5070 Ti. All of it can be stopped, and the same command goes on where it was; only `sheets` begins again, but what the network has said by then stays in `gaps/` and is not asked again.

With `--turns`, `sheets` asks the network where the sheets pass wherever none was seen, and that is where torn papyrus shows. Without it the same command needs no graphics card and takes half the time.

This scroll was scanned at 2.4 µm, and its sheets are marked on level 2 of that scan, four times smaller. `--mesh-scale 4` puts them back on the full scan, where VC3D shows them next to the published surfaces. `check` goes the other way: surfaces that were traced on the full scan are compared with `--mesh-scale 0.25`.

## When something looks wrong

* **A line changes colour half way round.** Draw that place with `--numbers`. If it is where sheets are pressed together, try `surface` first, and `--turns`.
* **A sheet runs beside the papyrus where it was not seen.** `seen.npz` says where that is. `sheets --turns` finds more of it.
* **Everything is off in the first or last hundred slices.** There are fewer sheets to hold on to at the ends of a region. Number more slices than you need.
* **"The direction is not clear here."** In crushed scrolls few sheets can be followed all the way round. The open data catalogue has the direction of many scrolls; `--sense` gives it by hand.
* **`check` says *doubt the numbering*.** Then the numbers are the likelier mistake there. In Python, `Wraps.load("wraps.npz").at(points, least=0.7)` answers only where the confidence is higher than that.
