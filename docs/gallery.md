# Gallery

What `axwraps unroll` leaves on scrolls of every kind, as it comes out: nothing was touched up, and where it went wrong it shows.

How to look at it. A sheet of papyrus is two layers of strips, one laid across the other. Where a surface follows a sheet, the fibres run straight in two directions, like a cloth. Where the picture looks like the grain of wood, the surface is not on one sheet there but cuts slantwise through several.
A smooth brown patch is a place with nothing in it, a hole or a gap between two sheets. A jagged crack is a real one, and a white gap that comes back at the same place of every turn is a corner of the scroll that has broken off: since version 1.2.1 a sheet ends there.

## PHerc. 800, a thousand slices

```sh
axwraps unroll PHerc0800 pherc800/ --z 11520 12544
```

8.8 mm of the height of the scroll, on a graphics card: 1,188 cm² over 136 turns, 812 of them seen and the rest filled in between. The outer end of the scroll is at the top left, and every row goes on where the one above it ends. The number above each stretch is its turn.

![A thousand slices of PHerc. 800, unrolled](pherc0800.jpg)

## PHerc. 814, which has lost its corners

```sh
axwraps unroll PHerc0814 pherc814/ --z 9088 9600
```

4.9 mm of the height of a crushed scroll. The same outline comes back in every turn, with the same corners missing: they broke off when the scroll was rolled up and crushed already. Nobody has told the program where they are. A sheet ends at the break and goes on behind it, and every piece still falls in its place, fifty turns in a row.

![512 slices of PHerc. 814, unrolled](pherc0814.jpg)

## PHerc. 1451, half of its outside gone

```sh
axwraps unroll PHerc1451 pherc1451/ --z 7296 7808
```

4.9 mm of the height of the scroll, with version 1.3.0: 248 cm² over 97 turns, 178 of them seen. Of the outer turns only one side is left, so the first rows have one stretch of papyrus in every turn and nothing in between. Farther in the pieces grow, turn by turn, and from about turn -10 on little is missing.

![512 slices of PHerc. 1451, unrolled](pherc1451.jpg)

## Six scrolls, with everything

This is how the program is meant to be used: with a graphics card (here an RTX 5070 Ti), which its two networks need. Of each scroll the 6 cm that are most complete, all at one scale.

![Six centimetres of six scrolls, unrolled with everything](gallery.jpg)

| | slices | time | memory |
|---|---|---|---|
| PHerc. Paris 4 | `--z 13328 14448` | 3 hours | 16.1 GB |
| PHerc. 800 | `--z 11520 12544` | 4½ hours | 12.7 GB |
| PHerc. 1667, by the address of its scan: see [installing and running](usage.md#quick-start) | `--z 5040 5264` | 25 minutes | 4.0 GB |
| PHerc. MANB | `--z 8832 9344` | 1 hour 24 minutes | 6.3 GB |
| PHerc. 814 | `--z 9088 9600` | 1 hour 19 minutes | 5.2 GB |
| PHerc. 1451 | `--z 7296 7808` | 1¼ hours | |

The computer was doing other things as well, and the times of PHerc. 800 and 1451 are the sum of their steps.

## Five, in a few minutes each

`--quick` needs no graphics card. It starts from the published prediction and asks neither of the networks, so the sheets jump more often. Use it to see in ten minutes that the program runs on your computer, or for a first look at a scroll. To read one, leave `--quick` out and give it 1,024 slices or more ([Limits](../README.md#limits)).

![Six centimetres of five scrolls, a first look without a graphics card](gallery_quick.jpg)

| | slices | time | memory |
|---|---|---|---|
| PHerc. 139 (`--volume 20250728140407`) | `--z 4864 5376` | 12 minutes | |
| PHerc. 1451 | `--z 7424 7680` | 11 minutes | 2.9 GB |
| PHerc. MAN5 | `--z 3840 4096` | 5 minutes | 2.6 GB |
| PHerc. 500P2 | `--z 3456 3712` | 7 minutes | 2.0 GB |
| PHerc. 343P | `--z 2560 2816` | 5 minutes | 1.5 GB |

On an Intel i9-10900.

## PHerc. 1592, a stack of flat layers

```sh
axwraps unroll https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc1592p/volumes/20261223090132-8.139um-1.6m-99keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr/0 flat/ --flat --z 5888 6912
```

![A slice of PHerc. 1592 with every line in the colour of its layer, its 89 layers one after the other, and one of them enlarged](flat.jpg)

## PHerc. 332, all of it

It is at the top of the [README](../README.md), with the film.

The pictures show scans of the [Vesuvius Challenge open data](https://scrollprize.org/data), and carry the same licence (CC BY-NC 4.0).
