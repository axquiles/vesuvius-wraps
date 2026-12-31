# Gallery

What `axwraps unroll` leaves on scrolls of every kind, as it comes out: nothing was touched up, and where it went wrong it shows.

How to look at it. A sheet of papyrus is two layers of strips, one laid across the other. Where a surface follows a sheet, the fibres run straight in two directions, like a cloth. Where the picture looks like the grain of wood, the surface is not on one sheet there but cuts slantwise through several.
A smooth brown patch is a place with nothing in it, a hole or a gap between two sheets. A jagged crack is a real one.

## PHerc. 800, a thousand slices

```sh
axwraps unroll PHerc0800 pherc800/ --z 11520 12544
```

8.8 mm of the height of the scroll, on a graphics card: 1,300 cm² over 137 turns, 828 of them seen and the rest filled in between. The outer end of the scroll is at the top left, and every row goes on where the one above it ends. The number above each stretch is its turn.

![A thousand slices of PHerc. 800, unrolled](pherc0800.jpg)

## Ten scrolls, one command

Of each of them the 6 cm that are most complete, all at one scale. In PHerc. MANB and 814, and in the middle of the piece of PHerc. 800, there is some of that grain of wood.

![Six centimetres of ten scrolls, unrolled](gallery.jpg)

| | slices | graphics card | time | memory |
|---|---|---|---|---|
| PHerc. Paris 4 | `--z 13328 14448` | yes | 3 hours | 16.1 GB |
| PHerc. 800 | `--z 11520 12544` | yes | | 12.7 GB |
| PHerc. 139 (`--volume 20250728140407`) | `--z 4864 5376` | no | 12 minutes | |
| PHerc. 1667, by the address of its scan (as in the [installing and running](usage.md#quick-start)) | `--z 5040 5264` | yes | 25 minutes | 4.0 GB |
| PHerc. 814 | `--z 9216 9472` | no | 17 minutes | 3.1 GB |
| PHerc. 1451 | `--z 7424 7680` | no | 11 minutes | 2.9 GB |
| PHerc. MANB | `--z 8960 9216` | no | 9 minutes | 3.1 GB |
| PHerc. MAN5 | `--z 3840 4096` | no | 5 minutes | 2.6 GB |
| PHerc. 500P2 | `--z 3456 3712` | no | 7 minutes | 2.0 GB |
| PHerc. 343P | `--z 2560 2816` | no | 5 minutes | 1.5 GB |

Those without a graphics card were run with `--quick`, on an Intel i9-10900 that was doing other things as well. 256 slices are little for a scroll: they show that the program runs on it, and the numbers get better with 1,024 or more ([Limits](../README.md#limits)).

## PHerc. 1592, a stack of flat layers

```sh
axwraps unroll https://vesuvius-challenge-open-data.s3.amazonaws.com/PHerc1592p/volumes/20261223090132-8.139um-1.6m-99keV-masked-fast-q1-c64-v0.3.2.vcd3d.zarr/0 flat/ --flat --z 5888 6912
```

![A slice of PHerc. 1592 with every line in the colour of its layer, its 89 layers one after the other, and one of them enlarged](flat.jpg)

## PHerc. 332, all of it

It is at the top of the [README](../README.md), with the film.

The pictures show scans of the [Vesuvius Challenge open data](https://scrollprize.org/data), and carry the same licence (CC BY-NC 4.0).
