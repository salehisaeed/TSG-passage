# Single-passage meshes of the Timișoara Swirl Generator

Block-structured OpenFOAM meshes, made with
[classy_blocks](https://github.com/damogranlabs/classy_blocks).

**This is not the full 360° mesh.** Each part is one periodic sector: one of the 4 struts, one of the
13 guide vanes, one of the 10 runner blades, and a 36° sector of the draft tube. This keeps the mesh
small. The parts are meant to be connected with mixing planes.

![Mesh](overview.png)

The flow goes from left to right: strut (blue), guide vane (green), runner blade (orange) and draft
tube (grey). The picture shows the blades, the hub and one periodic side.

| Part | Sector | Cells |
|---|---|---|
| Strut | 90° | 144 000 |
| Guide vane | 27.7° (360/13) | 87 000 |
| Runner blade | 36° | 88 000 |
| Draft tube | 36° | 132 000 |

## How to use it

You need OpenFOAM (tested with v2606) and Python 3.

    python3 -m venv .venv
    .venv/bin/pip install -r requirements.txt

    ./Allmesh             # all parts, takes about 15 seconds
    ./Allmesh runner      # only one part

The meshes are written to `cases/`. `cases/merged` has all four parts in one mesh.
Open the `.foam` files in ParaView.

## How to change the mesh

Everything is in `config.py`.

- **Finer mesh:** increase `REFINE`. It multiplies all cell counts, and the cells at the walls get
  smaller too. 1.26 gives about twice as many cells. Tested up to 2.
- **Finer in one place:** change the `cells_...` numbers of that part.
- **Cells at the wall:** `first_cell` for hub and shroud, `ring_thickness` and `grading_ring` for
  the blade.

After a change, look at what `./Allmesh` prints. If it says that the layout failed, change
`ring_thickness` or `front_length` a little.

## How it works

1. The hub-to-shroud distance is divided into layers. On each layer surface, `layout.py` places the
   blocks around the blade and moves them until their corners are as close to 90° as possible.
2. `passage.py` connects the layers to 3D blocks. `strut.py` adds the inlet pipe, and `drafttube.py`
   makes the draft tube.
3. classy_blocks writes `blockMeshDict`, and `blockMesh` makes the mesh.
4. `createPatch` makes the periodic patches.
5. `checkMesh` and `check_mesh.py` check the result.

| File | What it does |
|---|---|
| `config.py` | All settings |
| `Allmesh` | Runs everything |
| `data/` | Blade sections, hub and shroud curves |
| `scripts/` | The Python code |
| `system/` | OpenFOAM files that are copied to each case |

## Patches

| Patch | Type |
|---|---|
| `*_INLET`, `*_OUTLET` | Plain patches |
| `*_PER1`, `*_PER2` | Rotational `cyclic`, the faces match one to one |
| All others | Walls |

The prefixes are `STR`, `GV`, `RU` and `DT`. The cell zones are `STRUT`, `GUIDEVANE`, `RUNNER` and
`DRAFTTUBE`. Lengths are in metres and z is the flow direction.

## Good to know

- The four parts are not connected to each other yet. There is no mixing plane set-up here.
- The runner has no tip clearance.
- The runner blade has sharp leading and trailing edges. In the original CAD they are rounded,
  and the blade is 0.2 to 0.3 mm shorter at each end.
- The runner has a few faces with a non-orthogonality just above 70°.
- `checkMesh -allGeometry` reports cells with a small determinant. These are thin cells, most of
  them near the axis of the draft tube.
- The axial positions of the parts are the same as in the published OpenFOAM mesh. Published
  drawings of the test rig suggest smaller gaps between the struts, guide vanes and runner.

## Reference

The swirl generator was developed at Politehnica University of Timișoara. The OpenFOAM case is
described in:

Petit, O., Bosioc, A. I., Nilsson, H., Muntean, S., Susan-Resiga, R. F. (2011). Unsteady Simulations of
the Flow in a Swirl Generator, Using OpenFOAM. *International Journal of Fluid Machinery and Systems*,
4(1), 199-208. https://doi.org/10.5293/IJFMS.2011.4.1.199

## Licence

Copyright (C) 2026 Saeed Salehi

GNU General Public License, version 3 or later, the same as OpenFOAM. See `LICENSE`.
