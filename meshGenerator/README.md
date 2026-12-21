# meshGenerator

Writes the `blockMeshDict` files and surfaces of the tutorial `../TSG_MRF_mixingPlane` with
[classy_blocks](https://github.com/damogranlabs/classy_blocks). The tutorial already contains them,
so this is only needed to change the mesh.

Each part is one periodic sector: one of the 4 struts, one of the 13 guide vanes, one of the 10
runner blades, and a 36° sector of the draft tube.

| Part | Sector | Cells | Written to |
|---|---|---|---|
| Strut | 90° | 144 000 | `system/` |
| Guide vane | 27.7° (360/13) | 87 000 | `guideVane/system/` |
| Runner blade | 36° | 88 000 | `runner/system/` |
| Draft tube | 36° | 132 000 | `draftTube/system/` |

![Mesh](overview.png)

The flow goes from left to right: strut (blue), guide vane (green), runner blade (orange) and draft
tube (grey).

## How to use it

    python3 -m venv .venv
    .venv/bin/pip install -r requirements.txt

    . .venv/bin/activate
    ./Allrun                # takes about 15 seconds

    cd ../TSG_MRF_mixingPlane
    ./Allrun.pre            # makes the mesh

The result is the same on every run.

## How to change the mesh

Everything is in `config.py`.

- **Finer mesh:** increase `REFINE`. It multiplies all cell counts, and the cells at the walls get
  smaller too. 1.26 gives about twice as many cells. Tested up to 2.
- **Finer in one place:** change the `cells_...` numbers of that part.
- **Cells at the wall:** `first_cell` for hub and shroud, `ring_thickness` and `grading_ring` for
  the blade.

After a change, look at what `./Allrun` prints. If it says that the layout failed, change
`ring_thickness` or `front_length` a little.

## How it works

1. The hub-to-shroud distance is divided into layers. On each layer surface, `layout.py` places the
   blocks around the blade and moves them until their corners are as close to 90° as possible.
2. `passage.py` connects the layers to 3D blocks. `strut.py` adds the inlet pipe, and `drafttube.py`
   makes the draft tube.
3. `make_dict.py` writes the `blockMeshDict` and the surfaces of one part, and `foam_style.py` gives
   the file the layout of the OpenFOAM tutorials.

| File | What it does |
|---|---|
| `config.py` | All settings |
| `Allrun` | Writes all four parts |
| `data/` | Blade sections, hub and shroud curves |
| `geometry.py` | Reads the data, and writes the surfaces |
| `layout.py`, `passage.py` | Guide vane and runner blade |
| `strut.py`, `drafttube.py` | Strut and draft tube |
| `make_dict.py`, `foam_style.py` | Write the files |

## Good to know

- The runner has no tip clearance.
- The runner blade has sharp leading and trailing edges. In the original CAD they are rounded,
  and the blade is 0.2 to 0.3 mm shorter at each end.
- The runner has a few faces with a non-orthogonality just above 70°.
- `checkMesh -allGeometry` reports cells with a small determinant. These are thin cells, most of
  them near the axis of the draft tube.
- The axial positions of the parts are the same as in the published OpenFOAM mesh. Published
  drawings of the test rig suggest smaller gaps between the struts, guide vanes and runner.
