# TSG_MRF_mixingPlane

Steady flow through the Timisoara Swirl Generator at 30 l/s and 920 rpm. The
mesh has one passage of each part, and the parts are connected by three
`mixingPlane` interfaces:

| Part | Passages | Cell zone | Interface to the next part |
| --- | ---: | --- | --- |
| Strut | 1 of 4 | `STRUT` | `STR_OUTLET` - `GV_INLET` |
| Guide vane | 1 of 13 | `GUIDEVANE` | `GV_OUTLET` - `RU_INLET` |
| Runner blade | 1 of 10 | `RUNNER` | `RU_OUTLET` - `DT_INLET` |
| Draft tube | 1 of 10 | `DRAFTTUBE` | |

The runner rotates with `MRF`. The hub of the draft tube is stationary. The
turbulence model is `kOmegaSST`.

The `mixingPlane` library is in the `turbo-community` plugin:
<https://gitlab.com/openfoam/community/sig-turbomachinery/mixing-plane>

## Mesh

The blocks of the strut passage are in `system/blockMeshDict`. The other parts
have their own directories (`guideVane`, `runner`, `draftTube`) and are added
with `mergeMeshes`. The `blockMeshDict` files were generated with
[classy_blocks](https://github.com/damogranlabs/classy_blocks) and the scripts
in <https://github.com/salehisaeed/TSG-passage> (`meshGenerator`).

## Run the case

```sh
./Allrun
```

This creates the mesh (`Allrun.pre`), runs `simpleFoam` on 8 processors, and
compares the result with the experiments (`Allrun.post`). The result is not
reconstructed. Open it as a decomposed case in ParaView.

## Validation

`validation/plot` compares the velocity in the draft tube cone with LDV
measurements (`exptData`) and with a URANS of the full swirl generator
(`uransData`, k-omega SST-SAS, time-averaged) on the survey axes W0, W1 and W2,
in `validation/velocityProfiles.png`. The velocity is divided by the mean
velocity in the throat (radius 0.05 m), and `s` is the distance along a survey
axis. `draftTube.dat` has the shape of the draft tube for the sketch in the
plot.

## References

    Petit, O., Bosioc, A. I., Nilsson, H., Muntean, S.,
    & Susan-Resiga, R. F. (2011).
    Unsteady simulations of the flow in a swirl generator, using OpenFOAM.
    International Journal of Fluid Machinery and Systems, 4(1), 199-208.
    DOI:10.5293/IJFMS.2011.4.1.199
