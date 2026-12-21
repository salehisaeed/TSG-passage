# Timișoara Swirl Generator: single-passage mixing-plane case

An OpenFOAM v2612 tutorial of the Timișoara Swirl Generator, with one passage of each part
connected by mixing planes, and the Python scripts that make its block-structured mesh.

| Directory | Contents |
|---|---|
| `TSG_MRF_mixingPlane/` | The tutorial case. It needs only OpenFOAM and the mixingPlane library. See its `README.md`. |
| `meshGenerator/` | Writes the `blockMeshDict` files and surfaces of the case with [classy_blocks](https://github.com/damogranlabs/classy_blocks). See its `README.md`. |

![Mesh](meshGenerator/overview.png)

## Results

Velocity in the draft tube cone on the survey axes W0, W1 and W2, compared with LDV measurements.
*RANS, mixing plane* is this case (k-ω SST, iteration 2000). *URANS, full* is a 360° simulation of
the whole swirl generator (k-ω SST-SAS, time-averaged). The velocities are divided by the mean velocity in the
throat, U<sub>t</sub> = 3.82 m/s.

![Velocity profiles](doc/velocityProfiles.png)

The mixing-plane case agrees well with the measurements at W0. Further down the cone (W1, W2) the
steady single-passage simulation predicts a much stronger reverse flow near the axis and too little
swirl, while the full URANS follows the measurements closely.

## Reference

The swirl generator was developed at Politehnica University of Timișoara. The OpenFOAM case is
described in:

Petit, O., Bosioc, A. I., Nilsson, H., Muntean, S., Susan-Resiga, R. F. (2011). Unsteady Simulations of
the Flow in a Swirl Generator, Using OpenFOAM. *International Journal of Fluid Machinery and Systems*,
4(1), 199-208. https://doi.org/10.5293/IJFMS.2011.4.1.199

## Licence

Copyright (C) 2026 Saeed Salehi

GNU General Public License, version 3 or later, the same as OpenFOAM. See `LICENSE`.
