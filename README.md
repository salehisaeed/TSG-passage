# Timișoara Swirl Generator: single-passage mixing-plane case

An OpenFOAM v2612 tutorial of the Timișoara Swirl Generator, with one passage of each part
connected by mixing planes, and the Python scripts that make its block-structured mesh.

| Directory | Contents |
|---|---|
| `TSG_MRF_mixingPlane/` | The tutorial case. It needs only OpenFOAM and the mixingPlane library. See its `README.md`. |
| `meshGenerator/` | Writes the `blockMeshDict` files and surfaces of the case with [classy_blocks](https://github.com/damogranlabs/classy_blocks). See its `README.md`. |

![Mesh](meshGenerator/overview.png)

## Reference

The swirl generator was developed at Politehnica University of Timișoara. The OpenFOAM case is
described in:

Petit, O., Bosioc, A. I., Nilsson, H., Muntean, S., Susan-Resiga, R. F. (2011). Unsteady Simulations of
the Flow in a Swirl Generator, Using OpenFOAM. *International Journal of Fluid Machinery and Systems*,
4(1), 199-208. https://doi.org/10.5293/IJFMS.2011.4.1.199

## Licence

Copyright (C) 2026 Saeed Salehi

GNU General Public License, version 3 or later, the same as OpenFOAM. See `LICENSE`.
