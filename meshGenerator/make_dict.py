"""Write the blockMeshDict of one part, and the surfaces it needs.

    python3 make_dict.py <part> <case directory>

<part> is strut, guidevane, runner or drafttube.
"""
import sys
from pathlib import Path

from foam_style import tidy

name, case = sys.argv[1], Path(sys.argv[2])

if name == "drafttube":
    import drafttube as model
elif name == "strut":
    from strut import StrutPassage

    model = StrutPassage(name)
else:
    from passage import Passage

    model = Passage(name)

mesh = model.build()
mesh.settings.scale = 0.001  # mm to m
model.write_surfaces(case / "constant" / "geometry")
mesh.write(str(case / "system" / "blockMeshDict"))
tidy(case / "system" / "blockMeshDict")
print(f"{name}: {len(mesh.blocks)} blocks")
