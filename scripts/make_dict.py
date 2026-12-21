"""Write blockMeshDict and the surfaces it needs:  python make_dict.py <part> <case folder>"""
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).parent.parent))  # to find config.py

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
print(f"{name}: {len(mesh.blocks)} blocks")
