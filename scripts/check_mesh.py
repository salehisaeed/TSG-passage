"""Two checks that checkMesh does not do:  python check_mesh.py <part> <case folder>

1. The faces of the two periodic sides match one by one.
2. The points on the walls are on the real geometry.
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.append(str(Path(__file__).parent.parent))  # to find config.py

import geometry as geo
from config import COMPONENTS, drafttube

SECTOR = dict(strut=90, guidevane=360 / 13, runner=36, drafttube=drafttube["sector"])  # degrees


def read_mesh(case):
    """Points in mm, and the faces of every patch as lists of point numbers."""
    folder = case / "constant" / "polyMesh"

    def read_list(name):
        text = (folder / name).read_text()
        text = text[text.index("// * * *") :]
        return text[text.index("(") + 1 : text.rindex(")")]

    numbers = read_list("points").replace("(", " ").replace(")", " ").split()
    points = np.array(numbers, float).reshape(-1, 3) * 1e3
    faces = [[int(i) for i in face.split()] for face in re.findall(r"\d+\(([^)]*)\)", read_list("faces"))]
    patches = {}
    pattern = r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);"
    for name, count, start in re.findall(pattern, read_list("boundary")):
        patches[name] = faces[int(start) : int(start) + int(count)]
    return points, patches


def check_periodic(points, side_1, side_2, sector):
    if len(side_1) != len(side_2):
        print(f"   periodic sides: WRONG, {len(side_1)} and {len(side_2)} faces")
        return False
    a = np.radians(sector)
    turn = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    centres_1 = np.array([points[face].mean(axis=0) for face in side_1]) @ turn.T
    centres_2 = np.array([points[face].mean(axis=0) for face in side_2])
    error = np.linalg.norm(centres_1 - centres_2, axis=1).max()
    ok = error < 1e-5
    print(f"   periodic sides: {'OK' if ok else 'WRONG'}, largest difference {error:.1e} mm")
    return ok


def distance_to_blade(name, p):
    """Distance from the points p to the blade surface."""
    row = geo.make_row(name, COMPONENTS[name])
    s = np.linspace(0, 1, 20001)

    if name == "strut":  # compare in the section at right angles to the strut
        shrink = np.cos(np.arctan(row.LEAN))
        grid = np.linspace(0, 1, len(row.section))
        section = np.c_[np.interp(s, grid, row.section[:, 0]) * shrink, np.interp(s, grid, row.section[:, 1])]
        z0 = p[:, 2] + row.LEAN * p[:, 0]
        return cKDTree(section).query(np.c_[z0 * shrink, np.abs(p[:, 1])])[0]

    r, theta = np.hypot(p[:, 0], p[:, 1]), np.arctan2(p[:, 1], p[:, 0])
    fraction = np.round((r - geo.R_HUB) / (geo.R_SHROUD - geo.R_HUB), 3)
    distance = np.empty(len(p))
    for f in np.unique(fraction):  # compare on cylinders
        here = fraction == f
        radius = geo.R_HUB + f * (geo.R_SHROUD - geo.R_HUB)
        blade = np.vstack([row.side(f, sign, s) for sign in (1, -1)]) * [1, radius]
        distance[here] = cKDTree(blade).query(np.c_[p[here, 2], theta[here] * radius])[0]
    return distance


def distance_to_wall(name, patch, p):
    """Distance from the points p to the geometry of a patch; None if the patch is not a wall."""
    r, z = np.hypot(p[:, 0], p[:, 1]), p[:, 2]
    if "BLADE" in patch:
        return distance_to_blade(name, p)
    if patch == "STR_NOZZLE":
        return np.abs(r - geo.ogive(np.maximum(z, geo.Z_NOSE)))
    if patch == "DT_HUB":
        curved = z < geo.Z_HUB_END - 1e-3  # leave out the flat end
        return np.abs(r - geo.drafttube_hub(z))[curved]
    if patch.startswith("DT_WALL"):
        return np.abs(r - geo.drafttube_wall(z))
    if patch.endswith("_HUB"):
        return np.abs(r - geo.R_HUB)
    if patch.endswith(("_SHROUD", "_WALL")):
        return np.abs(r - geo.R_SHROUD)
    return None


name, case = sys.argv[1], Path(sys.argv[2])
points, patches = read_mesh(case)

side_1 = next(faces for patch, faces in patches.items() if patch.endswith("PER1"))
side_2 = next(faces for patch, faces in patches.items() if patch.endswith("PER2"))
ok = check_periodic(points, side_1, side_2, SECTOR[name])

for patch, faces in patches.items():
    distance = distance_to_wall(name, patch, points[np.unique(np.concatenate(faces))])
    if distance is not None:
        print(f"   {patch}: at most {distance.max():.3f} mm from the geometry")

sys.exit(0 if ok else 1)
