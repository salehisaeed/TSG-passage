"""Blocks for the draft tube: a flat grid in the (r, z) plane, revolved over the sector.

    wall    ----------------------------------------
              outer blocks
    middle  ----------------------------------------
              inner blocks
    inner   ------------+---------------------------
                hub     |  core blocks
    axis                +---------------------------
"""
import classy_blocks as cb
import numpy as np

import geometry as geo
from config import cells, drafttube as settings

HALF_SECTOR = np.radians(settings["sector"]) / 2

# Start and end of the blocks along z
Z = [geo.Z_RUNNER_DRAFTTUBE, 60, geo.Z_HUB_END, 125, 210, geo.Z_CONE_END, geo.Z_TEST_SECTION_END, geo.Z_OUTLET]
HUB_END, TEST_SECTION_END = 2, 6  # numbers in this list
BLOCKS = range(len(Z) - 1)


def axis(z):
    return np.zeros_like(z)


def inner(z):
    """The hub, and behind it a line that starts at the edge of the flat hub end."""
    x = np.clip((z - geo.Z_HUB_END) / 230, 0, 1)
    behind = float(geo.drafttube_hub(geo.Z_HUB_END)) + 15 * x * (1.5 - 0.5 * x)
    return np.where(z <= geo.Z_HUB_END, geo.drafttube_hub(np.minimum(z, geo.Z_HUB_END)), behind)


def middle(z):
    return 0.5 * (inner(z) + geo.drafttube_wall(z))


def points(radius, z):
    """Points on a grid line, at the first periodic side."""
    r = radius(z)
    return np.stack([r * np.cos(-HALF_SECTOR), r * np.sin(-HALF_SECTOR), z], axis=-1)


def make_block(low, high, i, count, grading):
    """Block number i along z, between the grid lines low and high."""
    z = np.linspace(Z[i], Z[i + 1], 21)
    a, b = points(low, z), points(high, z)
    face = cb.Face([a[0], a[-1], b[-1], b[0]], [cb.Spline(a[1:-1]), None, cb.Spline(b[1:-1][::-1]), None])
    block = cb.Revolve(face, 2 * HALF_SECTOR, [0, 0, 1], [0, 0, 0])

    block.chop(0, count=cells(settings["cells_axial"][i]), total_expansion=settings["grading_axial"][i])
    block.chop(1, count=count, total_expansion=float(grading))
    block.chop(2, count=cells(settings["cells_theta"]))

    block.set_patch("bottom", "DT_PER1_raw")
    block.set_patch("top", "DT_PER2_raw")
    if i == BLOCKS[0]:
        block.set_patch("left", "DT_INLET")
    if i == BLOCKS[-1]:
        block.set_patch("right", "DT_OUTLET")
    return block


def build():
    mesh = cb.Mesh()
    mesh.add_geometry({"hubSurface": geo.surface("hubSurface"), "wallSurface": geo.surface("wallSurface")})

    count = cells(settings["cells_radial"])
    first_cell = settings["first_cell"] * settings["cells_radial"] / count  # smaller if refined
    grading = geo.growth_rate(15.0, first_cell, count) ** (count - 1)  # blocks are about 15 mm high

    for i in BLOCKS:
        block = make_block(inner, middle, i, count, grading)
        if i < HUB_END:
            block.set_patch("front", "DT_HUB")
            block.project_side("front", "hubSurface")
        mesh.add(block)
    for i in BLOCKS:
        block = make_block(middle, geo.drafttube_wall, i, count, 1 / grading)
        block.set_patch("back", "DT_WALL" if i < TEST_SECTION_END else "DT_WALL_EXTENDED")
        block.project_side("back", "wallSurface")
        mesh.add(block)
    for i in BLOCKS[HUB_END:]:
        block = make_block(axis, inner, i, cells(settings["cells_core"]), 0.35)
        if i == HUB_END:
            block.set_patch("left", "DT_HUB")
        mesh.add(block)

    for wall in ("DT_HUB", "DT_WALL", "DT_WALL_EXTENDED"):
        mesh.modify_patch(wall, "wall")
    for block in mesh.operations:
        block.set_cell_zone("DRAFTTUBE")
    return mesh


def write_surfaces(folder):
    start = geo.Z_RUNNER_DRAFTTUBE
    z = np.r_[30.0, np.linspace(start, geo.Z_HUB_END, 800)]
    geo.write_obj(folder / "hubSurface.obj.gz", z, geo.drafttube_hub(np.maximum(z, start)), 2 * HALF_SECTOR)
    z = np.r_[30.0, np.linspace(start, geo.Z_CONE_END, 1500), geo.Z_OUTLET + 5]
    geo.write_obj(folder / "wallSurface.obj.gz", z, geo.drafttube_wall(np.maximum(z, start)), 2 * HALF_SECTOR)
