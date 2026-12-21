"""Mesh settings. This is the only file you normally need to edit.

Lengths are in mm. The words used below:

  ring       body-fitted layer of cells around the blade
  periodic   the two sides of the sector that repeat
  grading    size of the last cell divided by the size of the first cell
"""

# Multiplies all cell counts: 1 = coarse mesh (about 450 000 cells in total).
# The number of cells grows with REFINE cubed, so 1.26 gives about twice as many.
REFINE = 1.0

# Interface between the guide vanes and the runner. The vanes end at -54.7, the runner starts at -31.5.
Z_GUIDEVANE_RUNNER = -34.5


def cells(n):
    return max(1, round(n * REFINE))


strut = dict(
    # number of cells
    cells_ring=7,  # through the ring, from the wall outwards
    cells_side=11,  # from the ring to the periodic side
    cells_front=9,  # in front of the leading edge, on each side of it
    cells_along_blade=(8, 8, 8, 8, 8, 8),  # one number per block, leading to trailing edge
    cells_upstream=9,  # from the front of the ogive to the ring
    cells_wake=28,  # from the trailing edge to the outlet
    cells_span=(7, 7, 7, 6, 6),  # one number per layer, hub to shroud
    cells_pipe=22,  # inlet pipe in front of the ogive
    # position of the span layers, 0 = hub and 1 = shroud
    span=(0, 0.15, 0.4, 0.7, 0.9, 1),
    # wall distances
    first_cell=0.5,  # at hub and shroud
    ring_thickness=(5.0, 7.0),  # at the leading edge, along the blade
    # grading
    grading_ring=2.4,  # from the wall outwards
    grading_side=0.2,  # first row, from the periodic side to the ring
    grading_upstream=0.5,
    grading_wake=3.0,
    grading_pipe=0.3,
    grading_core=0.7,  # around the axis
    # radius of the block on the axis: at the periodic sides, in front of the strut
    core_radius=(4.5, 5.6),
    # block layout (see scripts/layout.py)
    front_length=0.09,  # part of the blade that belongs to the front blocks
    front_stiffness=30,  # how firmly that length is kept
    clustering=1.3,  # smaller blocks towards the leading and trailing edges
)

guidevane = dict(
    cells_ring=6,
    cells_side=10,
    cells_front=8,
    cells_along_blade=(9, 7, 7, 7, 7, 9),
    cells_upstream=16,
    cells_wake=18,
    cells_span=(7, 6, 6, 6, 7),
    span=(0, 0.12, 0.37, 0.63, 0.88, 1),
    first_cell=0.3,
    ring_thickness=(2.4, 2.6),
    grading_ring=2.4,
    grading_side=0.4,
    grading_upstream=0.22,
    grading_wake=2.5,
    front_length=0.045,
    front_stiffness=20,
    clustering=1.6,
)

runner = dict(
    cells_ring=6,
    cells_side=12,
    cells_front=8,
    cells_along_blade=(8, 7, 7, 7, 7, 7, 7, 8),
    cells_upstream=6,
    cells_wake=9,
    cells_span=(7, 6, 6, 6, 7),
    span=(0, 0.12, 0.37, 0.63, 0.88, 1),
    first_cell=0.3,
    ring_thickness=(1.4, 2.4),
    grading_ring=2.4,
    grading_side=0.35,
    grading_upstream=1.0,
    grading_wake=1.0,
    front_length=0.04,
    front_stiffness=100,
    clustering=1.6,
)

drafttube = dict(
    sector=36,  # degrees, same as one runner passage
    cells_theta=24,
    cells_radial=15,  # hub to middle, and again middle to wall
    cells_core=12,  # around the axis, behind the hub
    first_cell=0.35,  # at hub and wall
    # The draft tube is cut into 7 pieces along z, from the runner to the outlet
    cells_axial=(16, 21, 15, 26, 26, 14, 24),
    grading_axial=(1.0, 1.0, 1.6, 1.8, 1.4, 1.5, 3.0),
)

COMPONENTS = dict(strut=strut, guidevane=guidevane, runner=runner, drafttube=drafttube)
