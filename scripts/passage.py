"""Blocks for one blade passage: strut, guide vane or runner.

The layout from layout.py is made on several span surfaces ("levels") between hub and shroud.
Blocks are then lofted from one level to the next.

Vertices have names (row, column). The rows follow the flow, the columns go across it:

  row      "in", then 0, 2, 4 ... (node number along the blade), then "out"
  column   P- P+  periodic sides
           O- O+  edge of the ring, O0 is in front of the leading edge
           B- B+  blade surface, B0 is the leading edge
           TE     trailing edge, and the grid line behind it

Blocks have a column type, which tells what the cells do across the flow:

  side- side+     periodic side to ring
  front- front+   in front of the leading edge
  ring- ring+     through the ring
"""
import classy_blocks as cb
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

import geometry as geo
from config import COMPONENTS, cells
from layout import N_FRONT, N_SIDE, Layout, at

PREFIX = dict(strut="STR", guidevane="GV", runner="RU")
ZONE = dict(strut="STRUT", guidevane="GUIDEVANE", runner="RUNNER")
WALLS = dict(  # hub, shroud, blade
    strut=("STR_NOZZLE", "STR_WALL", "STR_BLADE"),
    guidevane=("GV_HUB", "GV_SHROUD", "GV_BLADES"),
    runner=("RU_HUB", "RU_SHROUD", "RU_BLADE"),
)
STEPS = 2  # coarse cells of the layout per block along the blade


# ---------------------------------------------------------------- helpers

def to_xyz(r, z, theta):
    return np.stack(np.broadcast_arrays(r * np.cos(theta), r * np.sin(theta), z), axis=-1).astype(float)


def smooth_curve(points, n=13):
    """n points on a smooth curve through the given points."""
    points = np.asarray(points)
    if len(points) == 2:
        return points[0] + np.linspace(0, 1, n)[:, None] * (points[1] - points[0])
    t = geo.path_length(points)
    return CubicSpline(t, points)(np.linspace(0, t[-1], n))


def make_face(corners, curves):
    """Face with four curved edges; curve i goes from corner i to corner i + 1.

    classy_blocks 1.12.1 writes the last edge from corner 0 to corner 3, so it is reversed here.
    """
    inner = [curve[1:-1] for curve in curves]
    inner[3] = inner[3][::-1]
    return cb.Face(corners, [cb.Spline(points) for points in inner])


def chop(block, axis, count, grading=1.0):
    if abs(grading - 1) < 1e-9:
        block.chop(axis, count=count)
    else:
        block.chop(axis, count=count, total_expansion=float(grading))


# ---------------------------------------------------------------- one level

class Level:
    """Vertices and edges of the blocks on one span surface, in the (m, theta) plane."""

    def __init__(self, layout):
        self.layout = layout
        self.last = layout.steps
        self.points = {}  # vertex -> (m, theta)
        self.on_blade = {}  # vertex -> (side, s), only for vertices on the blade
        self.curves = {}  # (vertex, vertex) -> points
        self.spacing = {}  # (block number, column) -> length of the second / first coarse cell
        self._upstream()
        self._front()
        self._along_blade(-1, "-")
        self._along_blade(1, "+")
        self._wake()

    def curve(self, a, b):
        """Points on the edge from a to b."""
        if (a, b) in self.curves:
            return self.curves[a, b]
        if (b, a) in self.curves:
            return self.curves[b, a][::-1]
        return smooth_curve([self.points[a], self.points[b]], 7)

    def _line(self, a, b, nodes):
        """Edge from vertex a to vertex b through nodes of the layout."""
        points = [self.layout.position(n) for n in nodes]
        self.points[a], self.points[b] = points[0], points[-1]
        self.curves[a, b] = smooth_curve(points)

    def _follow(self, a, b, table, s_a, s_b):
        """Edge along the blade surface or along the edge of the ring."""
        self.curves[a, b] = at(table, np.linspace(s_a, s_b, 21))

    def _blade_vertex(self, name, side, s):
        self.on_blade[name] = (side, s)
        self.points[name] = at(self.layout.blade[side], s)

    def _upstream(self):
        lay = self.layout
        columns = {"P-": 0, "O-": N_SIDE, "O0": N_SIDE + N_FRONT, "O+": N_SIDE + 2 * N_FRONT, "P+": 2 * (N_SIDE + N_FRONT)}
        names = list(columns)
        for a, b in zip(names[:-1], names[1:]):
            start, end = ("in", a), ("in", b)
            self._line(start, end, lay.upstream[0, columns[a] : columns[b] + 1])
            if lay.inlet_z is not None:  # follow the prescribed line exactly
                curve = self.curves[start, end]
                theta = np.linspace(curve[0, 1], curve[-1, 1], 21)
                self.curves[start, end] = np.c_[lay.inlet_m(theta), theta]
        for name, j in columns.items():
            self._line(("in", name), (0, name), lay.upstream[:, j])
        self._line((0, "P-"), (0, "O-"), lay.minus[0])
        self._line((0, "O+"), (0, "P+"), lay.plus[0])

    def _front(self):
        lay = self.layout
        self._follow((0, "O-"), (0, "O0"), lay.ring[-1], lay.s_of(lay.minus[0, -1]), 0.0)
        self._follow((0, "O0"), (0, "O+"), lay.ring[1], 0.0, lay.s_of(lay.plus[0, 0]))
        self._follow((0, "B-"), (0, "B0"), lay.blade[-1], lay.s_of(lay.wall_minus[0]), 0.0)
        self._follow((0, "B0"), (0, "B+"), lay.blade[1], 0.0, lay.s_of(lay.wall_plus[0]))
        self._blade_vertex((0, "B0"), 1, 0.0)

    def _along_blade(self, side, sign):
        lay = self.layout
        P, O, B = "P" + sign, "O" + sign, "B" + sign
        if side == 1:
            across, wall, edge, periodic = lay.plus, lay.wall_plus, lay.plus[:, 0], lay.plus[:, -1]
        else:
            across, wall, edge, periodic = lay.minus, lay.wall_minus, lay.minus[:, -1], lay.minus[:, 0]

        self._blade_vertex((self.last, "TE"), 1, 1.0)
        for number, i in enumerate(range(0, self.last, STEPS)):
            j = i + STEPS
            self._blade_vertex((i, B), side, lay.s_of(wall[i]))
            self._line((i, P), (j, P), periodic[i : j + 1])
            if j < self.last:
                self._follow((i, B), (j, B), lay.blade[side], lay.s_of(wall[i]), lay.s_of(wall[j]))
                self._follow((i, O), (j, O), lay.ring[side], lay.s_of(edge[i]), lay.s_of(edge[j]))
            else:
                self._follow((i, B), (j, "TE"), lay.blade[side], lay.s_of(wall[i]), 1.0)
                # the last node of the ring is free: follow the ring edge, then go to that node
                points = at(lay.ring[side], np.linspace(lay.s_of(edge[i]), lay.s_of(edge[j - 1]), 3))
                self.curves[(i, O), (j, O)] = smooth_curve(np.vstack([points, lay.position(edge[j])]), 21)

            self.spacing[number, P] = self._node_spacing(periodic[i : j + 1])
            self.spacing[number, O] = self._node_spacing(edge[i : j + 1])
            s = [lay.s_of(n) for n in wall[i : j + 1]]
            self.spacing[number, B] = (s[2] - s[1]) / (s[1] - s[0])

            if side == 1:
                self._line((j, O), (j, P), across[j])
            else:
                self._line((j, P), (j, O), across[j])

    def _node_spacing(self, nodes):
        points = np.array([self.layout.position(n) for n in nodes])
        first, second = np.linalg.norm(np.diff(points, axis=0), axis=1)
        return second / first

    def _wake(self):
        lay = self.layout
        columns = {"P-": 0, "O-": N_SIDE, "TE": N_SIDE + 1, "O+": N_SIDE + 2, "P+": 2 * N_SIDE + 2}
        names = list(columns)
        for name, j in columns.items():
            self._line((self.last, name), ("out", name), lay.wake[:, j])
        for a, b in zip(names[:-1], names[1:]):
            self._line(("out", a), ("out", b), lay.wake[-1, columns[a] : columns[b] + 1])


def list_blocks(last):
    """All blocks of one layer, as (four vertices, column type, row type).

    The first edge goes across the flow and the second one along it. The row type is
    "upstream", "front" (ring in front of the leading edge), "wake", or the number of the
    block along the blade.
    """
    blocks = [
        ((("in", "P-"), ("in", "O-"), (0, "O-"), (0, "P-")), "side-", "upstream"),
        ((("in", "O-"), ("in", "O0"), (0, "O0"), (0, "O-")), "front-", "upstream"),
        ((("in", "O0"), ("in", "O+"), (0, "O+"), (0, "O0")), "front+", "upstream"),
        ((("in", "O+"), ("in", "P+"), (0, "P+"), (0, "O+")), "side+", "upstream"),
        (((0, "O-"), (0, "O0"), (0, "B0"), (0, "B-")), "front-", "front"),
        (((0, "O0"), (0, "O+"), (0, "B+"), (0, "B0")), "front+", "front"),
    ]
    for number, i in enumerate(range(0, last, STEPS)):
        j = i + STEPS
        wall_minus, wall_plus = ("TE", "TE") if j == last else ("B-", "B+")
        blocks += [
            (((i, "P-"), (i, "O-"), (j, "O-"), (j, "P-")), "side-", number),
            (((i, "O-"), (i, "B-"), (j, wall_minus), (j, "O-")), "ring-", number),
            (((i, "B+"), (i, "O+"), (j, "O+"), (j, wall_plus)), "ring+", number),
            (((i, "O+"), (i, "P+"), (j, "P+"), (j, "O+")), "side+", number),
        ]
    blocks += [
        (((last, "P-"), (last, "O-"), ("out", "O-"), ("out", "P-")), "side-", "wake"),
        (((last, "O-"), (last, "TE"), ("out", "TE"), ("out", "O-")), "ring-", "wake"),
        (((last, "TE"), (last, "O+"), ("out", "O+"), ("out", "TE")), "ring+", "wake"),
        (((last, "O+"), (last, "P+"), ("out", "P+"), ("out", "O+")), "side+", "wake"),
    ]
    return blocks


# ---------------------------------------------------------------- passage

class Passage:
    def __init__(self, name):
        self.name, self.settings, self.prefix = name, COMPONENTS[name], PREFIX[name]
        self.row = geo.make_row(name, self.settings)
        self.span = np.array(self.settings["span"], float)
        self.layers = range(len(self.span) - 1)
        self.levels = [Level(layout) for layout in self.solve_layouts()]
        self.last = self.levels[0].last
        self._lengths = {}

        # vertices and hub-to-shroud edges in 3D
        names = self.levels[0].points
        self.corners = {(v, k): self.to_3d(k, level.points[v])[0] for v in names for k, level in enumerate(self.levels)}
        self.span_edges = {v: self._span_edges(v) for v in names}

    def solve_layouts(self):
        """Start at mid span. Every other level starts from the solution next to it."""
        solved = {}
        for k in np.argsort(np.abs(self.span - 0.5)):
            nearest = min(solved, key=lambda i: abs(i - k), default=None)
            layout = Layout(self.row, self.span[k], self.settings, **self.layout_start(self.span[k]))
            solved[k] = layout.solve(solved.get(nearest))
            print(f"{self.name}: span {self.span[k]:.2f}, largest deviation from 90 degrees: {layout.worst_angle():.1f}")
            if layout.worst_angle() > 80:
                raise RuntimeError("The layout failed. Change ring_thickness, front_length, front_stiffness or clustering.")
        return [solved[k] for k in range(len(self.span))]

    # -------------------------------------------------------- from the plane to 3D

    def to_3d(self, k, points):
        points = np.atleast_2d(points)
        z = self.levels[k].layout.z_of_m(points[:, 0])
        return to_xyz(self.row.radius(self.span[k], z), z, points[:, 1])

    def edge(self, a, b, k):
        return self.to_3d(k, self.levels[k].curve(a, b))

    def _span_edges(self, vertex):
        """Inner points of the edges from hub to shroud, one array per layer."""
        fractions = [np.linspace(self.span[k], self.span[k + 1], 7)[1:-1] for k in self.layers]

        if vertex in self.levels[0].on_blade:  # follow the blade surface
            side = self.levels[0].on_blade[vertex][0]
            s = CubicSpline(self.span, [level.on_blade[vertex][1] for level in self.levels])
            edges = []
            for layer in fractions:
                points = []
                for f in layer:
                    z, theta = self.row.side(f, side, np.array([np.clip(s(f), 0, 1)]))[0]
                    points.append(to_xyz(self.row.radius(f, z), z, theta))
                edges.append(np.array(points))
            return edges

        table = []
        for f, level in zip(self.span, self.levels):
            m, theta = level.points[vertex]
            z = level.layout.z_of_m(m)
            table.append([float(self.row.radius(f, z)), z, theta])
        # this type of curve does not overshoot; a cubic spline folds fine cells at the ogive nose
        curve = PchipInterpolator(self.span, np.array(table))
        return [to_xyz(*curve(layer).T) for layer in fractions]

    # -------------------------------------------------------- number and size of the cells

    def cells_across(self, column_type):
        """(count, grading) in the direction of increasing theta."""
        s = self.settings
        if column_type.startswith("front"):
            return cells(s["cells_front"]), 1.0
        if column_type.startswith("ring"):
            count, grading = cells(s["cells_ring"]), s["grading_ring"]
            return count, 1 / grading if column_type == "ring-" else grading
        count, grading = cells(s["cells_side"]), s.get("grading_core", 1.0)
        return count, grading if column_type == "side-" else 1 / grading

    def cells_along(self, row_type):
        """(count, grading) in the flow direction."""
        s = self.settings
        if row_type == "front":
            return cells(s["cells_ring"]), 1 / s["grading_ring"]
        if row_type in ("upstream", "wake", "pipe"):
            return cells(s["cells_" + row_type]), s["grading_" + row_type]
        return cells(s["cells_along_blade"][row_type]), 1.0

    def cells_spanwise(self, k):
        """(count, grading) of layer k. Only the layers at the hub and at the shroud are graded."""
        wanted = self.settings["cells_span"][k]
        count = cells(wanted)
        if k not in (0, self.layers[-1]):
            return count, 1.0
        first_cell = self.settings["first_cell"] * wanted / count  # smaller if the mesh is refined
        height = (self.span[k + 1] - self.span[k]) * (geo.R_SHROUD - geo.R_HUB)
        grading = geo.growth_rate(height, first_cell, count) ** (count - 1)
        return count, grading if k == 0 else 1 / grading

    def _length(self, a, b, k):
        if (a, b, k) not in self._lengths:
            self._lengths[a, b, k] = geo.path_length(self.edge(a, b, k))[-1]
        return self._lengths[a, b, k]

    def grading_from_ring(self, vertex, far, k, count):
        """Grading of the edge from a ring vertex outwards, that continues the cells of the ring."""
        row, column = vertex
        wall = (row, "TE") if row in (self.last, "out") else (row, "B" + column[1])
        n, grading = cells(self.settings["cells_ring"]), self.settings["grading_ring"]
        q = grading ** (1 / (n - 1))
        last_cell = self._length(vertex, wall, k) * (q - 1) / (q**n - 1) * grading
        q = geo.growth_rate(self._length(vertex, far, k), last_cell * min(q, 1.2), count)
        return float(np.clip(q ** (count - 1), 0.4, 15))

    # The corners of a block are numbered 0 to 3 on the lower level and 4 to 7 on the upper level.

    def _chop_side(self, block, vertices, column_type, k):
        """Blocks next to the ring, across the flow."""
        count = cells(self.settings["cells_side"])
        for a, b in ((0, 1), (3, 2)):
            ring, far = (vertices[b], vertices[a]) if column_type == "side-" else (vertices[a], vertices[b])
            if ring[0] == "in":
                continue
            for level, corner in ((k, 0), (k + 1, 4)):
                grading = self.grading_from_ring(ring, far, level, count)
                grading = 1 / grading if column_type == "side-" else grading
                block.chop_edge(a + corner, b + corner, total_expansion=grading)

    def _chop_upstream(self, block, vertices, k):
        """Blocks in front of the ring, in the flow direction."""
        count = cells(self.settings["cells_upstream"])
        for a, b in ((0, 3), (1, 2)):
            far, ring = vertices[a], vertices[b]
            if ring[1].startswith("P"):
                continue
            for level, corner in ((k, 0), (k + 1, 4)):
                grading = 1 / self.grading_from_ring(ring, far, level, count)
                block.chop_edge(a + corner, b + corner, total_expansion=grading)

    def _chop_along_blade(self, block, vertices, number, k):
        """Blocks along the blade: use the node spacing of the layout."""
        count = cells(self.settings["cells_along_blade"][number])
        block.chop(1, count=count)
        for level, corner in ((k, 0), (k + 1, 4)):
            for a, b in ((0, 3), (1, 2)):
                spacing = float(self.levels[level].spacing[number, vertices[a][1]])
                grading = spacing ** (2 * (count - 1) / count)
                if abs(grading - 1) < 1e-6:
                    grading = 1 + 1e-6  # classy_blocks ignores a grading of exactly 1
                block.chop_edge(a + corner, b + corner, total_expansion=grading)

    def chop_first_row(self, block, a, b, column_type, k):
        """First grid line of the side blocks, from corner a to corner b."""
        grading = self.settings["grading_side"]
        grading = grading if column_type == "side-" else 1 / grading
        for level, corner in ((k, 0), (k + 1, 4)):
            if self.levels[level].layout.inlet_z is None:  # not on the core in front of the strut
                block.chop_edge(a + corner, b + corner, total_expansion=grading)

    # -------------------------------------------------------- blocks

    def build(self):
        mesh = cb.Mesh()
        mesh.add_geometry(self.surfaces())
        for vertices, column_type, row_type in list_blocks(self.last):
            for k in self.layers:
                block = self._make_block(vertices, k)
                self._set_cells(block, vertices, column_type, row_type, k)
                self._set_patches(block, column_type, row_type, k)
                mesh.add(block)
        self.add_inlet(mesh)

        for wall in WALLS[self.name]:
            mesh.modify_patch(wall, "wall")
        for block in mesh.operations:
            block.set_cell_zone(ZONE[self.name])
        return mesh

    def _make_block(self, vertices, k):
        faces = []
        for level in (k, k + 1):
            corners = [self.corners[v, level] for v in vertices]
            curves = [self.edge(vertices[i], vertices[(i + 1) % 4], level) for i in range(4)]
            faces.append(make_face(corners, curves))
        block = cb.Loft(*faces)
        for i, v in enumerate(vertices):
            block.add_side_edge(i, cb.Spline(self.span_edges[v][k]))
        return block

    def _set_cells(self, block, vertices, column_type, row_type, k):
        is_side = column_type.startswith("side")
        chop(block, 0, *self.cells_across(column_type))
        if isinstance(row_type, int):
            self._chop_along_blade(block, vertices, row_type, k)
        else:
            chop(block, 1, *self.cells_along(row_type))
        if is_side:
            self._chop_side(block, vertices, column_type, k)
        if row_type == "upstream":
            self._chop_upstream(block, vertices, k)
            if is_side:
                self.chop_first_row(block, 0, 1, column_type, k)
        chop(block, 2, *self.cells_spanwise(k))

    def _set_patches(self, block, column_type, row_type, k):
        hub, shroud, blade = WALLS[self.name]
        if k == 0:
            block.set_patch("bottom", hub)
            block.project_side("bottom", "hubSurface")
        if k == self.layers[-1]:
            block.set_patch("top", shroud)
            block.project_side("top", "shroudSurface")

        if row_type == "upstream" and self.name != "strut":
            block.set_patch("front", self.prefix + "_INLET")
        if row_type == "wake":
            block.set_patch("back", self.prefix + "_OUTLET")
        if row_type == "front":
            block.set_patch("back", blade)
        if isinstance(row_type, int):
            if column_type == "ring-":
                block.set_patch("right", blade)
            if column_type == "ring+":
                block.set_patch("left", blade)

        if column_type == "side-":
            block.set_patch("left", self.prefix + "_PER1_raw")
        if column_type == "side+":
            block.set_patch("right", self.prefix + "_PER2_raw")

    # -------------------------------------------------------- the strut changes these

    def layout_start(self, f):
        """Extra arguments for Layout; by default it starts at the inlet."""
        return {}

    def surfaces(self):
        """Hub and shroud for blockMesh."""
        return {"shroudSurface": geo.cylinder(geo.R_SHROUD), "hubSurface": geo.cylinder(geo.R_HUB)}

    def write_surfaces(self, folder):
        """Hub and shroud are cylinders, so there are no files to write."""

    def add_inlet(self, mesh):
        """Extra blocks in front of the passage."""
