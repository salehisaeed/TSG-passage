r"""The strut passage: a normal blade passage, plus the inlet pipe in front of the ogive.

The hub ends at the nose of the ogive, on the axis. The passage blocks therefore stop at a small
core around the axis. The core is filled with four blocks, from the inlet to the nose:

            D
           / \            A  on the axis
         MD   F2          B  on the first periodic side
         / \ /  \         C  in front of the strut
        A   E    C        D  on the second periodic side
         \ / \  /
         MB   F1          B-F1-C-F2-D is the first grid line on the hub
           \ /
            B
"""
import classy_blocks as cb
import numpy as np

import geometry as geo
from passage import Passage, chop, make_face


class StrutPassage(Passage):
    # -------------------------------------------------------- start of the layouts

    def layout_start(self, f):
        if f > 0:
            return dict(z_front=self._z_before_strut(f))
        return dict(
            z_front=float(self._z_of_hub(self.settings["core_radius"][0])),
            inlet_z=lambda theta: self._z_of_hub(self._core_outline(theta)),
        )

    @staticmethod
    def _z_of_hub(r):
        """Where the ogive has the radius r."""
        z = np.linspace(-234.5, -200, 20001)
        return np.interp(r, geo.ogive(z), z)

    def _core_outline(self, theta):
        """Radius of the core: between a circle and a square with one corner at theta = 0."""
        side, front = self.settings["core_radius"]
        t = np.clip(np.abs(np.asarray(theta, float)), 0, np.pi / 4)
        x, y = side * np.cos(np.pi / 4), side * np.sin(np.pi / 4)
        square = front * y / (y * np.cos(t) + (front - x) * np.sin(t))
        circle = front + (side - front) * t / (np.pi / 4)
        return 0.6 * square + 0.4 * circle

    def _z_before_strut(self, f):
        """A position 7.5 to 11.5 mm in front of the leading edge (bisection in the radius)."""
        low, high = 0.0, geo.R_SHROUD
        for _ in range(60):
            r = (low + high) / 2
            z = self.row.Z0_LE - self.row.LEAN * r - 7.5 - 4 * f
            if r < self.row.radius(f, z):
                low = r
            else:
                high = r
        return float(z)

    # -------------------------------------------------------- hub surface

    def surfaces(self):
        return {"shroudSurface": geo.cylinder(geo.R_SHROUD), "hubSurface": geo.surface("hubSurface")}

    def write_surfaces(self, folder):
        z = np.r_[np.linspace(geo.Z_NOSE, geo.Z_STRUT_GUIDEVANE, 1200), -130.0]
        r = np.clip(geo.ogive(np.minimum(z, geo.Z_STRUT_GUIDEVANE)), 0, geo.R_HUB)
        geo.write_obj(folder / "hubSurface.obj.gz", z, r, sector=np.pi / 2)

    # -------------------------------------------------------- inlet pipe

    def add_inlet(self, mesh):
        columns = (("P-", "O-", "side-"), ("O-", "O0", "front-"), ("O0", "O+", "front+"), ("O+", "P+", "side+"))
        for a, b, column_type in columns:
            for k in self.layers:
                mesh.add(self._pipe_block(("in", a), ("in", b), column_type, k))
        for block in self._core_blocks():
            mesh.add(block)

    def _at_inlet(self, points):
        """The same points, moved to the inlet plane."""
        points = np.array(points, float)
        points[..., 2] = self.row.z_in
        return points

    def _pipe_block(self, a, b, column_type, k):
        """Block from the inlet to the first grid line of the passage."""
        faces = []
        for level in (k, k + 1):
            start, end = self.corners[a, level], self.corners[b, level]
            curve = self.edge(a, b, level)[1:-1]
            corners = [self._at_inlet(start), self._at_inlet(end), end, start]
            faces.append(cb.Face(corners, [cb.Spline(self._at_inlet(curve)), None, cb.Spline(curve[::-1]), None]))
        block = cb.Loft(*faces)
        block.add_side_edge(0, cb.Spline(self._at_inlet(self.span_edges[a][k])))
        block.add_side_edge(1, cb.Spline(self._at_inlet(self.span_edges[b][k])))
        block.add_side_edge(2, cb.Spline(self.span_edges[b][k]))
        block.add_side_edge(3, cb.Spline(self.span_edges[a][k]))

        chop(block, 0, *self.cells_across(column_type))
        chop(block, 1, *self.cells_along("pipe"))
        chop(block, 2, *self.cells_spanwise(k))
        if column_type.startswith("side"):
            self.chop_first_row(block, 0, 1, column_type, k)
            self.chop_first_row(block, 3, 2, column_type, k)

        block.set_patch("front", "STR_INLET")
        if k == self.layers[-1]:
            block.set_patch("top", "STR_WALL")
            block.project_side("top", "shroudSurface")
        if column_type == "side-":
            block.set_patch("left", "STR_PER1_raw")
        if column_type == "side+":
            block.set_patch("right", "STR_PER2_raw")
        return block

    def _core_blocks(self):
        """The four blocks around the axis, see the sketch at the top. Corners are (x, y)."""
        A = np.zeros(2)
        B, F1, C, F2, D = (self.corners[("in", column), 0][:2] for column in ("P-", "O-", "O0", "O+", "P+"))
        length_1, length_2 = np.linalg.norm(F1 - B), np.linalg.norm(C - F1)
        MB = B * length_1 / (length_1 + length_2)
        MD = np.array([-MB[1], MB[0]])  # MB turned by 90 degrees
        x = 0.5 * (F1[0] + F2[0] + MB[0] + MD[0]) - 0.25 * (B[0] + C[0] + D[0])
        E = 0.5 * (MB + MD) + 0.5 * np.array([x, 0.0])

        def outline(a, b):
            return self.edge(("in", a), ("in", b), 0)[:, :2]

        # corners, column type in both directions, edges that are part of the outline
        blocks = (
            ((A, MB, E, MD), "side-", "side-", {}),
            ((MB, B, F1, E), "front-", "side-", {1: outline("P-", "O-")}),
            ((E, F1, C, F2), "front-", "front-", {1: outline("O-", "O0"), 2: outline("O0", "O+")}),
            ((MD, E, F2, D), "side-", "front-", {2: outline("O+", "P+")}),
        )
        for number, (corners, type_1, type_2, curved) in enumerate(blocks):
            curves = []
            for i in range(4):
                straight = np.linspace(corners[i], corners[(i + 1) % 4], 13)
                curves.append(curved.get(i, straight))
            inlet = make_face(self._on_inlet(corners), [self._on_inlet(c) for c in curves])
            nose = make_face(self._on_nose(corners), [self._on_nose(c) for c in curves])
            block = cb.Loft(inlet, nose)

            chop(block, 0, *self.cells_across(type_1))
            chop(block, 1, *self.cells_across(type_2))
            chop(block, 2, *self.cells_along("pipe"))

            block.set_patch("bottom", "STR_INLET")
            block.set_patch("top", "STR_NOZZLE")
            block.project_side("top", "hubSurface")
            if number in (0, 1):
                block.set_patch("front", "STR_PER1_raw")
            if number in (0, 3):
                block.set_patch("left", "STR_PER2_raw")
            yield block

    def _on_inlet(self, points):
        return np.c_[points, np.full(len(points), self.row.z_in)]

    @staticmethod
    def _on_nose(points):
        points = np.asarray(points)
        z = np.linspace(geo.Z_NOSE, -200, 20001)
        return np.c_[points, np.interp(np.hypot(*points.T), geo.ogive(z), z)]
