"""Block layout around one blade, on one span surface.

The span surface is unrolled to a plane with the coordinates m (flow direction) and theta.
m is scaled with the radius, dm = ds / r, so angles in the plane are the same as in 3D.
The blade is in the middle, with a ring of constant thickness around it that is open at the
trailing edge:

    theta
      ^    +-----------+-----------------------+--------+   periodic side
      |    |           |  side                 |        |
      |    |           +-----------------------+        |
      |    | upstream  |  ring    blade        |  wake  |
      |    |           +-----------------------+        |
      |    |           |  side                 |        |
      |    +-----------+-----------------------+--------+   periodic side
      +--> m

The layout is found with a coarse grid of 4 or 2 cells per block. Its nodes are moved until
the cells are as rectangular as possible (the function "energy" is minimised):

  - most nodes move freely
  - nodes at the inlet and outlet slide along theta
  - nodes on the blade and on the ring edge slide along these curves
  - the nodes on the two periodic sides are the same nodes, one pitch apart, so they always match

In the node arrays, a negative number -n-1 means "node n, moved by one pitch".
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

# coarse grid: cells per block
N_SIDE, N_FRONT, N_UPSTREAM, N_WAKE = 4, 2, 4, 4

# weights in the energy
W_SHAPE, W_ANGLE, W_SIZE = 1.0, 0.7, 0.3  # shape of the cells
W_KINK = 10.0  # grid lines should cross the ring edge without a kink
W_WALL, W_EDGE = 3.0, 0.5  # keep the spacing of the nodes along the wall and the ring edge
EDGE_FRONT_STIFFNESS = 4.0

N_TABLE = 800  # intervals in the tables along the blade
N_NOSE = 16  # intervals around the leading edge where the direction of the ring is smoothed


class Node:
    """kind: free, inlet, outlet, wall, ring or fixed. Wall and ring nodes have a side and a
    position s along the blade. A tied node follows another one: s = factor * s of that node."""

    def __init__(self, kind, x, side=0, s=None, tied_to=None, factor=1.0):
        self.kind, self.x = kind, np.array(x, float)
        self.side, self.s, self.tied_to, self.factor = side, s, tied_to, factor


def mix(a, b, t):
    return a + (b - a) * t


def at(table, s):
    """Point at the position s in a table of points along the blade."""
    grid = np.arange(len(table)) / N_TABLE
    return np.stack([np.interp(s, grid, table[:, 0]), np.interp(s, grid, table[:, 1])], axis=-1)


def turn(a, b, t):
    """Unit vectors that turn from the direction of a (t = 0) to the direction of b (t = 1)."""
    start, end = np.arctan2(a[1], a[0]), np.arctan2(b[1], b[0])
    angle = start + t * ((end - start + np.pi) % (2 * np.pi) - np.pi)
    return np.c_[np.cos(angle), np.sin(angle)]


class Layout:
    def __init__(self, row, f, settings, z_front=None, inlet_z=None):
        """z_front: start of the layout, if it is not the inlet of the row
        inlet_z: optional function z(theta) that prescribes the first grid line"""
        self.row, self.f, self.settings = row, f, settings
        self.inlet_z = inlet_z
        self.steps = 2 * len(settings["cells_along_blade"])
        self._unroll(z_front if z_front is not None else row.z_in)
        self._make_blade_and_ring()
        self._make_nodes()
        self._number_unknowns()
        self._collect_cells()
        if inlet_z is not None:
            self._fix_inlet_corners()

    # ---------------------------------------------------------------- geometry in the plane

    def _unroll(self, z_front):
        row = self.row
        z = np.linspace(min(z_front, row.z_in) - 1, row.z_out + 1, 8001)
        r = np.asarray(row.radius(self.f, z), float)
        dm = np.hypot(np.diff(z), np.diff(r)) * 2 / (r[1:] + r[:-1])
        self._z, self._m = z, np.r_[0, np.cumsum(dm)]
        self.m_in, self.m_out = self.m_of_z(z_front), self.m_of_z(row.z_out)

    def m_of_z(self, z):
        return np.interp(z, self._z, self._m)

    def z_of_m(self, m):
        return np.interp(m, self._m, self._z)

    def _make_blade_and_ring(self):
        """Tables of points on the blade surface and on the ring edge, for both sides."""
        s = np.linspace(0, 1, N_TABLE + 1)
        self.blade, self.ring = {}, {}
        for sign in (1, -1):
            points = self.row.side(self.f, sign, s)
            self.blade[sign] = np.c_[self.m_of_z(points[:, 0]), points[:, 1]]

        # both sides use the same normal at the leading edge
        inwards = self.blade[1][25] + self.blade[-1][25] - 2 * self.blade[1][0]
        for sign in (1, -1):
            points = self.blade[sign]
            tangent = np.gradient(points, s, axis=0, edge_order=2)
            normal = np.c_[-tangent[:, 1], tangent[:, 0]] * sign
            normal /= np.hypot(*normal.T)[:, None]
            normal[:N_NOSE] = turn(-inwards, normal[N_NOSE], np.arange(N_NOSE) / N_NOSE)
            r = self.row.radius(self.f, self.z_of_m(points[:, 0]))
            edge = points + normal * (self._ring_thickness(points[:, 1], s, r) / r)[:, None]
            # continue straight behind the trailing edge, so that nodes can slide past it
            step = (edge[-1] - edge[-9]) / 8
            self.ring[sign] = np.vstack([edge, edge[-1] + np.arange(1, 321)[:, None] * step])

    def _ring_thickness(self, theta, s, r):
        """In mm. Thinner towards the hub, where there is less space."""
        front, along = self.settings["ring_thickness"]
        w = np.clip(s / 0.25, 0, 1)
        thickness = (front + (along - front) * w * w * (3 - 2 * w)) * np.sqrt(r / 75.0)
        if "core_radius" not in self.settings:
            return thickness
        # the struts almost touch each other near the axis: use at most 35 % of the gap
        gap = (self.row.pitch / 2 - np.abs(theta)) * r
        return (thickness**-4 + (0.35 * gap) ** -4) ** -0.25

    def _camber(self, s):
        return 0.5 * (at(self.blade[1], s) + at(self.blade[-1], s))

    # ---------------------------------------------------------------- nodes

    def _add(self, *args, **kwargs):
        self.nodes.append(Node(*args, **kwargs))
        return len(self.nodes) - 1

    def _add_on(self, kind, side, s, **kwargs):
        table = self.blade if kind == "wall" else self.ring
        return self._add(kind, at(table[side], s), side=side, s=s, **kwargs)

    def _start(self, n):
        """Start position of a node."""
        if n < 0:
            return self.nodes[-n - 1].x + [0, self.row.pitch]
        return self.nodes[n].x

    def _make_nodes(self):
        self.nodes = []

        # positions of the nodes along the blade, clustered at both ends
        beta, front = self.settings["clustering"], self.settings["front_length"]
        t = np.linspace(-1, 1, self.steps + 1)
        t = 0.5 * (1 + np.tanh(beta * t) / np.tanh(beta))
        self.s_wanted = front + (1 - front) * t

        self._make_side_nodes()
        self._make_upstream_nodes()
        self._make_ring_nodes()
        self._make_wake_nodes()

    def _make_side_nodes(self):
        """Between the ring and the periodic sides: arrays [along the blade, across]."""
        last, half_pitch = self.steps, np.array([0, self.row.pitch / 2])
        self.plus = np.empty((last + 1, N_SIDE + 1), int)  # ring ... periodic side
        self.minus = np.empty((last + 1, N_SIDE + 1), int)  # periodic side ... ring
        for i, s in enumerate(self.s_wanted):
            middle = self._camber(s)
            edge_plus, edge_minus = at(self.ring[1], s), at(self.ring[-1], s)
            periodic = self._add("free", middle - half_pitch)
            self.minus[i, 0], self.plus[i, -1] = periodic, -periodic - 1
            if i < last:
                self.plus[i, 0] = self._add_on("ring", 1, s)
                self.minus[i, -1] = self._add_on("ring", -1, s)
            else:  # the end of the ring can move freely
                self.plus[i, 0] = self._add("free", edge_plus)
                self.minus[i, -1] = self._add("free", edge_minus)
            for j in range(1, N_SIDE):
                self.plus[i, j] = self._add("free", mix(edge_plus, middle + half_pitch, j / N_SIDE))
                self.minus[i, j] = self._add("free", mix(middle - half_pitch, edge_minus, j / N_SIDE))

    def _make_upstream_nodes(self):
        """Inlet to ring: array [along the flow, across]."""
        n_across = 2 * N_SIDE + 2 * N_FRONT
        middle = N_SIDE + N_FRONT  # grid line that ends at the leading edge
        self.upstream = up = np.empty((N_UPSTREAM + 1, n_across + 1), int)

        # last line: around the front of the ring. These nodes follow the first ring nodes.
        up[-1, : N_SIDE + 1] = self.minus[0]
        up[-1, N_SIDE + 2 * N_FRONT :] = self.plus[0]
        for k in range(1, N_FRONT):
            part = 1 - k / N_FRONT
            s = self.s_wanted[0] * part
            up[-1, N_SIDE + k] = self._add_on("ring", -1, s, tied_to=self.minus[0, -1], factor=part)
            up[-1, n_across - N_SIDE - k] = self._add_on("ring", 1, s, tied_to=self.plus[0, 0], factor=part)
        up[-1, middle] = self._add("fixed", at(self.ring[1], 0.0))

        for i in range(N_UPSTREAM):
            for j in range(n_across):
                m, theta = self._start(up[-1, j])
                kind = "free"
                if i == 0:
                    corner = self.inlet_z is not None and j in (0, middle)
                    kind = "fixed" if corner else "inlet"
                up[i, j] = self._add(kind, [mix(self.m_in, m, i / N_UPSTREAM), theta])
            up[i, -1] = -up[i, 0] - 1

    def _make_ring_nodes(self):
        """Ring: arrays [along the blade, (lower theta, higher theta)]. Also the kink triples."""
        last = self.steps
        self.trailing_edge = self._add("fixed", at(self.blade[1], 1.0), s=1.0)
        self.ring_plus = np.empty((last + 1, 2), int)
        self.ring_minus = np.empty((last + 1, 2), int)
        for i in range(last):
            self.ring_plus[i] = self._add_on("wall", 1, self.s_wanted[i]), self.plus[i, 0]
            self.ring_minus[i] = self.minus[i, -1], self._add_on("wall", -1, self.s_wanted[i])
        self.ring_plus[last] = self.trailing_edge, self.plus[last, 0]
        self.ring_minus[last] = self.minus[last, -1], self.trailing_edge
        self.wall_plus, self.wall_minus = self.ring_plus[:, 0], self.ring_minus[:, 1]

        # wall node, ring edge node and the next node should be on a straight line
        self.triples = np.array(
            [[self.wall_plus[i], self.plus[i, 0], self.plus[i, 1]] for i in range(1, last)]
            + [[self.wall_minus[i], self.minus[i, -1], self.minus[i, -2]] for i in range(1, last)]
        )

    def _make_wake_nodes(self):
        """Trailing edge to outlet: array [along the flow, across]."""
        first = np.r_[self.minus[-1], [self.trailing_edge], self.plus[-1]]
        self.wake = np.empty((N_WAKE + 1, len(first)), int)
        self.wake[0] = first

        # the grid lines leave the blade in the direction of the trailing edge and bend back a little
        m_te, theta_te = self._camber(1.0)
        dm, dtheta = self._camber(1.0) - self._camber(1.0 - 0.05)
        slope, length = dtheta / dm, self.m_out - m_te
        for i in range(1, N_WAKE + 1):
            u = i / N_WAKE
            centre = theta_te + slope * length * (u - 0.35 * u**2)
            kind = "outlet" if i == N_WAKE else "free"
            for j in range(len(first) - 1):
                m, theta = self._start(first[j])
                self.wake[i, j] = self._add(kind, [mix(m, self.m_out, u), centre + (theta - theta_te)])
            self.wake[i, -1] = -self.wake[i, 0] - 1

    # ---------------------------------------------------------------- unknowns

    def _number_unknowns(self):
        """All unknowns are in one vector q: (m, theta) of the free nodes, theta of the inlet
        and outlet nodes, and s of the nodes on the blade and on the ring edge."""
        nodes = self.nodes
        self.index = np.full(len(nodes), -1)  # position in q
        self.factor = np.array([node.factor for node in nodes])
        size = 0
        for n, node in enumerate(nodes):
            if node.kind == "fixed" or node.tied_to is not None:
                continue
            self.index[n] = size
            size += 2 if node.kind == "free" else 1
        for n, node in enumerate(nodes):
            if node.tied_to is not None:
                self.index[n] = self.index[node.tied_to]

        kinds = np.array([node.kind for node in nodes])
        self.free = np.where(kinds == "free")[0]
        self.inlet = np.where(kinds == "inlet")[0]
        self.outlet = np.where(kinds == "outlet")[0]
        self.sliding = np.where((kinds == "ring") | (kinds == "wall"))[0]
        self.scalar = np.r_[self.inlet, self.outlet, self.sliding]  # nodes with one unknown

        # for each curve: the nodes on it, the curve and its derivative, the largest s
        self.curves = []
        for kind, tables, s_max in (("ring", self.ring, 1.4), ("wall", self.blade, 1.0)):
            for sign in (1, -1):
                on_curve = [n for n in self.sliding if nodes[n].kind == kind and nodes[n].side == sign]
                spline = CubicSpline(np.arange(len(tables[sign])) / N_TABLE, tables[sign])
                self.curves.append((np.array(on_curve), spline, spline.derivative(), s_max))

        self.x_start = np.array([node.x for node in nodes])
        self.q_start = np.zeros(size)
        self.q_start[self.index[self.free]] = self.x_start[self.free, 0]
        self.q_start[self.index[self.free] + 1] = self.x_start[self.free, 1]
        for group in (self.inlet, self.outlet):
            self.q_start[self.index[group]] = self.x_start[group, 1]
        for n in self.sliding:
            self.q_start[self.index[n]] = nodes[n].s / nodes[n].factor

    def _fix_inlet_corners(self):
        for n, theta in ((self.upstream[0, 0], -self.row.pitch / 2), (self.upstream[0, N_SIDE + N_FRONT], 0.0)):
            self.x_start[n] = self.inlet_m(theta), theta

    def inlet_m(self, theta):
        return self.m_of_z(self.inlet_z(theta))

    def _positions(self, q):
        """Positions of all nodes, and their derivative for the nodes with one unknown."""
        x, dx = self.x_start.copy(), np.zeros_like(self.x_start)
        x[self.free, 0] = q[self.index[self.free]]
        x[self.free, 1] = q[self.index[self.free] + 1]

        for group, m in ((self.inlet, self.m_in), (self.outlet, self.m_out)):
            x[group, 0], x[group, 1] = m, q[self.index[group]]
            dx[group, 1] = 1
        if self.inlet_z is not None:
            theta = x[self.inlet, 1]
            x[self.inlet, 0] = self.inlet_m(theta)
            dx[self.inlet, 0] = (self.inlet_m(theta + 1e-5) - self.inlet_m(theta - 1e-5)) / 2e-5

        for group, curve, derivative, s_max in self.curves:
            s = np.clip(q[self.index[group]] * self.factor[group], 0, s_max)
            x[group] = curve(s)
            dx[group] = derivative(s) * self.factor[group, None]
        return x, dx

    # ---------------------------------------------------------------- cells and energy

    def _collect_cells(self):
        """Corner nodes of all coarse cells, and the average cell size of the block they are in."""
        cells, sizes = [], []

        def add(nodes, first, last):
            nodes = nodes[:, first : last + 1]
            x = np.array([[self._start(n) for n in line] for line in nodes])
            along = np.linalg.norm(np.diff(x, axis=0), axis=-1).mean()
            across = np.linalg.norm(np.diff(x, axis=1), axis=-1).mean()
            for i in range(nodes.shape[0] - 1):
                for j in range(nodes.shape[1] - 1):
                    cells.append([nodes[i, j], nodes[i, j + 1], nodes[i + 1, j + 1], nodes[i + 1, j]])
                    sizes.append((across, along))

        front_end = N_SIDE + 2 * N_FRONT
        add(self.upstream, 0, N_SIDE)
        add(self.upstream, N_SIDE, front_end)
        add(self.upstream, front_end, front_end + N_SIDE)
        add(self.plus, 0, N_SIDE)
        add(self.minus, 0, N_SIDE)
        add(self.wake, 0, N_SIDE)
        add(self.wake, N_SIDE, N_SIDE + 1)
        add(self.wake, N_SIDE + 1, N_SIDE + 2)
        add(self.wake, N_SIDE + 2, 2 * N_SIDE + 2)
        add(self.ring_plus, 0, 1)
        add(self.ring_minus, 0, 1)

        cells = np.array(cells)
        self.cells = np.where(cells < 0, -cells - 1, cells)
        self.cell_shift = np.where(cells < 0, self.row.pitch, 0.0)
        self.across, self.along = np.array(sizes).T

    def _cell_corners(self, x):
        corners = x[self.cells]
        corners[..., 1] += self.cell_shift
        return corners

    def _cell_energy(self, x, eps):
        """Energy of the cell shapes and its derivative with respect to the node positions.

        At each corner of a cell, u and v are the two edges and "area" is their cross product.
        eps makes it possible to start with folded cells: "size" stays positive, but gets very
        small (and the energy very large) when the area is negative.
        """
        corners = self._cell_corners(x)
        slope = np.zeros_like(corners)
        energy = 0.0
        wanted_area = self.across * self.along
        for a in range(4):
            b, d = (a + 1) % 4, (a + 3) % 4
            u, v = corners[:, b] - corners[:, a], corners[:, d] - corners[:, a]
            u_wanted, v_wanted = (self.across, self.along) if a % 2 == 0 else (self.along, self.across)
            uu, vv = (u**2).sum(1), (v**2).sum(1)

            area = (u[:, 1] * v[:, 0] - u[:, 0] * v[:, 1]) / wanted_area
            root = np.sqrt(area**2 + 4 * eps**2)
            size = np.where(area > 0, 0.5 * (area + root), 2 * eps**2 / (root - np.minimum(area, 0)))

            shape = uu / u_wanted**2 + vv / v_wanted**2  # 2 * size for the wanted shape
            angle = uu * vv / (size * wanted_area) ** 2  # 1 for a right angle
            energy += (W_SHAPE * shape / (2 * size) + W_ANGLE * angle**2 / 2 + W_SIZE * (size + 1 / size) / 4).sum()

            # derivatives with respect to u and v
            d_size = -W_SHAPE * shape / (2 * size**2) - 2 * W_ANGLE * angle**2 / size + W_SIZE * (1 - 1 / size**2) / 4
            d_area = d_size * size / root / wanted_area
            d_uu = W_SHAPE / (2 * size * u_wanted**2) + W_ANGLE * angle * vv / (size * wanted_area) ** 2
            d_vv = W_SHAPE / (2 * size * v_wanted**2) + W_ANGLE * angle * uu / (size * wanted_area) ** 2
            du = 2 * d_uu[:, None] * u + d_area[:, None] * np.c_[-v[:, 1], v[:, 0]]
            dv = 2 * d_vv[:, None] * v + d_area[:, None] * np.c_[u[:, 1], -u[:, 0]]
            slope[:, b] += du
            slope[:, d] += dv
            slope[:, a] -= du + dv

        gradient = np.zeros_like(x)
        np.add.at(gradient, self.cells, slope)
        return energy, gradient

    def _kink_energy(self, x):
        """1 - cos(kink angle) of the grid lines at the ring edge."""
        wall, edge, outer = (x[self.triples[:, k]] for k in range(3))
        u, v = edge - wall, outer - edge
        nu, nv = np.hypot(*u.T), np.hypot(*v.T)
        cos = (u * v).sum(1) / (nu * nv)
        du = -W_KINK * (v / (nu * nv)[:, None] - (cos / nu**2)[:, None] * u)
        dv = -W_KINK * (u / (nu * nv)[:, None] - (cos / nv**2)[:, None] * v)
        gradient = np.zeros_like(x)
        np.add.at(gradient, self.triples[:, 0], -du)
        np.add.at(gradient, self.triples[:, 1], du - dv)
        np.add.at(gradient, self.triples[:, 2], dv)
        return W_KINK * (1 - cos).sum(), gradient

    def _spring_energy(self, q):
        """Springs between the nodes along the wall and the ring edge."""
        energy, gradient = 0.0, np.zeros_like(q)
        front = self.settings["front_stiffness"]
        wanted = np.diff(self.s_wanted)
        for line, stiffness, front_stiffness in (
            (self.wall_plus, W_WALL, front),
            (self.wall_minus, W_WALL, front),
            (self.plus[:, 0], W_EDGE, EDGE_FRONT_STIFFNESS),
            (self.minus[:, -1], W_EDGE, EDGE_FRONT_STIFFNESS),
        ):
            i = self.index[line[:-1]]
            s = np.r_[q[i], 1.0]
            stretch = np.diff(s) / wanted - 1
            energy += stiffness * (stretch**2).sum()
            force = 2 * stiffness * stretch / wanted
            gradient[i] -= force
            gradient[i[1:]] += force[:-1]
            # the first spring is attached to the leading edge
            stretch = s[0] / self.s_wanted[0] - 1
            energy += front_stiffness * stretch**2
            gradient[i[0]] += 2 * front_stiffness * stretch / self.s_wanted[0]
        return energy, gradient

    def _energy(self, q, eps):
        x, dx = self._positions(q)
        cell_energy, cell_gradient = self._cell_energy(x, eps)
        kink_energy, kink_gradient = self._kink_energy(x)
        spring_energy, gradient = self._spring_energy(q)

        # from node positions to unknowns
        slope = cell_gradient + kink_gradient
        gradient[self.index[self.free]] += slope[self.free, 0]
        gradient[self.index[self.free] + 1] += slope[self.free, 1]
        np.add.at(gradient, self.index[self.scalar], (slope[self.scalar] * dx[self.scalar]).sum(1))
        return cell_energy + kink_energy + spring_energy, gradient

    # ---------------------------------------------------------------- solution

    def solve(self, neighbour=None):
        """Minimise the energy. neighbour: solved layout of a nearby span surface to start from."""
        # the hub of the strut has fewer unknowns than the other levels and always starts fresh
        if neighbour is None or len(neighbour.q) != len(self.q_start):
            q, eps_steps = self.q_start.copy(), (0.3, 0.1, 0.03, 0.01)
        else:
            q, eps_steps = self.q_start + neighbour.q - neighbour.q_start, (0.03, 0.01)

        # give s the same scale as the other unknowns
        scale = np.ones(len(q))
        scale[self.index[self.sliding]] = 1 / np.hypot(*(self.blade[1][-1] - self.blade[1][0]))

        options = dict(maxiter=600, maxfun=1500, maxcor=30, ftol=1e-9, gtol=1e-6)
        for eps in eps_steps:

            def scaled_energy(y):
                energy, gradient = self._energy(y * scale, eps)
                return energy, gradient * scale

            for _ in range(6):  # restart, because the search can get stuck while cells unfold
                before = scaled_energy(q / scale)[0]
                result = minimize(scaled_energy, q / scale, jac=True, method="L-BFGS-B", options=options)
                q = result.x * scale
                if before - result.fun < 1e-5 * abs(before):
                    break
        self.q, self.x = q, self._positions(q)[0]
        return self

    def position(self, n):
        """(m, theta) of a node in the solved layout."""
        return self.x[n] if n >= 0 else self.x[-n - 1] + [0, self.row.pitch]

    def s_of(self, n):
        """Position along the blade of a wall or ring node."""
        return self.q[self.index[n]] * self.factor[n] if self.index[n] >= 0 else self.nodes[n].s

    def worst_angle(self):
        """Largest deviation from 90 degrees in the coarse cells."""
        corners = self._cell_corners(self.x)
        worst = 0.0
        for a in range(4):
            u = corners[:, (a + 1) % 4] - corners[:, a]
            v = corners[:, (a + 3) % 4] - corners[:, a]
            angle = np.degrees(np.arctan2(u[:, 1] * v[:, 0] - u[:, 0] * v[:, 1], (u * v).sum(1)))
            worst = max(worst, np.abs(angle - 90).max())
        return worst
