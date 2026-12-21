"""Geometry of the swirl generator, in mm. z points in the flow direction.

Each blade row (strut, guide vane, runner) has two functions:

  radius(f, z)       radius of the span surface f, where f = 0 is the hub and f = 1 the shroud
  side(f, sign, s)   points (z, theta) on the blade, from the leading edge (s = 0) to the
                     trailing edge (s = 1). sign = +1 or -1 picks the side of the blade.
"""
import gzip
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, UnivariateSpline
from scipy.optimize import brentq

from config import Z_GUIDEVANE_RUNNER

DATA = Path(__file__).parent / "data"

R_HUB, R_SHROUD = 45.0, 75.0
R_OUTLET = 80.0

Z_INLET = -351.493
Z_STRUT_GUIDEVANE = -134.493
Z_RUNNER_DRAFTTUBE = 34.5
Z_NOSE = -234.51  # tip of the ogive
Z_HUB_END = 97.842  # flat end of the runner hub
Z_TEST_SECTION_END = 421.5
Z_OUTLET = 721.5  # end of the added outlet pipe

N_TABLE = 801  # points in the tables along a blade side


# ---------------------------------------------------------------- hub and shroud curves

def fit_curve(name, tolerance, start, end):
    """Smooth curve r(z) through the points in data/<name>.txt, with exact end points."""
    z, r = np.loadtxt(DATA / f"{name}.txt").T
    inside = (z > start[0] + 0.3) & (z < end[0] - 0.3)
    z = np.r_[start[0], z[inside], end[0]]
    r = np.r_[start[1], r[inside], end[1]]
    weight = np.full(len(z), 1 / tolerance)
    weight[[0, -1]] = 1e4
    return UnivariateSpline(z, r, w=weight, k=3, s=len(z))


ogive = fit_curve("ogive", 0.02, (Z_NOSE, 0.0), (Z_STRUT_GUIDEVANE, R_HUB))
drafttube_hub = fit_curve("dt_hub", 0.02, (Z_RUNNER_DRAFTTUBE, R_HUB), (Z_HUB_END, 14.99))
_wall = fit_curve("dt_wall", 0.03, (Z_RUNNER_DRAFTTUBE, R_SHROUD), (Z_TEST_SECTION_END, R_OUTLET))


def _fit_cone():
    """The diffuser is a straight cone: r = slope * z + offset."""
    z, r = np.loadtxt(DATA / "dt_wall.txt").T
    straight = (z > 220) & (z < 320)
    return np.polyfit(z[straight], r[straight], 1)


_cone = _fit_cone()
Z_CONE_END = float((R_OUTLET - _cone[1]) / _cone[0])


def drafttube_wall(z):
    """Fitted curve up to the diffuser, then the straight cone, then a pipe."""
    z = np.asarray(z, float)
    w = smoothstep((z - 180) / 40)
    r = (1 - w) * _wall(np.minimum(z, 300)) + w * np.polyval(_cone, z)
    return np.minimum(r, R_OUTLET)


def smoothstep(x):
    """0 for x < 0, 1 for x > 1, smooth in between."""
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


# ---------------------------------------------------------------- guide vane and runner

def path_length(points):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]


def split_section(x, y):
    """Split a closed blade section into its two sides, leading to trailing edge.

    x is the axial and y the tangential coordinate. Returns {+1: points, -1: points}.
    """
    # start at the trailing edge, remove double points and close the curve
    start = int(np.argmax(x))
    x, y = np.roll(x, -start), np.roll(y, -start)
    keep = np.hypot(np.diff(x, append=x[0]), np.diff(y, append=y[0])) > 1e-3
    points = np.c_[x[keep], y[keep]]
    points = np.vstack([points, points[0]])

    t = path_length(points)
    outline = CubicSpline(t, points, bc_type="natural")(np.linspace(0, t[-1], 6001))

    # the leading edge is the point furthest from the trailing edge
    le = np.argmax(np.linalg.norm(outline - outline[0], axis=1))
    a, b = outline[: le + 1][::-1], outline[le:]
    if a[len(a) // 2, 1] < b[len(b) // 2, 1]:
        a, b = b, a
    return {1: resample(a), -1: resample(b)}


def resample(points):
    """Points at equal distances along the curve."""
    s = path_length(points)
    s /= s[-1]
    grid = np.linspace(0, 1, N_TABLE)
    return np.c_[np.interp(grid, s, points[:, 0]), np.interp(grid, s, points[:, 1])]


def read_profiles(file):
    """Blade sections (x, y, z) in mm from a BladeGen/TurboGrid .crv file in metres."""
    sections = []
    for line in open(DATA / file):
        if line.startswith("# Profile"):
            sections.append([])
        elif line.strip() and line[0] != "#":
            sections[-1].append([float(v) * 1e3 for v in line.split()])
    return [np.array(section) for section in sections]


class BladeRow:
    """Guide vane or runner, between two cylinders."""

    def __init__(self, file, n_blades, z_in, z_out, z_shift, rotate=0.0):
        self.pitch = 2 * np.pi / n_blades
        self.z_in, self.z_out = z_in, z_out

        radii, tables = [], {1: [], -1: []}
        for p in read_profiles(file):
            r = np.hypot(p[:, 0], p[:, 1]).mean()
            theta = np.unwrap(np.arctan2(p[:, 1], p[:, 0])) + np.radians(rotate)
            radii.append(r)
            for sign, points in split_section(p[:, 2] + z_shift, theta * r).items():
                points[:, 1] /= r
                tables[sign].append(points)
        # interpolate between the sections in the radial direction
        self._sides = {sign: CubicSpline(radii, np.array(t), axis=0) for sign, t in tables.items()}

    def radius(self, f, z):
        return np.full_like(np.asarray(z, float), R_HUB + f * (R_SHROUD - R_HUB))

    def side(self, f, sign, s):
        table = self._table(round(f, 9), sign)
        grid = np.linspace(0, 1, N_TABLE)
        return np.c_[np.interp(s, grid, table[:, 0]), np.interp(s, grid, table[:, 1])]

    @lru_cache(maxsize=512)
    def _table(self, f, sign):
        return self._sides[sign](R_HUB + f * (R_SHROUD - R_HUB))


# ---------------------------------------------------------------- strut

class StrutRow:
    """Strut on the ogive.

    The strut has the same section everywhere, but leans: z = z0 - LEAN * x, where z0 is the
    position in the section. In front of the ogive, the hub surface continues as a small
    cylinder with radius core_radius around the axis.
    """

    LEAN = 1.2
    Z0_LE, Z0_TE = -216.4848, -117.8111

    def __init__(self, core_radius):
        self.pitch = np.pi / 2
        self.z_in, self.z_out = Z_INLET, Z_STRUT_GUIDEVANE
        self.core_radius = core_radius
        self.z_core = brentq(lambda z: float(ogive(z)) - core_radius, Z_NOSE, -200)
        self.section = self._read_section()

    def _read_section(self):
        """Table (z0, half thickness) from the leading to the trailing edge."""
        z0, y = np.loadtxt(DATA / "strut_section.txt").T
        # the round nose is a smooth function of the square root of the distance to it
        root = np.sqrt(np.clip(z0 - self.Z0_LE, 0, None))
        root_end = np.sqrt(self.Z0_TE - self.Z0_LE)
        order = np.argsort(root)
        root, y = root[order], y[order]
        # average the scattered points
        x = np.unique(np.round(root, 2))
        y = np.array([y[np.abs(root - v) < 0.006].mean() for v in x])
        inside = (x > 0.35) & (x < root_end - 0.02)
        x, y = np.r_[0, x[inside], root_end], np.r_[0, y[inside], 0]
        weight = np.full(len(x), 1 / 0.004)
        weight[[0, -1]] = 1e4
        thickness = UnivariateSpline(x, y, w=weight, s=len(x))

        x = np.linspace(0, root_end, 6001)
        points = np.c_[self.Z0_LE + x**2, np.clip(thickness(x), 0, None)]
        # distances are measured at right angles to the strut
        s = path_length(points * [np.cos(np.arctan(self.LEAN)), 1])
        grid = np.linspace(0, 1, N_TABLE)
        return np.c_[np.interp(grid, s / s[-1], points[:, 0]), np.interp(grid, s / s[-1], points[:, 1])]

    def radius(self, f, z):
        z = np.asarray(z, float)
        hub = np.clip(ogive(np.maximum(z, self.z_core)), 0, R_HUB)
        hub = np.where(z > self.z_core, hub, self.core_radius)
        return hub + f * (R_SHROUD - hub)

    def side(self, f, sign, s):
        table = self._table(round(f, 9))
        grid = np.linspace(0, 1, N_TABLE)
        return np.c_[np.interp(s, grid, table[:, 0]), sign * np.interp(s, grid, table[:, 1])]

    @lru_cache(maxsize=512)
    def _table(self, f):
        """Where the span surface f cuts the strut (bisection in x)."""
        z0, y = self.section.T
        low, high = np.zeros(len(z0)), np.full(len(z0), R_SHROUD)
        for _ in range(50):
            x = (low + high) / 2
            inside = np.hypot(x, y) < self.radius(f, z0 - self.LEAN * x)
            low, high = np.where(inside, x, low), np.where(inside, high, x)
        return np.c_[z0 - self.LEAN * x, np.arctan2(y, x)]


def make_row(name, settings):
    if name == "strut":
        return StrutRow(settings["core_radius"][0])
    if name == "guidevane":
        return BladeRow("guidevane_profile.crv", 13, Z_STRUT_GUIDEVANE, Z_GUIDEVANE_RUNNER, z_shift=-200)
    if name == "runner":
        return BladeRow("runner_profile.crv", 10, Z_GUIDEVANE_RUNNER, Z_RUNNER_DRAFTTUBE, z_shift=-200, rotate=13.25)
    raise ValueError(f"unknown blade row: {name}")


# ---------------------------------------------------------------- small helpers

def growth_rate(length, first, n):
    """Ratio q between neighbouring cells, so that n cells starting with `first` fill `length`."""
    low, high = 0.5, 3.0
    for _ in range(60):
        q = (low + high) / 2 + 1e-9
        if first * (q**n - 1) / (q - 1) < length:
            low = q
        else:
            high = q
    return q


def write_obj(path, z, r, sector):
    """Surface of revolution as compressed OBJ, a little wider than the sector (radians)."""
    z, r = simplify(np.column_stack([z, r])).T
    half = sector / 2 * 1.05
    theta = np.linspace(-half, half, int(np.ceil(np.degrees(2 * half))) + 1)
    n = len(theta)

    lines = [f"v {ri * np.cos(t):.5f} {ri * np.sin(t):.5f} {zi:.5f}" for zi, ri in zip(z, r) for t in theta]
    for i in range(len(z) - 1):
        for j in range(n - 1):
            a = i * n + j + 1  # OBJ counts from 1
            b, c, d = a + n, a + n + 1, a + 1
            if r[i + 1] > 0:
                lines.append(f"f {a} {b} {c}")
            if r[i] > 0:
                lines.append(f"f {a} {c} {d}")

    path.parent.mkdir(parents=True, exist_ok=True)
    text = "\n".join(["# Surface of revolution [mm]", "o " + path.name.split(".")[0], *lines]) + "\n"
    path.write_bytes(gzip.compress(text.encode(), mtime=0))


def simplify(points, tolerance=0.001):
    """Drop the points of a curve that are closer than the tolerance (mm) to a straight line."""
    start, end = points[0], points[-1]
    along = (end - start) / np.linalg.norm(end - start)
    offset = points - start
    distance = np.abs(offset[:, 0] * along[1] - offset[:, 1] * along[0])
    i = int(np.argmax(distance))
    if distance[i] < tolerance:
        return np.array([start, end])
    return np.vstack([simplify(points[: i + 1], tolerance)[:-1], simplify(points[i:], tolerance)])


def cylinder(radius):
    """Entry for the geometry section of blockMeshDict."""
    return ["type searchableCylinder", "point1 (0 0 -1000)", "point2 (0 0 1000)", f"radius {radius}"]


def surface(name):
    return ["type triSurfaceMesh", f'file "{name}.obj"']
