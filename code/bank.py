"""Study 03. Short bedding-plane remnants and graded gravel on the second study."""

import numpy as np
from debris import Patch
from land import at, noise, ramp
from scipy.ndimage import gaussian_filter
from scipy.spatial import ConvexHull


def dip(x, y):
    """Local stratigraphic datum from study 02, in metres."""
    angle = np.where(
        x > 0,
        -0.122 * (x - 92) + 0.046 * (y - 190),
        0.092 * (x + 125) + 0.014 * (y - 358),
    )
    return angle + 0.42 * noise(x, y, 33, 812) + 0.085 * noise(x, y, 3, 813)


class Bank:
    def __init__(self, source):
        self.patch = p = Patch(source)
        self.i, self.j = np.nonzero(
            (p.depth[:, None] > 42)
            & (p.depth[:, None] < 375)
            & (p.u[None, :] > -0.08)
            & (p.u[None, :] < 0.755)
        )
        self.y = p.depth[self.i]
        self.x = (19 + self.y) * p.u[self.j]
        self.z = self.take(p.z)
        self.grade = self.take(p.grade)
        self.area = (19 + self.y) ** 2 / (400 * 750)
        # Curvature at two scales and actual runoff from the original rain pass.
        pocket = self.take(gaussian_filter(p.z, (2.1, 3.9)) - p.z)
        hollow = self.take(gaussian_filter(p.z, (6.6, 12.3)) - p.z)
        water = self.take(gaussian_filter(p.channels, (1.2, 2.25)))
        self.trap = ramp(
            -0.20, 0.55, pocket * 1.4 + hollow * 0.4 + (water - 0.35) * 1.1
        )
        self.foot = self.take(p.fall)
        self.fan = ramp(
            -0.98,
            1.1,
            noise(self.x, self.y, 3.3, 391) + 0.54 * noise(self.x, self.y, 0.84, 392),
        )
        self.cover = (
            ramp(-6, 8, self.x)
            * ramp(44, 65, self.y)
            * (1 - ramp(299, 368, self.y))
            * ramp(1, 12, self.take(p.bed))
            * (1 - ramp(1.23, 1.87, self.grade))
        )
        # Don't let a stone float on the projecting lip of the main scarp.
        with np.load(source / "ground.npz") as data:
            offset = np.abs(self.take(data["x"]) - self.x) + np.abs(
                self.take(data["y"]) - self.y
            )
        self.sites = self.cover * (self.x < 0.687 * self.y) * (offset < 0.005)
        dy, dx = np.gradient(p.z)
        self.gx = self.take(dx) * 750 / (19 + self.y)
        self.gy = (self.take(dy) * 400 - self.gx * self.x) / (19 + self.y)

    def take(self, array):
        return array[self.i, self.j]

    def field(self, values):
        full = np.zeros_like(self.patch.z)
        full[self.i, self.j] = values
        return full

    def ground(self, x, y):
        p = self.patch
        i = np.interp(y, p.depth, np.arange(len(p.depth)))
        j = np.interp(x / (19 + y), p.u, np.arange(len(p.u)))
        return at(p.z, i, j)


def facets(xyz):
    faces = ConvexHull(xyz).simplices
    a, b, c = xyz[faces].transpose(1, 0, 2)
    inside = np.sum(np.cross(b - a, c - a) * a, axis=1) < 0
    faces[inside] = faces[inside, ::-1]
    return xyz, faces


def block(rng):
    # Saw off uneven corners. Broad planar tops follow the bed, not the hill.
    edge = np.array(
        [
            [-1, -0.47],
            [-0.68, -1],
            [0.72, -1],
            [1, -0.61],
            [1, 0.63],
            [0.66, 1],
            [-0.75, 1],
            [-1, 0.58],
        ]
    )
    edge += rng.uniform(-0.11, 0.11, edge.shape)
    xyz = np.c_[np.tile(edge, (2, 1)), np.repeat([-1.0, 1.0], 8)]
    xyz += rng.uniform(-0.105, 0.105, xyz.shape)
    return facets(xyz)


def add_batch(model, shape, centers, axes, color):
    xyz, tri = shape
    points = (xyz @ axes) + centers[:, None, :]
    rgb = color[:, None, :] * (0.88 + 0.125 * xyz[None, :, 2:3])
    model.add(points, tri + len(xyz) * np.arange(len(centers))[:, None, None], rgb)
