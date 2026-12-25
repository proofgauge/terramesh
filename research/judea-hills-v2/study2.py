"""Second eye-level study. Retain the drainage, near bank and distant ridges."""

import sys
from pathlib import Path

import numpy as np
from debris import Parts, Patch, brush, stones
from land import F, noise, ramp, save_ground, soft_min
from scipy.ndimage import gaussian_filter
from scipy.spatial import ConvexHull, HalfspaceIntersection, cKDTree

# Each row is a limestone lens: reference top (m), thickness (m), and
# exposed patches (x, y, two reach distances in m). Gaps are soil-covered.
EAST = [
    (32, 1.15, [(106, 236, 24, 26), (124, 177, 22, 34)]),
    (18, 11.6, [(89, 207, 31, 39), (113, 165, 23, 17)]),
    (-3, 4.9, [(62, 215, 21, 36), (78, 170, 14, 23)]),
    (-14, 2.25, [(69, 114, 13, 15)]),
]
WEST = [
    (16, 8.8, [(-119, 374, 52, 52), (-186, 337, 32, 41)]),
    (-10, 1.4, [(-170, 303, 29, 43), (-82, 352, 26, 26)]),
]


def outcrops(x, y, power, first, old_rock, bed, channels):
    """Re-expose the eroded flanks along local bedding instead of continuous steps."""
    # Use the erosion field before the final mapping to the first set of beds.
    # Let fines fill the small cuts while retaining the wider runoff gullies.
    fine = gaussian_filter(power, (1.45, 2.65))
    broad = gaussian_filter(power, (4.8, 8.6))
    slope = 0.61 * fine + 0.39 * broad + 0.18 * (power - fine)
    # Remove the isolated pinnacle without lowering the whole right-hand skyline.
    crest = 38.4 + 0.068 * (x - 119) + 0.018 * (y - 235) + 0.54 * noise(x, y, 6, 514)
    summit = 1 - ramp(0.44, 1.0, np.hypot((x - 119) / 32, (y - 235) / 38))
    slope += summit * (soft_min(slope, crest, 3.4) - slope)
    change = ramp(32, 58, y) * (1 - ramp(805, 965, y)) * ramp(5, 24, bed)
    # Opposite dips across the valley. Variation along strike moves the edge
    # of each remnant independently of the one above or below it.
    dip = np.where(
        x > 0, -0.122 * (x - 92) + 0.046 * (y - 190), 0.092 * (x + 125) + 0.014 * (y - 358)
    )
    dip += 0.42 * noise(x, y, 33, 812) + 0.085 * noise(x, y, 3, 813)
    rubble = noise(x, y, 5, 402)
    failure = noise(x, y, 14, 431) + 0.50 * rubble + 0.22 * noise(x, y, 1.5, 454)
    gullies = gaussian_filter(channels, (2, 4))
    lift = np.zeros_like(x)
    exposed = np.zeros_like(x)
    extension = np.zeros_like(x)
    for top, thickness, patches in EAST + WEST:
        reach = np.full_like(x, 10.0)
        for cx, cy, rx, ry in patches:
            reach = np.minimum(reach, np.hypot((x - cx) / rx, (y - cy) / ry))
        intact = 1 - ramp(0.46, 1.07, reach + 0.14 * failure + 0.25 * gullies)
        if top == 18:
            # A fallen section across the main buttress, oblique to its strike.
            slot = x - 85.2 - 0.49 * (y - 187) + 0.65 * rubble
            intact *= ramp(0.85, 4.8, np.abs(slot))
        # Collapse along drainage lines interrupts a ledge, intact noses project
        # beyond the softer foot. Use the bed thickness to scale the scarp.
        height = thickness * np.clip(1 - 0.17 * failure, 0.66, 1.32)
        t = (slope - dip - top) / height
        nose = np.interp(t, [-1.14, -1, -0.76, -0.63, 0.24], [0, 0.045, 0.71, 0.64, 0]).astype(F)
        lift += height * nose * intact
        exposed = np.maximum(exposed, intact * ramp(-1.11, -0.88, t) * (1 - ramp(-0.68, 0.10, t)))
        lip = ramp(-0.93, -0.74, t) * (1 - ramp(-0.69, -0.08, t))
        extension += (0.18 + 0.085 * ramp(-1, 1, rubble)) * height * lip * intact**2
    # Offset in the downhill direction only at projecting lips. The ground
    # below stays in its original coordinates for depositing broken blocks.
    dy, dx = np.gradient(broad)
    dx *= 750 / (19 + y)
    dy = dy * 400 / (19 + y) - dx * x / (19 + y)
    scale = change * extension / np.maximum(0.81, np.hypot(dx, dy))
    revised = slope + lift
    # The new profile has no ledge outside the footprints, even between beds.
    return (
        first + change * (revised - first),
        old_rock + change * (exposed - old_rock),
        -dx * scale,
        -dy * scale,
    )


def limestone(rng):
    """Cut a block by two bedding planes, joint planes and corner spalls."""
    planes = np.vstack([np.eye(3), -np.eye(3)])
    planes += rng.normal(0, 0.17, planes.shape)
    planes[[2, 5], :2] *= 0.35
    cut = rng.normal(size=(rng.integers(4, 10), 3))
    cut /= np.linalg.norm(cut, axis=1, keepdims=True)
    planes = np.vstack([planes, cut / rng.uniform(0.9, 1.38, (len(cut), 1))])
    corners = HalfspaceIntersection(np.c_[planes, -np.ones(len(planes))], np.zeros(3)).intersections
    # Very short edges on a sliver can collapse at world-space float32 precision.
    pairs = cKDTree(corners).query_pairs(0.018, output_type="ndarray")
    corners = np.delete(corners, pairs[:, 1], axis=0)
    hull = ConvexHull(corners)
    faces = hull.simplices.copy()
    a, b, c = corners[faces].transpose(1, 0, 2)
    inside = np.sum(np.cross(b - a, c - a) * a, axis=1) < 0
    faces[inside] = faces[inside, ::-1]
    return corners, faces


def talus(patch, path, rng):
    """Deposits on the right bank, in metres rather than grid cells."""
    i, j = np.nonzero(
        (patch.depth[:, None] > 36)
        & (patch.depth[:, None] < 510)
        & (patch.u[None, :] > 0)
        & (patch.u[None, :] < 0.775)
    )
    y = patch.depth[i]
    x = (19 + y) * patch.u[j]
    z, grade = patch.z[i, j], patch.grade[i, j]
    cliff = grade > 1.62
    sources = np.c_[x[cliff], y[cliff]]
    distance, nearest = cKDTree(sources).query(np.c_[x, y], distance_upper_bound=38)
    drop = z[cliff][np.minimum(nearest, len(sources) - 1)] - z
    # Short aprons break up where rockfall is interrupted by intact ribs.
    patches = noise(x, y, 8.1, 77) + 0.68 * noise(x, y, 2.6, 121)
    density = np.exp(-distance / 8.4) * ramp(0.2, 1.4, drop)
    density *= ramp(-1.23, 0.49, patches) * ramp(7, 32, patch.bed[i, j])
    density *= (grade < 1.12) & (x < 0.69 * y)
    # Scale the sampling weight with the footprint of a cell. A close
    # surface has more vertices per square metre but gets no extra debris.
    weights = density * (19 + y) ** 2 / (400 * 750)
    area = weights.sum()
    model = Parts()
    dy, dx = np.gradient(patch.z)
    for start, stop, rate in [(0.64, 1.46, 0.054), (0.17, 0.64, 0.87), (0.043, 0.17, 12.5)]:
        ids = rng.choice(len(x), int(area * rate), p=weights / area, replace=True)
        r = np.exp(rng.uniform(np.log(start), np.log(stop), len(ids)))
        ok = r > y[ids] * 0.00025
        ids, r = ids[ok], r[ok]
        print(f"Right bank: {len(ids)} fragments, {start} to {stop} m radius")
        for group in np.array_split(np.arange(len(ids)), min(72, len(ids))):
            k = ids[group]
            a = r[group]
            n = len(a)
            spacing = y[k] + 19
            px = x[k] + spacing * rng.uniform(-0.5, 0.5, n) / 750
            py = y[k] + spacing * rng.uniform(-0.5, 0.5, n) / 400
            pz = patch.sample(px, py)[0]
            # Set broken slabs partly into the surface, following the slope
            # with a variable tilt. Broad faces stay planar right up to the rim.
            base, tri = limestone(rng)
            angle = rng.uniform(-np.pi, np.pi, n)
            da, db = np.cos(angle)[:, None], np.sin(angle)[:, None]
            b = a * rng.uniform(0.38, 0.96, n)
            c = a * rng.uniform(0.16, 0.59, n)
            u, v, w = (base[None, :, :] * np.column_stack([a, b, c])[:, None, :]).transpose(2, 0, 1)
            u, v = u * da - v * db, v * da + u * db
            gx = dx[i[k], j[k]] * 750 / spacing
            gy = dy[i[k], j[k]] * 400 / spacing - gx * x[k] / spacing
            seat = rng.uniform(0.36, 0.95, n)
            w += (
                u * (gx * seat + rng.normal(0, 0.23, n))[:, None]
                + v * (gy * seat + rng.normal(0, 0.23, n))[:, None]
            )
            center = np.column_stack([px, py, pz + c * rng.uniform(-0.17, 0.44, n)])
            pts = np.stack([u, v, w], axis=2) + center[:, None, :]
            tone = rng.uniform(0.25, 0.54, n)
            tone[rng.random(n) < 0.048] *= 0.47
            patina = rng.uniform(-0.066, 0.065, n)
            rgb = tone[:, None] * np.column_stack(
                [np.ones(n), 0.782 + patina, 0.575 + 1.42 * patina]
            )
            colors = rgb[:, None, :] * (0.9 + 0.14 * base[None, :, 2:3])
            model.add(pts, tri + len(base) * np.arange(n)[:, None, None], colors)
    model.save(path / "shards.npz")


def place_debris(original, path):
    old = Patch(original)
    revised = Patch(path)

    def keep_bank(points, colors, x, y):
        keep = (y < 20) | (x <= 0)
        offset = revised.sample(x, y)[0] - old.sample(x, y)[0]
        points[:, :, 2] += offset[:, None]
        return points[keep], colors[keep]

    stones(old, path, np.random.default_rng(56), relocate=keep_bank)
    talus(revised, path, np.random.default_rng(6031))
    # Keep the original seed and plant locations, only reseat them vertically.
    old.z = revised.z
    brush(old, path, np.random.default_rng(25))


if __name__ == "__main__":
    original, target = map(Path, sys.argv[1:])
    if original.resolve() == target.resolve():
        raise ValueError("Keep each study in its own directory")
    target.mkdir(parents=True, exist_ok=True)
    save_ground(target, outcrops)
    place_debris(original, target)
