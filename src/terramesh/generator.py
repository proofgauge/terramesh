"""Vectorized procedural terrain synthesis, hydraulic erosion, and 3D mesh builder."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .presets import BiomePreset, get_preset


@dataclass
class TerrainData:
    preset: BiomePreset
    seed: int
    resolution: int
    relief_scale: float
    water_level: float
    erosion_strength: float
    erosion_iterations: int
    heightfield: np.ndarray  # (res, res) float32 in [0, 1]
    pre_erosion_heightfield: np.ndarray  # (res, res) float32 in [0, 1]
    moisture: np.ndarray  # (res, res) float32 in [0, 1]
    slope: np.ndarray  # (res, res) float32
    flow_map: np.ndarray  # (res, res) float32 in [0, 1]
    surface_colors: np.ndarray  # (res, res, 3) float32 in [0, 1]
    surface_normals: np.ndarray  # (res, res, 3) float32 unit normals
    positions: np.ndarray  # (V, 3) float32 right-handed Y-up
    normals: np.ndarray  # (V, 3) float32
    colors: np.ndarray  # (V, 3) float32 in [0, 1]
    indices: np.ndarray  # (T, 3) uint32
    base_y: float = -0.22

    @property
    def vertex_count(self) -> int:
        return int(self.positions.shape[0])

    @property
    def triangle_count(self) -> int:
        return int(self.indices.shape[0])

    @property
    def elevation_range_meters(self) -> tuple[float, float]:
        lo, hi = self.preset.elevation_meters
        span = hi - lo
        h_min = float(self.heightfield.min())
        h_max = float(self.heightfield.max())
        return (lo + h_min * span, lo + h_max * span)


def _fade(t: np.ndarray) -> np.ndarray:
    return t * t * t * (t * (t * 6.0 - 15.0) + 10.0)


def _value_noise_2d(
    x: np.ndarray,
    y: np.ndarray,
    freq: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Fast vectorized 2D tileable value noise with quintic smoothstep."""
    period = max(4, int(np.ceil(freq * 4)) + 4)
    grid = rng.random((period, period), dtype=np.float32)

    sx = x * freq + period * 0.5
    sy = y * freq + period * 0.5

    ix = np.floor(sx).astype(np.int32)
    iy = np.floor(sy).astype(np.int32)
    fx = sx - ix
    fy = sy - iy

    u = _fade(fx)
    v = _fade(fy)

    x0 = ix % period
    y0 = iy % period
    x1 = (x0 + 1) % period
    y1 = (y0 + 1) % period

    c00 = grid[y0, x0]
    c10 = grid[y0, x1]
    c01 = grid[y1, x0]
    c11 = grid[y1, x1]

    nx0 = c00 + u * (c10 - c00)
    nx1 = c01 + u * (c11 - c01)
    return (nx0 + v * (nx1 - nx0)).astype(np.float32)


def _fbm(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    octaves: int = 6,
    base_freq: float = 2.0,
    lacunarity: float = 2.05,
    gain: float = 0.5,
) -> np.ndarray:
    acc = np.zeros_like(x, dtype=np.float32)
    amp = 1.0
    norm = 0.0
    freq = base_freq
    for _ in range(octaves):
        acc += amp * _value_noise_2d(x, y, freq, rng)
        norm += amp
        amp *= gain
        freq *= lacunarity
    return acc / max(norm, 1e-6)


def _ridged_fbm(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    octaves: int = 6,
    base_freq: float = 2.0,
    lacunarity: float = 2.1,
    gain: float = 0.52,
) -> np.ndarray:
    acc = np.zeros_like(x, dtype=np.float32)
    amp = 1.0
    weight = np.ones_like(x, dtype=np.float32)
    norm = 0.0
    freq = base_freq
    for _ in range(octaves):
        n = _value_noise_2d(x, y, freq, rng) * 2.0 - 1.0
        ridge = 1.0 - np.abs(n)
        ridge = ridge * ridge * weight
        weight = np.clip(ridge * 1.6, 0.2, 1.0)
        acc += amp * ridge
        norm += amp
        amp *= gain
        freq *= lacunarity
    return acc / max(norm, 1e-6)


def _smoothstep(edge0: float, edge1: float, x: np.ndarray) -> np.ndarray:
    t = np.clip((x - edge0) / max(edge1 - edge0, 1e-6), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def _normalize01(arr: np.ndarray) -> np.ndarray:
    lo = float(arr.min())
    hi = float(arr.max())
    if hi - lo < 1e-6:
        return np.zeros_like(arr, dtype=np.float32)
    return ((arr - lo) / (hi - lo)).astype(np.float32)


def _apply_terrace(h: np.ndarray, steps: int, sharpness: float = 0.65) -> np.ndarray:
    if steps <= 0:
        return h
    scaled = h * steps
    base = np.floor(scaled)
    frac = scaled - base
    smooth_frac = _smoothstep(0.18, 0.82, frac)
    terraced = (base + smooth_frac) / steps
    return (h * (1.0 - sharpness) + terraced * sharpness).astype(np.float32)


def _shape_heightfield(
    preset: BiomePreset,
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """Synthesize base biome macro-topography using domain-warped fBm + ridged multifractal."""
    warp_x = (_fbm(x + 3.1, y - 1.7, rng, octaves=4, base_freq=1.8) - 0.5) * preset.warp_strength
    warp_y = (_fbm(x - 2.4, y + 4.3, rng, octaves=4, base_freq=1.8) - 0.5) * preset.warp_strength
    wx = x + warp_x
    wy = y + warp_y

    base_fbm = _fbm(wx, wy, rng, octaves=6, base_freq=2.2)
    ridged = _ridged_fbm(wx, wy, rng, octaves=6, base_freq=2.1)
    detail = _fbm(x * 2.0, y * 2.0, rng, octaves=4, base_freq=4.5)

    h = (1.0 - preset.ridged_weight) * base_fbm + preset.ridged_weight * ridged
    r = np.sqrt(x * x + y * y)
    mode = preset.feature_mode

    if mode == "alpine":
        # Twin glaciated massif ridges framing an emerald glacial cirque lake
        ridge_a = np.exp(-(((x + 0.35) * 1.15) ** 2 + ((y - 0.28) * 1.05) ** 2) * 1.8)
        ridge_b = np.exp(-(((x - 0.36) * 1.05) ** 2 + ((y + 0.32) * 1.15) ** 2) * 1.7)
        tarn = np.exp(-(((x - 0.04) * 2.3) ** 2 + ((y + 0.02) * 2.1) ** 2))
        h = 0.20 + 0.65 * ridged + 0.25 * base_fbm + 0.38 * (ridge_a + ridge_b) - 0.42 * tarn
        h += 0.06 * detail

    elif mode == "caldera":
        # Stratovolcano cone with breached caldera rim, lava lake confined to crater & breach
        angle = np.arctan2(y, x)
        ribs = 0.5 + 0.5 * np.sin(angle * 11.0 + warp_x * 6.0)
        cone = np.exp(-((r * 1.18) ** 2.0)) * 0.92
        crater = np.exp(-((r * 2.85) ** 3.2)) * 1.02
        breach_ang = np.abs(np.arctan2(np.sin(angle - 0.72), np.cos(angle - 0.72)))
        breach = np.exp(-((breach_ang / 0.24) ** 2)) * np.exp(-(((r - 0.30) / 0.24) ** 2)) * 0.34
        outer_apron = 0.34 + 0.16 * ridged + 0.06 * detail
        h = outer_apron + cone - crater - breach + 0.08 * ribs * np.clip(1.0 - r, 0.0, 1.0)

    elif mode == "canyon":
        # Broad flat-topped sandstone mesa carved by a sinuous meandering river gorge
        meander = 0.30 * np.sin(x * 3.1 + 0.4) + 0.14 * np.cos(x * 6.0 - 0.8)
        dist = np.abs(y - meander) + 0.07 * (base_fbm - 0.5)
        gorge = _smoothstep(0.06, 0.42, dist)
        tributary = _smoothstep(0.04, 0.24, np.abs(x - 0.18 - 0.22 * np.sin(y * 3.6)) + np.clip(y + 0.2, 0.0, 1.0) * 0.35)
        carve = np.minimum(gorge, 0.32 + 0.68 * tributary)
        h = 0.08 + 0.78 * carve + 0.18 * base_fbm + 0.07 * detail
        h = _apply_terrace(np.clip(h, 0.0, 1.0), preset.terrace_steps, sharpness=0.74)

    elif mode == "martian":
        # Sweeping Valles Marineris tectonic canyon + impact craters with ejecta rims
        rift_center = 0.18 * np.sin(x * 2.2 - 0.5) - 0.15 * x
        rift_dist = np.abs(y - rift_center) + 0.06 * (ridged - 0.5)
        rift = _smoothstep(0.08, 0.38, rift_dist)
        h = 0.14 + 0.62 * rift + 0.26 * h + 0.07 * detail
        # Add 7 procedural multi-scale impact craters
        craters = [
            (-0.55, 0.52, 0.22, 0.22),
            (0.48, -0.48, 0.25, 0.24),
            (0.56, 0.42, 0.17, 0.18),
            (-0.46, -0.56, 0.18, 0.17),
            (0.05, 0.64, 0.14, 0.15),
            (-0.72, -0.05, 0.13, 0.14),
            (0.16, -0.68, 0.12, 0.13),
        ]
        for cx, cy, rad, depth in craters:
            jx = cx + float(rng.uniform(-0.06, 0.06))
            jy = cy + float(rng.uniform(-0.06, 0.06))
            d = np.sqrt((x - jx) ** 2 + (y - jy) ** 2) / rad
            bowl = np.where(d < 1.0, (d * d - 1.0) * depth, 0.0)
            rim = np.exp(-(((d - 1.02) / 0.22) ** 2)) * (depth * 0.42)
            h = h + bowl + rim
        h = _apply_terrace(_normalize01(h), preset.terrace_steps, sharpness=0.38)

    elif mode == "fjord":
        # Glaciated U-shaped fjord channel carving deep between sheer Nordic cliffs
        channel_path = 0.26 * np.sin(y * 2.4 + 0.3) - 0.08 * y
        dist = np.abs(x - channel_path) + 0.06 * (base_fbm - 0.5)
        u_valley = _smoothstep(0.12, 0.34, dist)
        sea_open = _smoothstep(-0.95, -0.15, y)
        plateau = u_valley * (0.35 + 0.65 * sea_open)
        h = 0.08 + 0.66 * plateau + 0.28 * ridged + 0.10 * base_fbm + 0.05 * detail

    elif mode == "atoll":
        # Tropical volcanic island arc + coral ring atoll enclosing a turquoise lagoon
        ang = np.arctan2(y, x)
        ring_mod = 0.45 + 0.55 * np.sin(ang * 3.0 + 0.8) * np.cos(ang * 2.0 - 0.4)
        ring = np.exp(-(((r - 0.56) / 0.16) ** 2)) * np.clip(ring_mod + 0.25, 0.15, 1.0) * 0.62
        peak1 = np.exp(-(((x + 0.22) / 0.27) ** 2 + ((y - 0.14) / 0.25) ** 2)) * 0.88
        peak2 = np.exp(-(((x - 0.34) / 0.22) ** 2 + ((y + 0.28) / 0.22) ** 2)) * 0.68
        lagoon = np.exp(-(((x - 0.04) / 0.32) ** 2 + ((y + 0.04) / 0.32) ** 2)) * 0.24
        edge_drop = 1.0 - _smoothstep(0.68, 1.16, r)
        h = (0.12 + ring + peak1 + peak2 - lagoon + 0.22 * base_fbm + 0.12 * ridged) * edge_drop
        h += 0.04 * detail

    return _normalize01(h)


def _thermal_erosion(h: np.ndarray, iterations: int, talus: float = 0.014, rate: float = 0.35) -> np.ndarray:
    """Vectorized thermal talus relaxation to smooth over-steepened micro-spikes."""
    out = h.copy()
    for _ in range(iterations):
        up = np.roll(out, -1, axis=0)
        dn = np.roll(out, 1, axis=0)
        lt = np.roll(out, -1, axis=1)
        rt = np.roll(out, 1, axis=1)
        for nb in (up, dn, lt, rt):
            diff = out - nb
            excess = np.maximum(diff - talus, 0.0) * (rate * 0.25)
            out -= excess
            out += np.roll(excess, 1, axis=0) * 0.0  # conserved implicitly below
        # Symmetric conservation pass
        d_up = out - up
        d_dn = out - dn
        d_lt = out - lt
        d_rt = out - rt
        flow = (
            np.where(d_up > talus, d_up - talus, 0.0)
            + np.where(d_dn > talus, d_dn - talus, 0.0)
            + np.where(d_lt > talus, d_lt - talus, 0.0)
            + np.where(d_rt > talus, d_rt - talus, 0.0)
        )
        out = np.clip(out - flow * (rate * 0.18), 0.0, 1.0)
    return out


def _hydraulic_erosion(
    heightfield: np.ndarray,
    strength: float,
    iterations: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    """Batched NumPy hydraulic droplet erosion carving gullies and alluvial fans."""
    res = heightfield.shape[0]
    h = heightfield.astype(np.float32).copy()
    flow_map = np.zeros_like(h, dtype=np.float32)

    if strength <= 0.001 or iterations <= 0:
        return h, flow_map

    num_droplets = int(np.clip(res * res * (0.18 + 0.35 * strength), 600, 9000))
    px = rng.uniform(1.0, res - 2.001, size=num_droplets).astype(np.float32)
    py = rng.uniform(1.0, res - 2.001, size=num_droplets).astype(np.float32)
    dx = np.zeros(num_droplets, dtype=np.float32)
    dy = np.zeros(num_droplets, dtype=np.float32)
    speed = np.ones(num_droplets, dtype=np.float32)
    water = np.ones(num_droplets, dtype=np.float32)
    sediment = np.zeros(num_droplets, dtype=np.float32)

    inertia = 0.25
    capacity_factor = 4.5 * strength
    min_slope = 0.006
    erode_rate = 0.26 * strength
    deposit_rate = 0.28 * strength
    evaporate = 0.025
    gravity = 4.0

    for _ in range(iterations):
        ix = np.clip(px.astype(np.int32), 1, res - 3)
        iy = np.clip(py.astype(np.int32), 1, res - 3)
        fx = px - ix
        fy = py - iy

        h00 = h[iy, ix]
        h10 = h[iy, ix + 1]
        h01 = h[iy + 1, ix]
        h11 = h[iy + 1, ix + 1]

        gx = (h10 - h00) * (1.0 - fy) + (h11 - h01) * fy
        gy = (h01 - h00) * (1.0 - fx) + (h11 - h10) * fx
        h_old = (
            h00 * (1.0 - fx) * (1.0 - fy)
            + h10 * fx * (1.0 - fy)
            + h01 * (1.0 - fx) * fy
            + h11 * fx * fy
        )

        dx = dx * inertia - gx * (1.0 - inertia)
        dy = dy * inertia - gy * (1.0 - inertia)
        norm = np.sqrt(dx * dx + dy * dy) + 1e-6
        dx /= norm
        dy /= norm

        nx = np.clip(px + dx, 1.0, res - 2.001)
        ny = np.clip(py + dy, 1.0, res - 2.001)

        nix = nx.astype(np.int32)
        niy = ny.astype(np.int32)
        nfx = nx - nix
        nfy = ny - niy
        h_new = (
            h[niy, nix] * (1.0 - nfx) * (1.0 - nfy)
            + h[niy, nix + 1] * nfx * (1.0 - nfy)
            + h[niy + 1, nix] * (1.0 - nfx) * nfy
            + h[niy + 1, nix + 1] * nfx * nfy
        )

        dh = h_new - h_old
        capacity = np.maximum(-dh, min_slope) * speed * water * capacity_factor

        # Deposit where sediment exceeds capacity or moving uphill
        deposit_mask = (sediment > capacity) | (dh > 0.0)
        deposit_amt = np.where(
            dh > 0.0,
            np.minimum(dh, sediment),
            (sediment - capacity) * deposit_rate,
        )
        deposit_amt = np.where(deposit_mask, np.maximum(deposit_amt, 0.0), 0.0)

        erode_amt = np.where(
            ~deposit_mask,
            np.minimum((capacity - sediment) * erode_rate, np.maximum(-dh * 0.9, 0.0)),
            0.0,
        )
        # Scale per-droplet edit down slightly for numerical stability under batched np.add.at
        delta = (deposit_amt - erode_amt) * 0.35

        w00 = (1.0 - fx) * (1.0 - fy)
        w10 = fx * (1.0 - fy)
        w01 = (1.0 - fx) * fy
        w11 = fx * fy
        np.add.at(h, (iy, ix), delta * w00)
        np.add.at(h, (iy, ix + 1), delta * w10)
        np.add.at(h, (iy + 1, ix), delta * w01)
        np.add.at(h, (iy + 1, ix + 1), delta * w11)
        np.add.at(flow_map, (iy, ix), water * 0.08)

        sediment = np.clip(sediment - deposit_amt + erode_amt, 0.0, 2.0)
        speed = np.sqrt(np.maximum(speed * speed + (-dh) * gravity, 0.05))
        water *= 1.0 - evaporate
        px, py = nx, ny

    h = _thermal_erosion(np.clip(h, 0.0, 1.0), iterations=max(2, int(4 * strength)))
    flow_norm = np.clip(np.log1p(flow_map) / (np.log1p(flow_map.max()) + 1e-6), 0.0, 1.0)
    return _normalize01(h), flow_norm.astype(np.float32)


def _compute_normals_and_slope(h: np.ndarray, relief_scale: float) -> tuple[np.ndarray, np.ndarray]:
    res = h.shape[0]
    cell_size = 2.0 / max(res - 1, 1)
    y_world = h * relief_scale
    dz_dy, dz_dx = np.gradient(y_world, cell_size)
    nx = -dz_dx
    ny = np.ones_like(dz_dx, dtype=np.float32)
    nz = -dz_dy
    length = np.sqrt(nx * nx + ny * ny + nz * nz) + 1e-6
    normals = np.stack([nx / length, ny / length, nz / length], axis=-1).astype(np.float32)
    slope = np.clip(1.0 - normals[..., 1], 0.0, 1.0).astype(np.float32)
    return normals, slope


def _lerp_color(c0: np.ndarray, c1: np.ndarray, t: np.ndarray) -> np.ndarray:
    tt = np.clip(t, 0.0, 1.0)[..., None]
    return c0 * (1.0 - tt) + c1 * tt


def _classify_biome_colors(
    preset: BiomePreset,
    h: np.ndarray,
    slope: np.ndarray,
    moisture: np.ndarray,
    flow_map: np.ndarray,
    water_level: float,
) -> np.ndarray:
    """Assign crisp per-vertex RGB colors based on elevation, slope, moisture, and flow."""
    mode = preset.feature_mode
    rgb = np.zeros((*h.shape, 3), dtype=np.float32)

    if mode == "alpine":
        wet_shore = np.array([0.46, 0.44, 0.37], dtype=np.float32)
        meadow = np.array([0.24, 0.45, 0.22], dtype=np.float32)
        pine = np.array([0.13, 0.29, 0.16], dtype=np.float32)
        granite = np.array([0.42, 0.43, 0.46], dtype=np.float32)
        dark_cliff = np.array([0.26, 0.28, 0.32], dtype=np.float32)
        snow = np.array([0.93, 0.96, 0.99], dtype=np.float32)

        veg = _lerp_color(meadow, pine, moisture * 0.8 + (h - 0.22) * 1.4)
        rgb = _lerp_color(wet_shore, veg, _smoothstep(water_level - 0.02, water_level + 0.09, h))
        rgb = _lerp_color(rgb, granite, _smoothstep(0.48, 0.72, h))
        rgb = _lerp_color(rgb, dark_cliff, _smoothstep(0.18, 0.44, slope))
        snow_mask = _smoothstep(0.62, 0.78, h) * (1.0 - _smoothstep(0.28, 0.56, slope))
        rgb = _lerp_color(rgb, snow, snow_mask)
        # Subtle alluvial highlights along eroded gullies
        rgb = _lerp_color(rgb, granite * 0.88, flow_map * 0.25)

    elif mode == "caldera":
        magma_crust = np.array([0.26, 0.11, 0.08], dtype=np.float32)
        basalt = np.array([0.19, 0.18, 0.20], dtype=np.float32)
        ash = np.array([0.34, 0.31, 0.29], dtype=np.float32)
        scoria = np.array([0.44, 0.24, 0.16], dtype=np.float32)
        moss = np.array([0.23, 0.32, 0.18], dtype=np.float32)
        glow = np.array([1.00, 0.48, 0.09], dtype=np.float32)

        rgb = _lerp_color(basalt, ash, _smoothstep(0.25, 0.75, h))
        rgb = _lerp_color(rgb, scoria, _smoothstep(0.20, 0.46, slope) * 0.75)
        outer_veg = _smoothstep(0.45, 0.85, moisture) * (1.0 - _smoothstep(0.32, 0.55, h))
        rgb = _lerp_color(rgb, moss, outer_veg * 0.55)
        # Hot glowing rim close to lava level inside caldera
        lava_band = 1.0 - _smoothstep(water_level - 0.02, water_level + 0.07, h)
        rgb = _lerp_color(rgb, magma_crust, lava_band * 0.8)
        fissure = (1.0 - _smoothstep(water_level, water_level + 0.035, h)) * np.clip(flow_map * 1.8 + 0.3, 0.0, 1.0)
        rgb = _lerp_color(rgb, glow, fissure * 0.75)

    elif mode == "canyon":
        # Rich horizontal sedimentary strata bands
        strata_phase = np.sin(h * 34.0) * 0.5 + 0.5
        band_a = np.array([0.78, 0.43, 0.24], dtype=np.float32)
        band_b = np.array([0.62, 0.27, 0.17], dtype=np.float32)
        buff = np.array([0.84, 0.64, 0.42], dtype=np.float32)
        mesa_top = np.array([0.67, 0.46, 0.29], dtype=np.float32)
        sage = np.array([0.36, 0.44, 0.26], dtype=np.float32)
        wet_bank = np.array([0.46, 0.35, 0.24], dtype=np.float32)

        strata = _lerp_color(band_b, band_a, strata_phase)
        strata = _lerp_color(strata, buff, _smoothstep(0.68, 0.92, np.sin(h * 19.0 + 1.1) * 0.5 + 0.5) * 0.65)
        rgb = _lerp_color(mesa_top, strata, _smoothstep(0.08, 0.28, slope) * 0.85 + 0.15)
        scrub = (1.0 - _smoothstep(0.08, 0.22, slope)) * _smoothstep(0.55, 0.85, h) * moisture
        rgb = _lerp_color(rgb, sage, scrub * 0.75)
        rgb = _lerp_color(wet_bank, rgb, _smoothstep(water_level, water_level + 0.07, h))

    elif mode == "martian":
        regolith_dark = np.array([0.44, 0.20, 0.13], dtype=np.float32)
        regolith_rust = np.array([0.72, 0.34, 0.19], dtype=np.float32)
        dust_ochre = np.array([0.84, 0.52, 0.31], dtype=np.float32)
        basalt_floor = np.array([0.30, 0.17, 0.14], dtype=np.float32)
        frost = np.array([0.88, 0.76, 0.68], dtype=np.float32)

        strata = np.sin(h * 26.0) * 0.5 + 0.5
        rgb = _lerp_color(regolith_dark, regolith_rust, _smoothstep(0.15, 0.65, h))
        rgb = _lerp_color(rgb, dust_ochre, moisture * 0.65 * (1.0 - _smoothstep(0.18, 0.42, slope)))
        rgb = _lerp_color(rgb, basalt_floor, (1.0 - _smoothstep(0.08, 0.28, h)) * 0.85)
        rgb = _lerp_color(rgb, regolith_dark * 0.82, _smoothstep(0.20, 0.45, slope) * (0.4 + 0.6 * strata))
        rgb = _lerp_color(rgb, frost, _smoothstep(0.86, 0.98, h) * 0.5)

    elif mode == "fjord":
        shore_rock = np.array([0.30, 0.33, 0.35], dtype=np.float32)
        moss_green = np.array([0.21, 0.38, 0.23], dtype=np.float32)
        taiga = np.array([0.13, 0.26, 0.18], dtype=np.float32)
        sheer_cliff = np.array([0.24, 0.27, 0.32], dtype=np.float32)
        tundra = np.array([0.46, 0.45, 0.36], dtype=np.float32)
        snow = np.array([0.92, 0.95, 0.98], dtype=np.float32)

        veg = _lerp_color(moss_green, taiga, moisture)
        rgb = _lerp_color(shore_rock, veg, _smoothstep(water_level, water_level + 0.10, h))
        rgb = _lerp_color(rgb, tundra, _smoothstep(0.62, 0.80, h))
        rgb = _lerp_color(rgb, sheer_cliff, _smoothstep(0.16, 0.38, slope))
        snow_mask = _smoothstep(0.72, 0.88, h) * (1.0 - _smoothstep(0.24, 0.52, slope))
        rgb = _lerp_color(rgb, snow, snow_mask)

    elif mode == "atoll":
        seabed = np.array([0.74, 0.68, 0.48], dtype=np.float32)
        sand = np.array([0.92, 0.85, 0.63], dtype=np.float32)
        palm_green = np.array([0.18, 0.54, 0.24], dtype=np.float32)
        jungle = np.array([0.09, 0.38, 0.17], dtype=np.float32)
        volcanic_rock = np.array([0.33, 0.31, 0.30], dtype=np.float32)

        rgb = _lerp_color(seabed, sand, _smoothstep(water_level - 0.08, water_level + 0.03, h))
        veg = _lerp_color(palm_green, jungle, moisture * 0.7 + (h - water_level) * 1.1)
        rgb = _lerp_color(rgb, veg, _smoothstep(water_level + 0.035, water_level + 0.10, h))
        rgb = _lerp_color(rgb, volcanic_rock, _smoothstep(0.22, 0.48, slope) * _smoothstep(water_level + 0.08, 0.65, h))

    return np.clip(rgb, 0.0, 1.0).astype(np.float32)


def _clip_water_triangles(top_pos, top_tris, water_y, grid_colors, shallow_color):
    """Project only the actually submerged portions of the existing triangles.

    Classify on the exported float32 height/plane. Every shared source
    edge intersection is calculated once in float64 and rounded once
    to float32. Equal-height faces alone have no water overlay.
    """
    if any(np.ma.isMaskedArray(a) for a in (top_pos,top_tris,water_y,grid_colors,shallow_color)):
        raise ValueError("Water clipping requires explicit unmasked source arrays")
    top_pos, top_tris = np.asarray(top_pos), np.asarray(top_tris)
    grid_colors, shallow_color = np.asarray(grid_colors), np.asarray(shallow_color)
    plane = np.asarray(water_y)
    if (top_pos.ndim != 2 or top_pos.shape[1] != 3 or not len(top_pos)
            or top_pos.dtype.kind != "f" or top_pos.dtype.itemsize != 4
            or not np.isfinite(top_pos).all()
            or top_tris.ndim != 2 or top_tris.shape[1] != 3 or not len(top_tris)
            or not np.issubdtype(top_tris.dtype, np.integer)
            or np.any(top_tris < 0) or np.any(top_tris >= len(top_pos))
            or grid_colors.shape != top_pos.shape or shallow_color.shape != (3,)
            or any(a.dtype.kind != "f" or a.dtype.itemsize != 4 or not np.isfinite(a).all()
                   or np.any((a < 0) | (a > 1)) for a in (grid_colors, shallow_color))
            or plane.ndim != 0 or plane.dtype.kind not in "fiu"
            or not np.isfinite(plane) or abs(float(plane)) > float(np.finfo(np.float32).max)):
        raise ValueError("Invalid finite source data for water clipping")
    # The complete-facet fast path also obeys the positive projected-area
    # contract. Never silently emit reversed or repeated-index source faces.
    xz = top_pos[top_tris][:, :, [0,2]].astype(np.float64)
    ab, ac = xz[:,1]-xz[:,0], xz[:,2]-xz[:,0]
    if np.any(ab[:,1]*ac[:,0]-ab[:,0]*ac[:,1] <= 0):
        raise ValueError("Source water-clipping facets must have positive projected area")
    wy = np.float32(plane)
    height = top_pos[:, 1]
    inside = height <= wy
    strict = height < wy
    active = strict[top_tris].any(axis=1)
    if not active.any():
        return (np.empty((0, 3), np.float32), np.empty((0, 3), np.float32),
                np.empty((0, 3), np.uint32))
    src = top_tris[active]
    full = inside[src].all(axis=1)
    # Only wet/equal original vertices used by active facets.
    used = np.unique(src[inside[src]])
    grid_to_water = np.full(len(top_pos), -1, np.int64)
    grid_to_water[used] = np.arange(len(used))
    projected = top_pos[used].copy()
    projected[:, 1] = wy
    colors = grid_colors[used].copy()
    colors[height[used] == wy] = shallow_color
    pos = list(projected)
    col = list(colors)
    by_coordinate = {tuple(p): i for i, p in enumerate(pos)}
    edge_cache = {}
    mixed_tris = []

    def crossing(a, b):
        a, b = int(a), int(b)
        if height[a] == wy:
            return int(grid_to_water[a])
        if height[b] == wy:
            return int(grid_to_water[b])
        key = tuple(sorted((a, b)))
        if key not in edge_cache:
            lo, hi = key
            v0, v1 = top_pos[[lo, hi]].astype(np.float64)
            t = (float(wy) - v0[1]) / (v1[1] - v0[1])
            if not 0.0 < t < 1.0:
                raise ValueError("Invalid water-edge intersection")
            p = (v0 + t * (v1 - v0)).astype(np.float32)
            p[1] = wy
            coord = tuple(p)
            j = by_coordinate.get(coord)
            if j is None:
                j = len(pos)
                pos.append(p)
                col.append(shallow_color.copy())
                by_coordinate[coord] = j
            edge_cache[key] = j
        return edge_cache[key]

    # Complete wet facets remain vectorized. Only mixed shore facets
    # need a tiny polygon clipping loop.
    complete = grid_to_water[src[full]].astype(np.uint32)
    for face in src[~full]:
        polygon = []
        for a, b in zip(face, np.roll(face, -1), strict=True):
            if inside[a]:
                polygon.append(int(grid_to_water[a]))
            if bool(inside[a]) != bool(inside[b]):
                polygon.append(crossing(a, b))
        # Equality and sub-ULP shoreline slivers can collapse in exported
        # float32. Deduplicate and never emit zero/negative-area faces.
        compact = []
        for v in polygon:
            if v not in compact:
                compact.append(v)
        for j in range(1, len(compact)-1):
            a, b, c = compact[0], compact[j], compact[j+1]
            p0, p1, p2 = (np.asarray(pos[i], np.float64) for i in (a,b,c))
            ab, ac = p1-p0, p2-p0
            area2 = ab[2]*ac[0] - ab[0]*ac[2]
            if area2 > 0:
                mixed_tris.append((a,b,c))
            elif area2 < -1e-12:
                raise ValueError("Unexpected reversed clipped water facet")
    tris = np.concatenate((complete, np.asarray(mixed_tris, np.uint32).reshape(-1,3)), axis=0)
    if not len(tris):
        return (np.empty((0,3), np.float32), np.empty((0,3), np.float32),
                np.empty((0,3), np.uint32))
    # No orphan dry vertices or collapsed shoreline points in the export.
    keep, inverse = np.unique(tris, return_inverse=True)
    return (np.asarray(pos, np.float32)[keep], np.asarray(col, np.float32)[keep],
            inverse.reshape(-1,3).astype(np.uint32))


def _build_terrain_mesh(
    preset: BiomePreset,
    h: np.ndarray,
    surface_normals: np.ndarray,
    surface_colors: np.ndarray,
    relief_scale: float,
    water_level: float,
    base_y: float = -0.22,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build a closed positional-weld terrain shell and an optional open water overlay."""
    res = h.shape[0]
    coords = np.linspace(-1.0, 1.0, res, dtype=np.float32)
    gx, gz = np.meshgrid(coords, coords)
    gy = (h * relief_scale).astype(np.float32)

    # 1. Top terrain surface
    top_pos = np.stack([gx, gy, gz], axis=-1).reshape(-1, 3)
    top_nrm = surface_normals.reshape(-1, 3)
    top_col = surface_colors.reshape(-1, 3)

    r_idx = np.arange(res - 1, dtype=np.uint32)
    c_idx = np.arange(res - 1, dtype=np.uint32)
    rr, cc = np.meshgrid(r_idx, c_idx, indexing="ij")
    v00 = (rr * res + cc).ravel()
    v10 = v00 + 1
    v01 = v00 + res
    v11 = v01 + 1
    # Counter-clockwise when viewed from +Y (right-handed Y-up)
    tri_a = np.stack([v00, v01, v10], axis=-1)
    tri_b = np.stack([v10, v01, v11], axis=-1)
    top_tris = np.concatenate([tri_a, tri_b], axis=0)

    pos_parts = [top_pos]
    nrm_parts = [top_nrm]
    col_parts = [top_col]
    tri_parts = [top_tris]
    v_offset = top_pos.shape[0]

    # 2. Open water/lava overlay, clipped to each actual top triangle.
    if preset.has_water and water_level > 0.005:
        water_y = np.float32(water_level * relief_scale)
        w_depth = np.clip((water_level - h) / max(water_level, 0.08), 0.0, 1.0)
        c_sh = np.array(preset.water_shallow, dtype=np.float32)
        c_dp = np.array(preset.water_deep, dtype=np.float32)
        w_col_grid = _lerp_color(c_sh, c_dp, np.sqrt(w_depth)).reshape(-1,3)
        w_pos, w_col, w_tris = _clip_water_triangles(top_pos, top_tris, water_y, w_col_grid, c_sh)
        if len(w_tris):
            w_nrm = np.tile(np.array([[0.0, 1.0, 0.0]], dtype=np.float32), (len(w_pos), 1))
            pos_parts.append(w_pos)
            nrm_parts.append(w_nrm)
            col_parts.append(w_col)
            tri_parts.append(w_tris + v_offset)
            v_offset += len(w_pos)

    # 3. Four geological cutaway skirt walls with crisp outward normals
    skirt_top_col = np.array(preset.skirt_layers[0], dtype=np.float32)
    skirt_bot_col = np.array(preset.skirt_layers[3], dtype=np.float32)

    edges = [
        # (xs, zs, ys, normal, flip_winding)
        (gx[0, :], gz[0, :], gy[0, :], (0.0, 0.0, -1.0), False),  # North (-Z)
        (gx[-1, :], gz[-1, :], gy[-1, :], (0.0, 0.0, 1.0), True),  # South (+Z)
        (gx[:, 0], gz[:, 0], gy[:, 0], (-1.0, 0.0, 0.0), True),  # West (-X)
        (gx[:, -1], gz[:, -1], gy[:, -1], (1.0, 0.0, 0.0), False),  # East (+X)
    ]

    for ex, ez, ey, n_vec, flip in edges:
        top_edge = np.stack([ex, ey, ez], axis=-1)
        bot_edge = np.stack([ex, np.full_like(ey, base_y), ez], axis=-1)
        wall_pos = np.concatenate([top_edge, bot_edge], axis=0).astype(np.float32)
        wall_nrm = np.tile(np.array([n_vec], dtype=np.float32), (2 * res, 1))
        wall_col = np.concatenate(
            [
                np.tile(skirt_top_col, (res, 1)),
                np.tile(skirt_bot_col, (res, 1)),
            ],
            axis=0,
        ).astype(np.float32)

        idx = np.arange(res - 1, dtype=np.uint32)
        t0 = v_offset + idx
        t1 = t0 + 1
        b0 = v_offset + res + idx
        b1 = b0 + 1
        if flip:
            wt = np.concatenate(
                [np.stack([t0, b0, t1], axis=-1), np.stack([t1, b0, b1], axis=-1)],
                axis=0,
            )
        else:
            wt = np.concatenate(
                [np.stack([t0, t1, b0], axis=-1), np.stack([t1, b1, b0], axis=-1)],
                axis=0,
            )
        pos_parts.append(wall_pos)
        nrm_parts.append(wall_nrm)
        col_parts.append(wall_col)
        tri_parts.append(wt)
        v_offset += wall_pos.shape[0]

    # 4. Flat bottom cap (-Y normal).
    # Match every skirt-bottom segment, not just its four corners.  Keep
    # separate flat-normal vertices for shading, but coordinate welding can
    # now recover the closed terrain shell without bottom T-junctions.
    top_grid = top_pos.reshape(res, res, 3)
    perimeter = np.concatenate(
        [top_grid[0, :], top_grid[1:, -1], top_grid[-1, -2::-1], top_grid[-2:0:-1, 0]],
        axis=0,
    )
    perimeter[:, 1] = np.float32(base_y)
    perimeter_count = len(perimeter)
    bot_pos = np.concatenate(
        [perimeter, np.array([[0.0, base_y, 0.0]], dtype=np.float32)],
        axis=0,
    )
    bot_nrm = np.tile(np.array([[0.0, -1.0, 0.0]], dtype=np.float32), (len(bot_pos), 1))
    bot_col = np.tile(skirt_bot_col, (len(bot_pos), 1)).astype(np.float32)
    ring = np.arange(perimeter_count, dtype=np.uint32)
    center = np.full(perimeter_count, v_offset + perimeter_count, dtype=np.uint32)
    bot_tris = np.stack(
        [center, v_offset + ring, v_offset + (ring + 1) % perimeter_count],
        axis=-1,
    )

    pos_parts.append(bot_pos)
    nrm_parts.append(bot_nrm)
    col_parts.append(bot_col)
    tri_parts.append(bot_tris)

    positions = np.concatenate(pos_parts, axis=0).astype(np.float32)
    normals = np.concatenate(nrm_parts, axis=0).astype(np.float32)
    colors = np.clip(np.concatenate(col_parts, axis=0), 0.0, 1.0).astype(np.float32)
    indices = np.concatenate(tri_parts, axis=0).astype(np.uint32)
    return positions, normals, colors, indices


def generate_terrain(
    preset_name: str = "alpine-peaks",
    *,
    seed: int | None = None,
    resolution: int = 128,
    erosion_strength: float | None = None,
    relief_scale: float | None = None,
    water_level: float | None = None,
) -> TerrainData:
    """Generate an eroded heightfield, biome colors, and cutaway terrain mesh."""
    preset = get_preset(preset_name)
    res = int(np.clip(resolution, 32, 256))
    actual_seed = preset.default_seed if seed is None else int(seed)
    actual_erosion = (
        preset.erosion_strength if erosion_strength is None else float(np.clip(erosion_strength, 0.0, 1.0))
    )
    actual_relief = (
        preset.relief_scale if relief_scale is None else float(np.clip(relief_scale, 0.15, 1.5))
    )
    actual_water = (
        preset.water_level if water_level is None else float(np.clip(water_level, 0.0, 0.85))
    )

    rng = np.random.default_rng(actual_seed)
    lin = np.linspace(-1.0, 1.0, res, dtype=np.float32)
    x, y = np.meshgrid(lin, lin)

    pre_erosion = _shape_heightfield(preset, x, y, rng)
    eroded, flow_map = _hydraulic_erosion(
        pre_erosion,
        strength=actual_erosion,
        iterations=preset.erosion_iterations,
        rng=rng,
    )

    # Moisture combines low-frequency climate fBm, water proximity, and eroded flow
    climate = _fbm(x + 7.2, y - 5.1, rng, octaves=4, base_freq=1.6)
    water_prox = np.exp(-np.maximum(eroded - actual_water, 0.0) * 6.0) if preset.has_water else 0.0
    moisture = np.clip(0.55 * climate + 0.30 * water_prox + 0.25 * flow_map, 0.0, 1.0).astype(np.float32)

    surface_normals, slope = _compute_normals_and_slope(eroded, actual_relief)
    surface_colors = _classify_biome_colors(preset, eroded, slope, moisture, flow_map, actual_water)

    positions, normals, colors, indices = _build_terrain_mesh(
        preset=preset,
        h=eroded,
        surface_normals=surface_normals,
        surface_colors=surface_colors,
        relief_scale=actual_relief,
        water_level=actual_water,
    )

    return TerrainData(
        preset=preset,
        seed=actual_seed,
        resolution=res,
        relief_scale=actual_relief,
        water_level=actual_water,
        erosion_strength=actual_erosion,
        erosion_iterations=preset.erosion_iterations,
        heightfield=eroded,
        pre_erosion_heightfield=pre_erosion,
        moisture=moisture,
        slope=slope,
        flow_map=flow_map,
        surface_colors=surface_colors,
        surface_normals=surface_normals,
        positions=positions,
        normals=normals,
        colors=colors,
        indices=indices,
    )
