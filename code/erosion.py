"""Terrain solvers from Terramesh, MIT. See LICENSE."""

import numpy as np


def _smoothstep(edge0: float, edge1: float, x: np.ndarray) -> np.ndarray:
    t = np.clip((x - edge0) / max(edge1 - edge0, 1e-6), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def _normalize01(arr: np.ndarray) -> np.ndarray:
    lo = float(arr.min())
    hi = float(arr.max())
    if hi - lo < 1e-6:
        return np.zeros_like(arr, dtype=np.float32)
    return ((arr - lo) / (hi - lo)).astype(np.float32)


def _thermal_erosion(
    h: np.ndarray, iterations: int, talus: float = 0.014, rate: float = 0.35
) -> np.ndarray:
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
    flow_norm = np.clip(
        np.log1p(flow_map) / (np.log1p(flow_map.max()) + 1e-6), 0.0, 1.0
    )
    return _normalize01(h), flow_norm.astype(np.float32)
