"""CPU vectorized 3D cutaway terrain block renderer, proof-sheet composer, and turntable GIF generator."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .generator import TerrainData, generate_terrain
from .presets import list_presets

_FONT_CANDIDATES_BOLD = (
    "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
    "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
)
_FONT_CANDIDATES_REG = (
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
)
_FONT_CANDIDATES_MONO = (
    "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    "/usr/share/fonts/dejavu/DejaVuSansMono.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf",
)


def _load_font(candidates: tuple[str, ...], size: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    for path in candidates:
        if Path(path).exists():
            try:
                return ImageFont.truetype(path, size=size)
            except OSError:
                continue
    return ImageFont.load_default()


def _sample_bilinear_2d(grid: np.ndarray, x: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Bilinear sample of a (res, res) grid for world coords x, z in [-1, 1]."""
    res = grid.shape[0]
    u = np.clip((x + 1.0) * 0.5 * (res - 1), 0.0, res - 1.001)
    v = np.clip((z + 1.0) * 0.5 * (res - 1), 0.0, res - 1.001)
    ix = u.astype(np.int32)
    iz = v.astype(np.int32)
    fx = u - ix
    fz = v - iz
    c00 = grid[iz, ix]
    c10 = grid[iz, ix + 1]
    c01 = grid[iz + 1, ix]
    c11 = grid[iz + 1, ix + 1]
    return (
        c00 * (1.0 - fx) * (1.0 - fz)
        + c10 * fx * (1.0 - fz)
        + c01 * (1.0 - fx) * fz
        + c11 * fx * fz
    )


def _sample_bilinear_rgb(grid: np.ndarray, x: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Bilinear sample of a (res, res, 3) grid for world coords x, z in [-1, 1]."""
    res = grid.shape[0]
    u = np.clip((x + 1.0) * 0.5 * (res - 1), 0.0, res - 1.001)
    v = np.clip((z + 1.0) * 0.5 * (res - 1), 0.0, res - 1.001)
    ix = u.astype(np.int32)
    iz = v.astype(np.int32)
    fx = (u - ix)[:, None]
    fz = (v - iz)[:, None]
    c00 = grid[iz, ix]
    c10 = grid[iz, ix + 1]
    c01 = grid[iz + 1, ix]
    c11 = grid[iz + 1, ix + 1]
    return (
        c00 * (1.0 - fx) * (1.0 - fz)
        + c10 * fx * (1.0 - fz)
        + c01 * (1.0 - fx) * fz
        + c11 * fx * fz
    )


def _shade_skirt(
    preset_layers: tuple[tuple[float, float, float], ...],
    px: np.ndarray,
    py: np.ndarray,
    pz: np.ndarray,
    surf_y: np.ndarray,
    base_y: float,
    normal: np.ndarray,
    sun_dir: np.ndarray,
) -> np.ndarray:
    """Shade geological cross-section cutaway skirt with stratified sedimentary/rock bands."""
    span = np.maximum(surf_y - base_y, 0.08)
    wave = 0.035 * np.sin(px * 6.5 + pz * 5.2) + 0.018 * np.cos(px * 13.0 - pz * 11.0)
    depth = np.clip((surf_y - py) / span + wave, 0.0, 1.0)

    c0 = np.array(preset_layers[0], dtype=np.float32)
    c1 = np.array(preset_layers[1], dtype=np.float32)
    c2 = np.array(preset_layers[2], dtype=np.float32)
    c3 = np.array(preset_layers[3], dtype=np.float32)

    col = np.empty((depth.shape[0], 3), dtype=np.float32)
    m1 = depth < 0.20
    m2 = (depth >= 0.20) & (depth < 0.55)
    m3 = depth >= 0.55

    t1 = np.clip(depth[m1] / 0.20, 0.0, 1.0)[:, None]
    col[m1] = c0 * (1.0 - t1) + c1 * t1

    t2 = np.clip((depth[m2] - 0.20) / 0.35, 0.0, 1.0)[:, None]
    col[m2] = c1 * (1.0 - t2) + c2 * t2

    t3 = np.clip((depth[m3] - 0.55) / 0.45, 0.0, 1.0)[:, None]
    col[m3] = c2 * (1.0 - t3) + c3 * t3

    # Subtle crisp rock strata striations
    striation = 0.93 + 0.07 * np.sin(py * 52.0 + px * 3.0 - pz * 3.0)
    col *= striation[:, None]

    ndotl = np.clip(np.sum(normal * sun_dir[None, :], axis=-1), 0.0, 1.0)
    # Ambient occlusion darkening near the bottom edge of the cutaway block
    ao = 0.72 + 0.28 * np.clip((py - base_y) / 0.14, 0.0, 1.0)
    lit = (0.28 + 0.82 * ndotl) * ao
    return (np.clip(col, 0.0, 1.0) ** 1.9) * lit[:, None]


def render_terrain(
    terrain: TerrainData,
    *,
    width: int = 800,
    height: int = 520,
    azimuth_deg: float | None = None,
    elevation_deg: float | None = None,
    show_hud: bool = True,
    compact_hud: bool = False,
) -> Image.Image:
    """Render a crisp 3D cutaway geological diorama of TerrainData on CPU using NumPy."""
    preset = terrain.preset
    az = np.deg2rad(preset.default_azimuth if azimuth_deg is None else azimuth_deg)
    el = np.deg2rad(preset.default_elevation if elevation_deg is None else elevation_deg)

    h_world = (terrain.heightfield * terrain.relief_scale).astype(np.float32)
    base_y = float(terrain.base_y)
    max_y = float(h_world.max()) + 0.015
    water_y = float(terrain.water_level * terrain.relief_scale)
    has_water = preset.has_water and terrain.water_level > 0.005

    sun = np.array(preset.sun_dir, dtype=np.float32)
    sun /= np.linalg.norm(sun) + 1e-6

    # Perspective camera framing the floating cutaway block
    target = np.array([0.0, 0.12, 0.0], dtype=np.float32)
    dist = 3.55
    cam_pos = target + np.array(
        [
            dist * np.cos(el) * np.cos(az),
            dist * np.sin(el),
            dist * np.cos(el) * np.sin(az),
        ],
        dtype=np.float32,
    )
    forward = target - cam_pos
    forward /= np.linalg.norm(forward)
    world_up = np.array([0.0, 1.0, 0.0], dtype=np.float32)
    right = np.cross(forward, world_up)
    right /= np.linalg.norm(right)
    up = np.cross(right, forward)

    aspect = width / float(height)
    fov_scale = np.tan(np.deg2rad(19.5))

    u = (np.linspace(-1.0, 1.0, width, dtype=np.float32)) * aspect * fov_scale
    v = (np.linspace(1.0, -1.0, height, dtype=np.float32)) * fov_scale
    uu, vv = np.meshgrid(u, v)

    rd = (
        forward[None, None, :]
        + uu[..., None] * right[None, None, :]
        + vv[..., None] * up[None, None, :]
    )
    rd /= np.linalg.norm(rd, axis=-1, keepdims=True)
    rd_flat = rd.reshape(-1, 3)

    # Background studio gradient + soft floor drop shadow beneath the floating block
    bg_t = np.linspace(0.0, 1.0, height, dtype=np.float32)[:, None, None]
    sky_top = np.array(preset.sky_top, dtype=np.float32) ** 1.8
    sky_bot = np.array(preset.sky_bottom, dtype=np.float32) ** 1.8
    img = (sky_top * (1.0 - bg_t) + sky_bot * bg_t) * np.ones((height, width, 1), dtype=np.float32)
    # Radial vignette for studio depth
    rad2 = (uu / (aspect * fov_scale)) ** 2 + (vv / fov_scale) ** 2
    img *= (1.0 - 0.18 * np.clip(rad2 * 0.5, 0.0, 1.0))[..., None]
    img_flat = img.reshape(-1, 3)

    # Virtual floor drop shadow below block
    floor_y = base_y - 0.05
    floor_mask = rd_flat[:, 1] < -0.02
    if np.any(floor_mask):
        t_fl = (floor_y - cam_pos[1]) / rd_flat[floor_mask, 1]
        fx = cam_pos[0] + rd_flat[floor_mask, 0] * t_fl
        fz = cam_pos[2] + rd_flat[floor_mask, 2] * t_fl
        # Offset shadow slightly away from sun
        sx = fx + sun[0] * 0.18
        sz = fz + sun[2] * 0.18
        d_box = np.maximum(np.abs(sx) - 1.0, np.abs(sz) - 1.0)
        shadow_alpha = np.exp(-np.maximum(d_box, 0.0) * 6.5) * 0.42
        img_flat[floor_mask] *= (1.0 - shadow_alpha)[:, None]

    # Ray-AABB intersection with [-1, 1] x [base_y, max_y] x [-1, 1]
    bmin = np.array([-1.0, base_y, -1.0], dtype=np.float32)
    bmax = np.array([1.0, max_y, 1.0], dtype=np.float32)
    inv_rd = 1.0 / np.where(np.abs(rd_flat) < 1e-7, 1e-7, rd_flat)
    t0 = (bmin[None, :] - cam_pos[None, :]) * inv_rd
    t1 = (bmax[None, :] - cam_pos[None, :]) * inv_rd
    tmin = np.minimum(t0, t1)
    tmax = np.maximum(t0, t1)
    t_enter = np.maximum(np.maximum(tmin[:, 0], tmin[:, 1]), tmin[:, 2])
    t_exit = np.minimum(np.minimum(tmax[:, 0], tmax[:, 1]), tmax[:, 2])

    box_hit_idx = np.flatnonzero((t_exit > t_enter) & (t_exit > 0.0))
    if box_hit_idx.size == 0:
        return Image.fromarray(np.clip(img * 255.0, 0, 255).astype(np.uint8), mode="RGB")

    r_rd = rd_flat[box_hit_idx]
    r_enter = np.maximum(t_enter[box_hit_idx], 0.0)
    r_exit = t_exit[box_hit_idx]

    p_enter = cam_pos[None, :] + r_rd * r_enter[:, None]
    h_enter = _sample_bilinear_2d(h_world, p_enter[:, 0], p_enter[:, 2])

    # Determine outward normal of the box wall at entry
    wall_n = np.zeros_like(p_enter)
    on_x = np.abs(p_enter[:, 0]) >= 0.996
    on_z = (~on_x) & (np.abs(p_enter[:, 2]) >= 0.996)
    wall_n[on_x, 0] = np.sign(p_enter[on_x, 0])
    wall_n[on_z, 2] = np.sign(p_enter[on_z, 2])
    is_side_wall = on_x | on_z

    # 1. Cutaway solid rock skirt hit (ray enters side wall below terrain surface)
    skirt_mask = is_side_wall & (p_enter[:, 1] <= h_enter)
    if np.any(skirt_mask):
        sk_col = _shade_skirt(
            preset.skirt_layers,
            p_enter[skirt_mask, 0],
            p_enter[skirt_mask, 1],
            p_enter[skirt_mask, 2],
            h_enter[skirt_mask],
            base_y,
            wall_n[skirt_mask],
            sun,
        )
        img_flat[box_hit_idx[skirt_mask]] = sk_col

    # 2. Cutaway water/lava volume cross-section edge (enters side wall between terrain & water_y)
    water_wall_mask = (
        is_side_wall
        & (~skirt_mask)
        & has_water
        & (p_enter[:, 1] <= water_y)
        & (p_enter[:, 1] > h_enter)
    )
    if np.any(water_wall_mask):
        w_n = wall_n[water_wall_mask]
        ndotl = np.clip(np.sum(w_n * sun[None, :], axis=-1), 0.0, 1.0)
        if preset.water_emissive:
            c_w = np.array(preset.water_shallow, dtype=np.float32) * 0.95
            img_flat[box_hit_idx[water_wall_mask]] = c_w[None, :] * (0.85 + 0.25 * ndotl)[:, None]
        else:
            depth_w = np.clip((water_y - p_enter[water_wall_mask, 1]) / max(water_y - base_y, 0.08), 0.0, 1.0)
            c_sh = np.array(preset.water_shallow, dtype=np.float32) ** 1.7
            c_dp = np.array(preset.water_deep, dtype=np.float32) ** 1.8
            c_w = c_sh[None, :] * (1.0 - depth_w[:, None]) + c_dp[None, :] * depth_w[:, None]
            img_flat[box_hit_idx[water_wall_mask]] = c_w * (0.48 + 0.52 * ndotl)[:, None]

    # 3. Remaining rays march across the interior of the bounding box
    march_local = np.flatnonzero(~(skirt_mask | water_wall_mask))
    if march_local.size > 0:
        m_idx = box_hit_idx[march_local]
        m_rd = r_rd[march_local]
        m_t0 = r_enter[march_local]
        m_t1 = r_exit[march_local]

        steps = 84
        dt = (m_t1 - m_t0) / float(steps)
        t_cur = m_t0.copy()
        hit = np.zeros(m_idx.size, dtype=bool)
        t_hit_hi = m_t1.copy()
        t_hit_lo = m_t0.copy()

        for _ in range(steps):
            active = ~hit
            if not np.any(active):
                break
            t_next = t_cur[active] + dt[active]
            px = cam_pos[0] + m_rd[active, 0] * t_next
            py = cam_pos[1] + m_rd[active, 1] * t_next
            pz = cam_pos[2] + m_rd[active, 2] * t_next
            hv = _sample_bilinear_2d(h_world, px, pz)
            crossed = py <= hv
            if np.any(crossed):
                act_ids = np.flatnonzero(active)
                hit_ids = act_ids[crossed]
                hit[hit_ids] = True
                t_hit_lo[hit_ids] = t_cur[hit_ids]
                t_hit_hi[hit_ids] = t_next[crossed]
            t_cur[active] = t_next

        # Binary search refinement on terrain hits
        hit_ids = np.flatnonzero(hit)
        if hit_ids.size > 0:
            lo = t_hit_lo[hit_ids]
            hi = t_hit_hi[hit_ids]
            h_rd = m_rd[hit_ids]
            for _ in range(6):
                mid = 0.5 * (lo + hi)
                px = cam_pos[0] + h_rd[:, 0] * mid
                py = cam_pos[1] + h_rd[:, 1] * mid
                pz = cam_pos[2] + h_rd[:, 2] * mid
                hv = _sample_bilinear_2d(h_world, px, pz)
                below = py <= hv
                hi = np.where(below, mid, hi)
                lo = np.where(below, lo, mid)
            t_terrain = 0.5 * (lo + hi)

            px = cam_pos[0] + h_rd[:, 0] * t_terrain
            py = cam_pos[1] + h_rd[:, 1] * t_terrain
            pz = cam_pos[2] + h_rd[:, 2] * t_terrain

            albedo = np.clip(_sample_bilinear_rgb(terrain.surface_colors, px, pz), 0.0, 1.0) ** 1.9
            nrm = _sample_bilinear_rgb(terrain.surface_normals, px, pz)
            nrm /= np.linalg.norm(nrm, axis=-1, keepdims=True) + 1e-6

            # Fast soft shadow raymarch toward the sun
            shadow = np.ones(hit_ids.size, dtype=np.float32)
            for s_step in range(1, 17):
                sd = 0.018 * s_step
                sx = px + sun[0] * sd
                sy = py + sun[1] * sd
                sz = pz + sun[2] * sd
                inside = (np.abs(sx) <= 1.0) & (np.abs(sz) <= 1.0)
                if not np.any(inside):
                    break
                sh = _sample_bilinear_2d(h_world, sx[inside], sz[inside])
                occ = sh - sy[inside]
                # Soft penumbra factor
                pen = np.clip(1.0 - occ * 18.0, 0.22, 1.0)
                shadow[inside] = np.minimum(shadow[inside], pen)

            ndotl = np.clip(np.sum(nrm * sun[None, :], axis=-1), 0.0, 1.0)
            hemi = 0.5 + 0.5 * nrm[:, 1]
            sky_amb = (
                np.array([0.22, 0.28, 0.36], dtype=np.float32)[None, :] * hemi[:, None]
                + np.array([0.10, 0.09, 0.08], dtype=np.float32)[None, :] * (1.0 - hemi)[:, None]
            )
            sun_tint = np.array([1.08, 1.02, 0.94], dtype=np.float32)[None, :]
            direct = sun_tint * (ndotl * shadow)[:, None] * 0.98

            # Subtle Blinn-Phong rock/snow sheen
            half_v = sun[None, :] - h_rd
            half_v /= np.linalg.norm(half_v, axis=-1, keepdims=True) + 1e-6
            spec = (np.clip(np.sum(nrm * half_v, axis=-1), 0.0, 1.0) ** 28.0) * shadow * 0.14

            surf_rgb = albedo * (sky_amb + direct) + spec[:, None]

            # Warm magma bounce glow on inner caldera walls
            if preset.water_emissive:
                near_lava = np.exp(-np.maximum(py - water_y, 0.0) * 14.0) * np.exp(-(px * px + pz * pz) * 2.5)
                surf_rgb += np.array([0.95, 0.34, 0.06], dtype=np.float32)[None, :] * (near_lava * 0.55)[:, None]

            # Subtle depth fog for 3D scale
            fog = np.clip((t_terrain - 2.6) / 3.8, 0.0, 0.18)[:, None]
            surf_rgb = surf_rgb * (1.0 - fog) + sky_bot[None, :] * fog

            # Check if water plane is hit BEFORE the terrain surface
            if has_water:
                t_w = (water_y - cam_pos[1]) / np.where(np.abs(h_rd[:, 1]) < 1e-6, -1e-6, h_rd[:, 1])
                wx = cam_pos[0] + h_rd[:, 0] * t_w
                wz = cam_pos[2] + h_rd[:, 2] * t_w
                in_water = (
                    (h_rd[:, 1] < -1e-4)
                    & (t_w >= m_t0[hit_ids] - 1e-4)
                    & (t_w < t_terrain)
                    & (np.abs(wx) <= 1.0)
                    & (np.abs(wz) <= 1.0)
                )
                if np.any(in_water):
                    w_px = wx[in_water]
                    w_pz = wz[in_water]
                    bed_y = _sample_bilinear_2d(h_world, w_px, w_pz)
                    depth = np.maximum(water_y - bed_y, 0.0)
                    c_sh = np.array(preset.water_shallow, dtype=np.float32) ** 1.7
                    c_dp = np.array(preset.water_deep, dtype=np.float32) ** 1.8

                    if preset.water_emissive:
                        # Molten glowing lava lake with cooling crust ripples
                        crust = 0.5 + 0.5 * np.sin(w_px * 26.0 + np.cos(w_pz * 22.0) * 1.6)
                        hot = np.clip(1.0 - np.exp(-depth * 14.0) * 0.35 + 0.25 * crust, 0.0, 1.0)
                        w_col = c_dp[None, :] * (1.0 - hot[:, None]) + c_sh[None, :] * hot[:, None]
                        w_col *= 1.18
                    else:
                        absorb = 1.0 - np.exp(-depth * 11.0)
                        w_col = c_sh[None, :] * (1.0 - absorb[:, None]) + c_dp[None, :] * absorb[:, None]
                        # Gentle water ripple normals & Fresnel specular glint
                        rip_x = 0.025 * np.sin(w_px * 45.0 + w_pz * 18.0)
                        rip_z = 0.025 * np.cos(w_pz * 42.0 - w_px * 20.0)
                        wn = np.stack([rip_x, np.ones_like(rip_x), rip_z], axis=-1)
                        wn /= np.linalg.norm(wn, axis=-1, keepdims=True)
                        view_v = -h_rd[in_water]
                        fresnel = 0.08 + 0.55 * ((1.0 - np.clip(np.sum(wn * view_v, axis=-1), 0.0, 1.0)) ** 3.5)
                        wh = sun[None, :] + view_v
                        wh /= np.linalg.norm(wh, axis=-1, keepdims=True)
                        w_spec = (np.clip(np.sum(wn * wh, axis=-1), 0.0, 1.0) ** 96.0) * 0.85
                        foam = np.exp(-depth * 85.0) * 0.42
                        w_col = (
                            w_col * (0.45 + 0.55 * sun[1])
                            + sky_bot[None, :] * fresnel[:, None]
                            + np.array([1.0, 0.98, 0.92], dtype=np.float32)[None, :] * (w_spec + foam)[:, None]
                        )
                    surf_rgb[in_water] = w_col

            img_flat[m_idx[hit_ids]] = surf_rgb

    # Filmic tone mapping + sRGB gamma
    rgb = img_flat.reshape(height, width, 3)
    rgb = np.clip(rgb, 0.0, 4.0)
    rgb = (rgb * (2.51 * rgb + 0.03)) / (rgb * (2.43 * rgb + 0.59) + 0.14)
    rgb = np.clip(rgb, 0.0, 1.0) ** (1.0 / 2.2)
    pil_img = Image.fromarray((rgb * 255.0 + 0.5).astype(np.uint8), mode="RGB")

    if show_hud:
        pil_img = _draw_hud(pil_img, terrain, compact=compact_hud)
    return pil_img


def _draw_hud(img: Image.Image, terrain: TerrainData, *, compact: bool = False) -> Image.Image:
    w, h = img.size
    rgba = img.convert("RGBA")
    overlay = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    draw = ImageDraw.Draw(overlay)

    if compact:
        title_f = _load_font(_FONT_CANDIDATES_BOLD, 14)
        mono_f = _load_font(_FONT_CANDIDATES_MONO, 10)
        pad = 10
        draw.rounded_rectangle([pad, pad, pad + 215, pad + 42], radius=8, fill=(10, 14, 22, 185), outline=(90, 120, 160, 110))
        draw.text((pad + 10, pad + 6), terrain.preset.title.upper(), font=title_f, fill=(240, 246, 255, 255))
        draw.text(
            (pad + 10, pad + 24),
            f"SEED {terrain.seed}  |  {terrain.triangle_count:,} TRIS",
            font=mono_f,
            fill=(155, 195, 235, 235),
        )
    else:
        title_f = _load_font(_FONT_CANDIDATES_BOLD, max(15, int(w * 0.025)))
        sub_f = _load_font(_FONT_CANDIDATES_REG, max(11, int(w * 0.017)))
        mono_f = _load_font(_FONT_CANDIDATES_MONO, max(11, int(w * 0.0165)))

        # Top-left title badge
        pad = 14
        title_text = terrain.preset.title
        sub_text = terrain.preset.subtitle
        tb = draw.textbbox((0, 0), title_text, font=title_f)
        sb = draw.textbbox((0, 0), sub_text, font=sub_f)
        box_w = min(w - 2 * pad, max(tb[2] - tb[0], sb[2] - sb[0]) + 26)
        box_h = (tb[3] - tb[1]) + (sb[3] - sb[1]) + 22
        draw.rounded_rectangle(
            [pad, pad, pad + box_w, pad + box_h],
            radius=9,
            fill=(9, 13, 21, 188),
            outline=(110, 145, 185, 105),
            width=1,
        )
        draw.text((pad + 12, pad + 7), title_text, font=title_f, fill=(244, 248, 255, 255))
        draw.text((pad + 12, pad + 11 + (tb[3] - tb[1])), sub_text, font=sub_f, fill=(176, 196, 220, 235))

        # Bottom compact telemetry bar
        e_lo, e_hi = terrain.elevation_range_meters
        bar_h = max(28, int(h * 0.068))
        y0 = h - bar_h - 10
        draw.rounded_rectangle(
            [pad, y0, w - pad, h - 10],
            radius=7,
            fill=(9, 13, 21, 195),
            outline=(95, 125, 165, 95),
            width=1,
        )
        left_stat = f"VERTS {terrain.vertex_count:,}  |  TRIS {terrain.triangle_count:,}  |  ELEV {e_lo:,.0f}..{e_hi:,.0f}m"
        right_stat = f"EROSION {int(round(terrain.erosion_strength * 100))}% ({terrain.erosion_iterations}it)  |  SEED {terrain.seed}"
        lb = draw.textbbox((0, 0), left_stat, font=mono_f)
        rb = draw.textbbox((0, 0), right_stat, font=mono_f)
        text_y = y0 + (bar_h - (lb[3] - lb[1])) // 2 - 1
        draw.text((pad + 12, text_y), left_stat, font=mono_f, fill=(224, 236, 248, 245))
        rx = w - pad - 12 - (rb[2] - rb[0])
        if rx > pad + 18 + (lb[2] - lb[0]):
            draw.text((rx, text_y), right_stat, font=mono_f, fill=(142, 208, 238, 240))

    return Image.alpha_composite(rgba, overlay).convert("RGB")


def render_proof_sheet(
    output_path: str | Path,
    *,
    resolution: int = 128,
    tile_width: int = 620,
    tile_height: int = 400,
) -> Path:
    """Render a 3x2 comparison proof sheet covering all 6 biome presets."""
    presets = list_presets()
    cols, rows = 3, 2
    gap = 16
    margin = 20
    header_h = 64
    canvas_w = margin * 2 + cols * tile_width + (cols - 1) * gap
    canvas_h = header_h + margin + rows * tile_height + (rows - 1) * gap + margin

    sheet = Image.new("RGB", (canvas_w, canvas_h), (11, 15, 23))
    draw = ImageDraw.Draw(sheet)

    head_f = _load_font(_FONT_CANDIDATES_BOLD, 24)
    sub_f = _load_font(_FONT_CANDIDATES_MONO, 13)
    draw.text(
        (margin, 14),
        "TERRAMESH v1.0  —  PROCEDURAL 3D TERRAIN & BIOME MESH GENERATOR",
        font=head_f,
        fill=(242, 247, 255),
    )
    draw.text(
        (margin, 44),
        "MIT Commercial-Use  |  Hydraulic & Thermal Erosion  |  Binary glTF 2.0 (.glb)  +  Wavefront (.obj/.mtl)  +  16-bit Heightmap (.png)",
        font=sub_f,
        fill=(146, 184, 218),
    )

    for i, preset in enumerate(presets[:6]):
        terrain = generate_terrain(preset.key, resolution=resolution)
        tile = render_terrain(terrain, width=tile_width, height=tile_height, show_hud=True)
        col = i % cols
        row = i // cols
        x = margin + col * (tile_width + gap)
        y = header_h + margin + row * (tile_height + gap)
        sheet.paste(tile, (x, y))
        draw.rectangle([x, y, x + tile_width - 1, y + tile_height - 1], outline=(58, 76, 102), width=1)

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(out, format="PNG", optimize=True)
    return out


def render_demo_gif(
    output_path: str | Path,
    *,
    width: int = 480,
    height: int = 270,
    fps: int = 10,
    resolution: int = 96,
) -> Path:
    """Render a smooth 3D turntable GIF across featured biomes (480x270, 10 fps)."""
    featured = ["alpine-peaks", "volcanic-caldera", "grand-canyon", "archipelago-atoll"]
    frames_per_biome = 12
    frames: list[Image.Image] = []

    for key in featured:
        terrain = generate_terrain(key, resolution=resolution)
        base_az = terrain.preset.default_azimuth
        for f in range(frames_per_biome):
            az = base_az + (f / float(frames_per_biome)) * 90.0
            el = terrain.preset.default_elevation + 3.0 * np.sin(2.0 * np.pi * f / frames_per_biome)
            frame = render_terrain(
                terrain,
                width=width,
                height=height,
                azimuth_deg=float(az),
                elevation_deg=float(el),
                show_hud=True,
                compact_hud=True,
            )
            frames.append(frame.quantize(colors=192, method=Image.Quantize.MEDIANCUT))

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    duration_ms = max(40, int(round(1000.0 / max(fps, 1))))
    frames[0].save(
        out,
        save_all=True,
        append_images=frames[1:],
        duration=duration_ms,
        loop=0,
        optimize=True,
    )
    return out
