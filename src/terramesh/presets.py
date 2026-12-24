"""Declarative biome presets for terramesh."""

from __future__ import annotations

from dataclasses import dataclass

RGB = tuple[float, float, float]


@dataclass(frozen=True)
class BiomePreset:
    key: str
    title: str
    subtitle: str
    feature_mode: str
    default_seed: int
    relief_scale: float
    water_level: float
    erosion_strength: float
    erosion_iterations: int
    ridged_weight: float
    warp_strength: float
    terrace_steps: int
    has_water: bool
    water_emissive: bool
    water_shallow: RGB
    water_deep: RGB
    skirt_layers: tuple[RGB, RGB, RGB, RGB]
    sky_top: RGB
    sky_bottom: RGB
    sun_dir: tuple[float, float, float]
    elevation_meters: tuple[float, float]
    default_azimuth: float
    default_elevation: float


PRESETS: dict[str, BiomePreset] = {
    "alpine-peaks": BiomePreset(
        key="alpine-peaks",
        title="Alpine Peaks",
        subtitle="Glaciated granite ridges, cirques & emerald tarn",
        feature_mode="alpine",
        default_seed=1042,
        relief_scale=0.68,
        water_level=0.22,
        erosion_strength=0.72,
        erosion_iterations=36,
        ridged_weight=0.78,
        warp_strength=0.35,
        terrace_steps=0,
        has_water=True,
        water_emissive=False,
        water_shallow=(0.18, 0.64, 0.62),
        water_deep=(0.06, 0.25, 0.34),
        skirt_layers=(
            (0.28, 0.31, 0.27),
            (0.37, 0.38, 0.41),
            (0.27, 0.29, 0.33),
            (0.18, 0.20, 0.24),
        ),
        sky_top=(0.07, 0.11, 0.18),
        sky_bottom=(0.18, 0.26, 0.36),
        sun_dir=(0.62, 0.66, 0.42),
        elevation_meters=(1150.0, 4280.0),
        default_azimuth=38.0,
        default_elevation=30.0,
    ),
    "volcanic-caldera": BiomePreset(
        key="volcanic-caldera",
        title="Volcanic Caldera",
        subtitle="Breached stratovolcano, basalt ribs & molten lava lake",
        feature_mode="caldera",
        default_seed=2088,
        relief_scale=0.66,
        water_level=0.26,
        erosion_strength=0.55,
        erosion_iterations=30,
        ridged_weight=0.62,
        warp_strength=0.25,
        terrace_steps=0,
        has_water=True,
        water_emissive=True,
        water_shallow=(1.00, 0.72, 0.18),
        water_deep=(0.86, 0.20, 0.04),
        skirt_layers=(
            (0.22, 0.20, 0.20),
            (0.16, 0.15, 0.16),
            (0.28, 0.15, 0.12),
            (0.12, 0.11, 0.13),
        ),
        sky_top=(0.08, 0.06, 0.09),
        sky_bottom=(0.24, 0.13, 0.11),
        sun_dir=(0.56, 0.58, 0.59),
        elevation_meters=(420.0, 3190.0),
        default_azimuth=46.0,
        default_elevation=31.0,
    ),
    "grand-canyon": BiomePreset(
        key="grand-canyon",
        title="Grand Canyon",
        subtitle="Stratified red-sandstone mesas & sinuous river gorge",
        feature_mode="canyon",
        default_seed=3107,
        relief_scale=0.56,
        water_level=0.17,
        erosion_strength=0.64,
        erosion_iterations=32,
        ridged_weight=0.30,
        warp_strength=0.45,
        terrace_steps=8,
        has_water=True,
        water_emissive=False,
        water_shallow=(0.25, 0.56, 0.58),
        water_deep=(0.11, 0.31, 0.38),
        skirt_layers=(
            (0.76, 0.44, 0.28),
            (0.60, 0.28, 0.19),
            (0.78, 0.58, 0.38),
            (0.38, 0.20, 0.16),
        ),
        sky_top=(0.10, 0.11, 0.17),
        sky_bottom=(0.30, 0.23, 0.20),
        sun_dir=(0.70, 0.55, 0.45),
        elevation_meters=(730.0, 2410.0),
        default_azimuth=34.0,
        default_elevation=32.0,
    ),
    "martian-valles": BiomePreset(
        key="martian-valles",
        title="Martian Valles",
        subtitle="Tectonic rift canyon & cratered iron-oxide highlands",
        feature_mode="martian",
        default_seed=4209,
        relief_scale=0.58,
        water_level=0.0,
        erosion_strength=0.38,
        erosion_iterations=24,
        ridged_weight=0.42,
        warp_strength=0.30,
        terrace_steps=5,
        has_water=False,
        water_emissive=False,
        water_shallow=(0.45, 0.20, 0.14),
        water_deep=(0.28, 0.12, 0.09),
        skirt_layers=(
            (0.68, 0.33, 0.20),
            (0.50, 0.23, 0.15),
            (0.36, 0.18, 0.14),
            (0.22, 0.12, 0.10),
        ),
        sky_top=(0.11, 0.07, 0.08),
        sky_bottom=(0.33, 0.19, 0.15),
        sun_dir=(0.72, 0.52, 0.46),
        elevation_meters=(-4200.0, 3100.0),
        default_azimuth=42.0,
        default_elevation=30.0,
    ),
    "fjord-coast": BiomePreset(
        key="fjord-coast",
        title="Fjord Coast",
        subtitle="Sheer glaciated cliffs plunging into deep teal sea",
        feature_mode="fjord",
        default_seed=5315,
        relief_scale=0.62,
        water_level=0.34,
        erosion_strength=0.68,
        erosion_iterations=34,
        ridged_weight=0.58,
        warp_strength=0.38,
        terrace_steps=0,
        has_water=True,
        water_emissive=False,
        water_shallow=(0.12, 0.48, 0.52),
        water_deep=(0.04, 0.16, 0.25),
        skirt_layers=(
            (0.25, 0.30, 0.27),
            (0.30, 0.33, 0.37),
            (0.21, 0.24, 0.29),
            (0.14, 0.17, 0.22),
        ),
        sky_top=(0.06, 0.10, 0.16),
        sky_bottom=(0.16, 0.25, 0.32),
        sun_dir=(0.58, 0.60, 0.55),
        elevation_meters=(0.0, 1680.0),
        default_azimuth=48.0,
        default_elevation=29.0,
    ),
    "archipelago-atoll": BiomePreset(
        key="archipelago-atoll",
        title="Archipelago Atoll",
        subtitle="Tropical volcanic islets, turquoise lagoon & coral sand",
        feature_mode="atoll",
        default_seed=6421,
        relief_scale=0.52,
        water_level=0.36,
        erosion_strength=0.58,
        erosion_iterations=28,
        ridged_weight=0.45,
        warp_strength=0.42,
        terrace_steps=0,
        has_water=True,
        water_emissive=False,
        water_shallow=(0.16, 0.80, 0.78),
        water_deep=(0.04, 0.28, 0.46),
        skirt_layers=(
            (0.76, 0.68, 0.50),
            (0.46, 0.40, 0.33),
            (0.28, 0.26, 0.27),
            (0.16, 0.18, 0.22),
        ),
        sky_top=(0.06, 0.13, 0.20),
        sky_bottom=(0.16, 0.33, 0.40),
        sun_dir=(0.64, 0.68, 0.36),
        elevation_meters=(-120.0, 940.0),
        default_azimuth=36.0,
        default_elevation=31.0,
    ),
}


def get_preset(name: str) -> BiomePreset:
    key = name.strip().lower()
    if key not in PRESETS:
        available = ", ".join(PRESETS.keys())
        raise ValueError(f"Unknown preset '{name}'. Available presets: {available}")
    return PRESETS[key]


def list_presets() -> list[BiomePreset]:
    return list(PRESETS.values())
