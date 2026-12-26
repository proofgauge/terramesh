"""Render each frame on the static geometry. Keep linear radiance and camera depth."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bpy
from morning import camera_setup, daylight, landscape, scene


def travel(root, first=1, last=96, samples=2):
    root.mkdir(parents=True, exist_ok=True)
    scene.render.use_persistent_data = True
    scene.cycles.use_adaptive_sampling = False
    scene.cycles.samples = samples
    scene.render.fps = 24
    scene.render.image_settings.file_format = "OPEN_EXR_MULTILAYER"
    scene.render.image_settings.color_depth = "32"
    scene.render.image_settings.exr_codec = "ZIPS"
    scene.view_layers[0].use_pass_z = True
    scene.frame_start = 1
    scene.frame_end = 96
    for i in range(first, last + 1):
        path = root / f"{i:04d}.exr"
        scene.frame_set(i)
        scene.camera.location.x = -0.75 + 1.5 * (i - 1) / 95
        scene.cycles.seed = i * 1033
        print(f"Frame {i:02d}  camera x = {scene.camera.location.x:.7f}", flush=True)
        scene.render.filepath = str(path.resolve())
        bpy.ops.render.render(write_still=True)


if __name__ == "__main__":
    base, detail, face, out, *cfg = sys.argv[sys.argv.index("--") + 1 :]
    daylight()
    landscape(Path(base), Path(detail), True, Path(face), Path(detail))
    camera_setup()
    travel(Path(out), *map(int, cfg))
