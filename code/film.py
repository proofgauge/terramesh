"""Apply the Blender scene view transform to the denoised linear frames."""

import sys
from pathlib import Path

import bpy


def encode(folder, out, first=1, last=96):
    out.mkdir(exist_ok=True, parents=True)
    scene = bpy.context.scene
    scene.view_settings.view_transform = "AgX"
    scene.view_settings.look = "AgX - Medium High Contrast"
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_depth = "8"
    scene.render.image_settings.color_mode = "RGB"
    scene.render.use_stamp = False
    scene.render.image_settings.compression = 12
    for k in range(first, last + 1):
        name = f"{k:04d}"
        frame = bpy.data.images.load(str((folder / (name + ".exr")).resolve()))
        frame.save_render(str((out / (name + ".png")).resolve()), scene=scene)
        bpy.data.images.remove(frame)


if __name__ == "__main__":
    folder, out, *cfg = sys.argv[sys.argv.index("--") + 1 :]
    encode(Path(folder), Path(out), *map(int, cfg))
