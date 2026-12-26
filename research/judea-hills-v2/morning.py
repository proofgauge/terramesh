"""Blender 4.3 / Cycles. One eye-level still, no photographic textures."""

import sys
from math import radians
from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector

bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene


class Shader:
    def __init__(self, owner):
        owner.use_nodes = True
        self.tree = owner.node_tree
        self.tree.nodes.clear()

    def node(self, kind, **kwargs):
        n = self.tree.nodes.new("ShaderNode" + kind)
        for name, value in kwargs.items():
            setattr(n, name, value)
        return n

    def feed(self, value, target):
        if isinstance(value, bpy.types.NodeSocket):
            self.tree.links.new(value, target)
        else:
            target.default_value = value

    def calc(self, op, a, b):
        n = self.node("Math", operation=op)
        self.feed(a, n.inputs[0])
        self.feed(b, n.inputs[1])
        return n.outputs[0]

    def product(self, a, b):
        return self.calc("MULTIPLY", a, b)

    def add(self, a, b):
        return self.calc("ADD", a, b)

    def vector(self, op, a, b):
        n = self.node("VectorMath", operation=op)
        self.feed(a, n.inputs[0])
        self.feed(b, n.inputs[1])
        return n.outputs[0]

    def scale(self, a, b):
        return self.vector("MULTIPLY", a, b)

    def mix(self, t, a, b, shader=False):
        n = self.node("MixShader" if shader else "MixRGB")
        for i, v in enumerate((t, a, b)):
            self.feed(v, n.inputs[i])
        return n.outputs[0]

    def noise(self, pos, scale, octaves, roughness=0.6, distortion=0.0):
        n = self.node("TexNoise")
        self.feed(pos, n.inputs["Vector"])
        for k, v in {
            "Scale": scale,
            "Detail": octaves,
            "Roughness": roughness,
            "Distortion": distortion,
        }.items():
            n.inputs[k].default_value = v
        return n.outputs["Fac"]

    def interval(self, x, start, end, low=0.0, high=1.0):
        m = self.node("MapRange", clamp=True, interpolation_type="SMOOTHSTEP")
        for i, v in enumerate((x, start, end, low, high)):
            self.feed(v, m.inputs[i])
        return m.outputs[0]

    def bump(self, h, distance, intensity, normal=None):
        n = self.node("Bump")
        self.feed(h, n.inputs["Height"])
        self.feed(distance, n.inputs["Distance"])
        self.feed(intensity, n.inputs["Strength"])
        if normal is not None:
            self.feed(normal, n.inputs["Normal"])
        return n.outputs["Normal"]


def daylight(noon=False):
    world = bpy.data.worlds.new("Morning air")
    scene.world = world
    s = Shader(world)
    ray = s.node("TexCoord").outputs["Generated"]
    axes = s.node("SeparateXYZ")
    s.feed(ray, axes.inputs[0])
    x, _, z = axes.outputs
    # Pale dust veil below a clear sky. The high streaks only modulate the sky.
    horizon = s.mix(s.interval(x, -0.58, 0.6), (2.88, 2.16, 1.48, 1), (1.62, 1.58, 1.48, 1))
    sky = s.mix(s.interval(z, 0.04, 0.322), horizon, (0.165, 0.555, 1.08, 1))
    thread = s.noise(s.scale(ray, (4, 7, 32)), 3, 5, 0.61, 0.32)
    filaments = s.interval(thread, 0.535, 0.71, 0, 0.12)
    sky = s.mix(filaments, sky, (2.65, 2.34, 2.08, 1))
    if noon:
        sky = s.mix(s.interval(z, 0.02, 0.34), (1.64, 1.96, 2.25, 1), (0.186, 0.568, 1.22, 1))
    visible = s.node("LightPath").outputs["Is Camera Ray"]
    fill = (0.38, 0.496, 0.66, 1) if noon else (0.242, 0.349, 0.52, 1)
    color = s.mix(visible, fill, sky)
    bg = s.node("Background")
    s.feed(color, bg.inputs["Color"])
    s.feed(bg.outputs[0], s.node("OutputWorld").inputs["Surface"])
    world.cycles.sampling_method = "NONE"
    sun = bpy.data.lights.new("Low raking sunlight", type="SUN")
    sun.energy, sun.angle = 10.4, radians(0.76)
    sun.color = (1.0, 0.725, 0.455)
    light = bpy.data.objects.new(sun.name, sun)
    light.rotation_euler = Vector((-0.88, -0.285, 0.427)).to_track_quat("Z", "Y").to_euler()
    if noon:
        sun.energy, sun.angle = 7.6, radians(0.53)
        sun.color = (1.0, 0.946, 0.865)
        light.rotation_euler = Vector((0.24, -0.21, 0.948)).to_track_quat("Z", "Y").to_euler()
    scene.collection.objects.link(light)


def colluvium(s, p, rough=False):
    """Subpixel grit is another mineral fraction; no directional noise on soil."""
    gravel = s.node("Attribute", attribute_name="Gravel").outputs["Fac"]
    gravel = s.add(gravel, s.product(s.add(s.noise(p, 0.86, 3), -0.50), 1.94))
    loam = s.mix(gravel, (0.514, 0.368, 0.216, 1), (0.185, 0.134, 0.091, 1))
    chips = s.node("TexVoronoi", feature="F1", voronoi_dimensions="3D", distance="CHEBYCHEV")
    s.feed(p, chips.inputs["Vector"])
    chips.inputs["Scale"].default_value = 4.6
    stone = s.interval(chips.outputs["Distance"], 0.16, 0.405, 1, 0)
    shade = s.node("RGBToBW")
    s.feed(chips.outputs["Color"], shade.inputs["Color"])
    color = s.mix(
        s.interval(shade.outputs[0], 0.22, 0.78), (0.063, 0.05, 0.044, 1), (0.64, 0.528, 0.386, 1)
    )
    tint = s.mix(s.product(stone, s.add(0.5, gravel)), loam, color)
    grit = s.noise(p, 4.4, 2.2)
    relief = s.add(stone, grit)
    if rough:
        flakes = s.noise(p, 6.8, 2.8, 0.72)
        tint = s.scale(tint, s.interval(flakes, 0.36, 0.624, 0.47, 1.57))
        relief = s.add(relief, s.product(flakes, 1.75))
    return tint, s.bump(relief, 0.105, 0.94)


def surface(kind, bank=False, cliffs=False, rough=False):
    mat = bpy.data.materials.new(kind)
    # The haze is only visible to the camera. Its triangles emit no light.
    mat.cycles.emission_sampling = "NONE"
    s = Shader(mat)
    geo = s.node("NewGeometry")
    p = geo.outputs["Position"]
    tint = s.node("Attribute", attribute_name="Albedo").outputs["Color"]
    base = tint
    distance = s.node("CameraData").outputs["View Distance"]
    diffuse = s.node("BsdfDiffuse")
    if kind == "Fragments":
        grain = s.noise(p, 7, 3)
        tint = s.scale(tint, s.interval(grain, 0.24, 0.75, 0.73, 1.22))
        s.feed(s.bump(grain, 0.022, 0.64), diffuse.inputs["Normal"])
    elif kind != "Straw":
        hard = (
            s.node("Attribute", attribute_name="Outcrop").outputs["Fac"] if kind == "Slope" else 1.0
        )
        # A metre-scale weathered rind, finer lamination, chert and joint lines.
        near = s.interval(distance, 12, 68, 1, 0)
        large = s.noise(p, 1.22, 4, 0.63)
        bedding = s.scale(p, (0.52, 0.68, 3.9))
        rock = s.noise(bedding, 1.36 if kind == "Slope" else 5.8, 4, 0.6, 0.24)
        grain = s.noise(p, 24, 4.5, 0.66, 0.14)
        detail = s.noise(p, 130, 2, 0.59)
        tint = s.scale(tint, s.interval(large, 0.24, 0.75, 0.66, 1.24))
        tint = s.scale(tint, s.interval(rock, 0.27, 0.72, 0.74, 1.27))
        # Irregular fissures interrupted by less eroded patches.
        joints = s.node("TexVoronoi", feature="DISTANCE_TO_EDGE", voronoi_dimensions="3D")
        uneven = s.vector("ADD", p, s.scale(large, (0.22, 0.35, 0.16)))
        s.feed(uneven, joints.inputs["Vector"])
        joints.inputs["Scale"].default_value = 0.54 if kind == "Slope" else 3.75
        joint = s.interval(joints.outputs["Distance"], 0.003, 0.039, 1, 0)
        crack = s.product(s.product(joint, hard), s.interval(rock, 0.30, 0.64))
        tint = s.scale(tint, s.add(1.0, s.product(crack, -0.56)))
        tint = s.scale(tint, s.mix(near, (1, 1, 1, 1), s.interval(grain, 0.305, 0.686, 0.55, 1.44)))
        tint = s.scale(tint, s.mix(near, (1, 1, 1, 1), s.interval(detail, 0.29, 0.71, 0.69, 1.23)))
        # Use world-space detail without baking triangular facets into the strata.
        relief = s.add(large, s.product(s.add(rock, s.product(crack, -0.47)), 0.34))
        middle = s.bump(relief, 0.123 if kind == "Slope" else 0.035, 0.62)
        fine = s.add(grain, s.product(detail, 0.245))
        n = s.bump(fine, 0.0075, s.product(0.77, near), middle)
        if bank:
            weight = s.node("Attribute", attribute_name="Cover").outputs["Fac"]
            soil, grit = colluvium(s, p, rough)
            tint = s.mix(weight, tint, soil)
            n = s.mix(weight, n, grit)
        if cliffs:
            mask = s.node("Attribute", attribute_name="Wall").outputs["Fac"]
            calcite = s.noise(p, 3.4, 3.2)
            mineral = s.scale(base, s.interval(calcite, 0.29, 0.69, 0.76, 1.18))
            tint = s.mix(mask, tint, mineral)
            n = s.mix(mask, n, s.bump(calcite, 0.041, 0.70))
        s.feed(n, diffuse.inputs["Normal"])
        diffuse.inputs["Roughness"].default_value = 0.37
    s.feed(tint, diffuse.inputs["Color"])
    # Apply atmospheric extinction once along the primary ray. Keep sky fill
    # independent of camera distance on all secondary rays.
    extinction = s.product(distance, -0.000315)
    haze = s.calc("SUBTRACT", 1, s.calc("POWER", 2.71828183, extinction))
    haze = s.product(haze, s.node("LightPath").outputs["Is Camera Ray"])
    scatter = s.node("Emission")
    scatter.inputs["Color"].default_value = (1.04, 1.025, 1.07, 1.0)
    shaded = s.mix(haze, diffuse.outputs[0], scatter.outputs[0], shader=True)
    s.feed(shaded, s.node("OutputMaterial").inputs["Surface"])
    return mat


def mesh(name, points, faces, tint, material, smooth=True, fields=None):
    data = bpy.data.meshes.new(name)
    block = bpy.data.objects.new(name, data)
    scene.collection.objects.link(block)
    data.vertices.add(len(points))
    data.vertices.foreach_set("co", np.ascontiguousarray(points, np.float32).ravel())
    data.loops.add(faces.size)
    data.loops.foreach_set("vertex_index", np.ascontiguousarray(faces, np.int32).ravel())
    data.polygons.add(len(faces))
    data.polygons.foreach_set("loop_start", np.arange(len(faces), dtype=np.int32) * faces.shape[1])
    data.update(calc_edges=True)
    if smooth:
        data.shade_smooth()
    rgb = data.attributes.new("Albedo", "FLOAT_VECTOR", "POINT")
    rgb.data.foreach_set("vector", np.ascontiguousarray(tint, np.float32).ravel())
    for key, values in (fields or {}).items():
        attr = data.attributes.new(key, "FLOAT", "POINT")
        attr.data.foreach_set("value", values.ravel())
    data.materials.append(material)
    assert len(data.polygons) == len(faces) and data.polygons[0].area > 0
    print(name, len(points), len(faces), flush=True)


def refine(details, pt, quads, color, fields):
    with np.load(details / "cliffs.npz") as cut:
        ids = cut["ids"]

        def merge(original, key):
            joined = np.empty((ids.max() + 1, *original.shape[1:]), np.float32)
            joined[: len(original)] = original
            joined[ids] = cut[key]
            return joined

        faces = np.concatenate([quads[~cut["touched"]], cut["faces"]])
        fields["Wall"] = np.zeros(len(pt), np.float32)
        attrs = {k: merge(v.ravel(), k) for k, v in fields.items()}
        return merge(pt, "pos"), faces, merge(color.reshape(-1, 3), "color"), attrs


def landscape(folder, details=None, cliffs=False, bedrock=None, country=None):
    with np.load((country or folder) / "ground.npz") as f:
        x, y, z = f["x"], f["y"], f["z"]
        pt = np.stack([x, y, z], 2).reshape(-1, 3)
        w = x.shape[1]
        corner = np.arange(x.size, dtype=np.int32).reshape(x.shape)[:-1, :-1].reshape(-1, 1)
        quads = corner + np.array([0, 1, w + 1, w], np.int32)
        fields = {}
        if details:
            with np.load(details / "soil.npz") as soil:
                fields = {"Cover": soil["cover"], "Gravel": soil["gravel"]}
        fields["Outcrop"] = f["rock"]
        color = f["color"]
        if cliffs:
            pt, quads, color, fields = refine(bedrock or details, pt, quads, color, fields)
        mesh(
            "Wadi",
            pt,
            quads,
            color,
            surface("Slope", bool(details), cliffs, bool(country)),
            fields=fields,
        )
    if cliffs and not bedrock:
        with np.load(details / "blocks.npz") as f:
            mesh(
                "Joint blocks",
                f["vertices"],
                f["faces"],
                f["color"],
                surface("Fragments"),
                smooth=False,
            )
    if cliffs:
        with np.load((bedrock or details) / "fallen.npz") as f:
            mesh(
                "Spalls", f["vertices"], f["faces"], f["color"], surface("Fragments"), smooth=False
            )
    stone = surface("Limestone")
    for i in range(5):
        with np.load(folder / f"chips{i}.npz") as f:
            mesh(f"Scree {i}", f["vertices"], f["faces"], f["color"], stone, smooth=i >= 2)
    if country:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from transforms import combine, groups

        mesh(
            "Limestone scree",
            *combine(groups(country / "scree.npz")),
            surface("Fragments"),
            smooth=False,
        )
    elif details:
        with np.load(details / "bank.npz") as f:
            mesh(
                "Exposed seams and gravel",
                f["vertices"],
                f["faces"],
                f["color"],
                surface("Fragments"),
                smooth=False,
            )
    elif (folder / "shards.npz").exists():
        with np.load(folder / "shards.npz") as f:
            mesh("Split limestone", f["vertices"], f["faces"], f["color"], stone, smooth=False)
    with np.load(folder / "brush.npz") as f:
        mesh("Stubble", f["vertices"], f["faces"], f["color"], surface("Straw"), smooth=False)


def camera_setup():
    camera = bpy.data.cameras.new("28mm")
    camera.lens, camera.sensor_width = 28.0, 36.0
    camera.clip_start, camera.clip_end = 0.08, 15000.0
    obj = bpy.data.objects.new("Eye at 1.70 m", camera)
    obj.location = (0.0, 0.0, 1.7)
    obj.rotation_euler = (radians(85), 0.0, 0.0)
    scene.collection.objects.link(obj)
    scene.camera = obj
    scene.unit_settings.system = "METRIC"
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = 48
    scene.cycles.use_adaptive_sampling = True
    scene.cycles.adaptive_min_samples = 12
    scene.cycles.adaptive_threshold = 0.036
    scene.cycles.use_denoising = False
    scene.cycles.max_bounces = 1
    scene.cycles.diffuse_bounces = 1
    scene.cycles.seed = 42
    scene.cycles.use_auto_tile = False
    scene.render.threads_mode = "FIXED"
    scene.render.threads = 4
    scene.view_settings.view_transform = "AgX"
    scene.view_settings.look = "AgX - Medium High Contrast"
    scene.render.resolution_x = 1280
    scene.render.resolution_y = 720
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGB"
    scene.render.use_stamp = False


def still(frame):
    scene.render.filepath = str(frame)
    if frame.exists():
        raise FileExistsError(frame)
    bpy.ops.render.render(write_still=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("details", type=Path, nargs="?")
    parser.add_argument("--cliffs", action="store_true")
    parser.add_argument("--noon", action="store_true")
    parser.add_argument("--bedrock", type=Path)
    parser.add_argument("--country", type=Path)
    args = parser.parse_args(sys.argv[sys.argv.index("--") + 1 :])
    if args.cliffs and not args.details:
        parser.error("--cliffs requires a details directory")
    daylight(args.noon)
    landscape(
        args.source, args.details, args.cliffs or bool(args.bedrock), args.bedrock, args.country
    )
    camera_setup()
    still(args.output.resolve())
