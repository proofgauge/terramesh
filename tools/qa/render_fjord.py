"""CPU-only matched real Blender imports, original water vs clipped geometry."""
import bpy
from pathlib import Path
from mathutils import Vector
out=Path(__file__).resolve().parent
for mode in ('legacy','clipped'):
 bpy.ops.wm.read_factory_settings(use_empty=True)
 sc=bpy.context.scene
 bpy.ops.import_scene.gltf(filepath=str(out/f'fjord-{mode}.glb'))
 meshes=[o for o in sc.objects if o.type=='MESH']
 assert len(meshes)==1
 points=[o.matrix_world@Vector(c) for o in meshes for c in o.bound_box]
 a=Vector(tuple(min(q[i] for q in points) for i in range(3)))
 b=Vector(tuple(max(q[i] for q in points) for i in range(3)))
 print(mode,len(meshes[0].data.vertices),len(meshes[0].data.polygons),tuple(a),tuple(b),flush=True)
 mid=(a+b)*.5
 bpy.ops.object.camera_add(location=mid+Vector((2.6,-3.7,3.0)))
 cam=bpy.context.object;cam.rotation_euler=(mid-cam.location).to_track_quat('-Z','Y').to_euler();cam.data.lens=45;sc.camera=cam
 bpy.ops.mesh.primitive_plane_add(size=25,location=(0,0,a[2]-.004))
 ground=bpy.context.object;mat=bpy.data.materials.new('Ground');mat.diffuse_color=(.12,.14,.16,1.);ground.data.materials.append(mat)
 def area(loc,energy,sz):
    data=bpy.data.lights.new('Area','AREA');data.energy=energy;data.size=sz
    ob=bpy.data.objects.new('Area',data);sc.collection.objects.link(ob);ob.location=loc;ob.rotation_euler=(mid-ob.location).to_track_quat('-Z','Y').to_euler()
 area((2,-3,6),450,4);area((-4,1,4),120,3)
 sc.world=bpy.data.worlds.new('World');sc.world.use_nodes=True;sc.world.node_tree.nodes['Background'].inputs[0].default_value=(.16,.18,.22,1);sc.world.node_tree.nodes['Background'].inputs[1].default_value=.4
 sc.render.engine='CYCLES';sc.cycles.device='CPU';sc.cycles.samples=12;sc.cycles.use_denoising=False;sc.cycles.seed=19;sc.render.threads_mode='FIXED';sc.render.threads=2
 sc.render.resolution_x=640;sc.render.resolution_y=480;sc.render.resolution_percentage=100
 sc.render.filepath=str(out/f'fjord-{mode}.png');bpy.ops.render.render(write_still=True)
