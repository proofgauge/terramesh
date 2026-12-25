# Same measured geometry and same fixed scene; A uniform same mean vs B patch field, no textures.
import sys,time,json,hashlib,math
from pathlib import Path
import bpy
import numpy as np
from mathutils import Vector
root=Path(sys.argv[sys.argv.index('--')+1]); old=root.parent/'terramesh-measured-nasadem-private-20261225'/'actual';t0=time.monotonic()
def req(x,m):
 if not bool(x):raise RuntimeError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def save(name,v):
 with (root/name).open('x') as f:json.dump(v,f,indent=2,allow_nan=False)
meta=json.loads((old/'provenance.json').read_text()); rec=json.loads((root/'FIELD-RECEIPT.json').read_text()); pre=json.loads((root/'field-evidence.json').read_text()); oldcam=json.loads((old/'camera-evidence.json').read_text())
req(pre['status']=='PASS' and sha(root/'field.npz')==rec['field_sha256'] and sha(old/'measured.glb')==rec['source_GLBSHA'] and sha(old/'geometry.npz')==rec['source_geometrySHA'],'preflight/source receipt')
with np.load(old/'geometry.npz',allow_pickle=False) as d: W=d['V_world'];F=d['F']; Ng=d['N_glb']
with np.load(root/'field.npz',allow_pickle=False) as d: B=d['rgb_B']; A=d['rgb_A_uniform']
req(len(W)==len(B) and digest(W)==rec['source_positions_sha'] and digest(F)==rec['source_faces_sha'] and digest(Ng)==rec['source_normals_sha'],'source arrays')
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=str(old/'measured.glb'))
objs=[o for o in bpy.context.scene.objects if o.type=='MESH'];req(len(objs)==1,'one actual object')
o=objs[0];m=o.data;req(len(m.vertices)==len(W),'vertex count')
def geom_read():
 v=np.empty(len(m.vertices)*3,dtype=np.float32);m.vertices.foreach_get('co',v);v=v.reshape(-1,3)
 mat=np.array(o.matrix_world,dtype=np.float64);world=v.astype(np.float64)@mat[:3,:3].T+mat[:3,3]
 m.calc_loop_triangles(); fi=np.empty(len(F)*3,dtype=np.int32);m.loop_triangles.foreach_get('vertices',fi);fi=fi.reshape(-1,3)
 # Prior importer preserved exact original order. Never silently remap material by approximate coordinate.
 req(np.array_equal(world,W) and np.array_equal(np.sort(fi,axis=1),np.sort(F,axis=1)),'geometry exact order/F')
 cn=np.empty(len(m.corner_normals)*3,dtype=np.float32);m.corner_normals.foreach_get('vector',cn)
 return digest(world),digest(fi),digest(cn)
snap=geom_read();req(len(m.materials)==1,'one material')
mat=m.materials[0];req(mat.use_nodes,'original PBR material')
pr=next(n for n in mat.node_tree.nodes if n.type=='BSDF_PRINCIPLED')
rough=float(pr.inputs['Roughness'].default_value);metal=float(pr.inputs['Metallic'].default_value);req(abs(rough-.9)<1e-7 and metal==0.,'original material rough/metal')
attribute=m.color_attributes.new(name='M1_BaseColor',type='FLOAT_COLOR',domain='POINT')
node=mat.node_tree.nodes.new('ShaderNodeVertexColor');node.layer_name='M1_BaseColor';mat.node_tree.links.new(node.outputs['Color'],pr.inputs['Base Color'])
s=bpy.context.scene;s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=8;s.cycles.use_denoising=False;s.render.threads_mode='FIXED';s.render.threads=2
s.render.resolution_x=320;s.render.resolution_y=213;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG'
s.view_settings.view_transform='AgX'
s.world=bpy.data.worlds.new('Neutral ambient sky');s.world.use_nodes=True;s.world.node_tree.nodes.get('Background').inputs['Color'].default_value=(.8,.84,.9,1.);s.world.node_tree.nodes.get('Background').inputs['Strength'].default_value=.35
light=bpy.data.lights.new('Daylight','SUN');light.energy=2.8;light.angle=math.radians(3)
lo=bpy.data.objects.new('Daylight',light);s.collection.objects.link(lo);lo.rotation_euler=Vector((.5,.4,-.75)).to_track_quat('-Z','Y').to_euler()
zmin,zmax=meta['vertical_minmax_m']; rect=meta['safe_rectangle_m'];target=Vector((0.,0.,(zmin+zmax)/2))
cams={'west':(-5000.,0.),'southwest':(-5000./math.sqrt(2),-5000./math.sqrt(2))}
rows=[]
for name,xy in cams.items():
 camdata=bpy.data.cameras.new(name);cam=bpy.data.objects.new(name,camdata);s.collection.objects.link(cam);cam.location=(*xy,zmax+2600.)
 cam.rotation_euler=(target-cam.location).to_track_quat('-Z','Y').to_euler()
 camdata.sensor_fit='HORIZONTAL';camdata.lens_unit='FOV';camdata.angle=math.radians(35);camdata.clip_start=1.;camdata.clip_end=50000.
 bpy.context.view_layer.update()
 def margin(p):return min(p[0]-rect[0],rect[2]-p[0],p[1]-rect[1],rect[3]-p[1])
 req(cam.location.z>zmax and margin(cam.location)>=100.,'eye coverage')
 hit=[]
 for corner in camdata.view_frame(scene=s):
  ray=cam.matrix_world.to_quaternion()@corner;req(ray.z<0.,'downward corner')
  k=(zmin-cam.location.z)/ray.z;q=cam.location+k*ray
  req(k>0. and margin(q)>=100.,'frustum coverage')
  hit.append([float(q.x),float(q.y),float(q.z),float(margin(q))])
 r=dict(name=name,eye=list(cam.location),target=list(target),actual_fov_deg=math.degrees(camdata.angle),ground_plane=zmin,corner_intersections=hit,eye_margin_m=float(margin(cam.location)))
 prior=next(x for x in oldcam['cameras'] if x['name']==name)
 req(r==prior,'fixed camera actual same (aspect preserved)')
 rows.append(r)
save('import-receipt.json',dict(source_geometry_exact=True,actual_mesh_hashes=list(snap),roughness=rough,metal=metal,cameras=rows,lights=dict(sunEnergy=light.energy,sunAngle=light.angle,sunRotation=list(lo.rotation_euler),world=.35),resolution=[320,213],source_camera_exact=True))
colors={'A_uniform':np.broadcast_to(A,(len(W),3)),'B_distribution':B}
result=[]
for tag,c in colors.items():
 rgba=np.ones((len(W),4),dtype='<f4');rgba[:,:3]=c
 attribute.data.foreach_set('color',rgba.ravel());m.update()
 got=np.empty(rgba.size,dtype=np.float32);attribute.data.foreach_get('color',got)
 req(np.array_equal(got.reshape(-1,4),rgba),'linear vertex color exact readback')
 req(geom_read()==snap,'geometry/normals unchanged across material A/B')
 for row in rows:
  s.camera=bpy.data.objects[row['name']];s.render.filepath=str(root/(tag+'_'+row['name']+'.png'))
  t=time.monotonic();bpy.ops.render.render(write_still=True)
  p=root/(tag+'_'+row['name']+'.png')
  result.append(dict(arm=tag,view=row['name'],sha256=sha(p),render_s=time.monotonic()-t,linear_color_sha256=digest(rgba),exact_geometry=True))
save('render-evidence.json',dict(images=result,exact_cameras=True,exact_geometry_and_corner_normals=True,roughness=rough,cpu_threads=2,samples=8,denoise=False,total_s=time.monotonic()-t0))
