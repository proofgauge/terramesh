# Blender only, actual measured GLB import. No textures, no extra terrain.
import os,sys,time,json,hashlib,math
from pathlib import Path
import bpy
import numpy as np
from mathutils import Vector
root=Path(sys.argv[sys.argv.index('--')+1]); start=time.monotonic()
def require(x,m):
 if not bool(x):raise RuntimeError(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
meta=json.loads((root/'provenance.json').read_text());require(sha(root/'measured.glb')==meta['glb_sha256'],'GLB hash')
with np.load(root/'geometry.npz',allow_pickle=False) as d: W=d['V_world']; F=d['F']
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=str(root/'measured.glb'))
objects=[o for o in bpy.context.scene.objects if o.type=='MESH'];require(len(objects)==1,'one actual imported mesh')
o=objects[0];m=o.data; require(len(m.vertices)==len(W),'actual imported vertices')
v=np.empty(len(m.vertices)*3,dtype=np.float32);m.vertices.foreach_get('co',v);v=v.reshape(-1,3)
mat=np.array(o.matrix_world,dtype=np.float64);world=v.astype(np.float64)@mat[:3,:3].T+mat[:3,3]
# If importer preserves ordering (expected), exact correspondence. Otherwise compare lexicographically and remap faces.
if np.max(np.abs(world-W))<=.001:
 remap=np.arange(len(W)); error=float(np.max(np.abs(world-W)))
else:
 i=np.lexsort((world[:,2],world[:,1],world[:,0]));j=np.lexsort((W[:,2],W[:,1],W[:,0]));error=float(np.max(np.abs(world[i]-W[j])));require(error<=.001,'actual world geometry')
 remap=np.empty(len(W),dtype=np.int64);remap[i]=j
m.calc_loop_triangles();require(len(m.loop_triangles)==len(F),'actual triangles')
fi=np.empty(len(F)*3,dtype=np.int32);m.loop_triangles.foreach_get('vertices',fi); fi=remap[fi.reshape(-1,3)]
a=np.sort(fi,axis=1);b=np.sort(F.astype(np.int64),axis=1)
if not np.array_equal(a,b):
 a=a[np.lexsort((a[:,2],a[:,1],a[:,0]))];b=b[np.lexsort((b[:,2],b[:,1],b[:,0]))];require(np.array_equal(a,b),'actual imported F identity')
require(np.max(np.abs(world[:,2]-W[:,2]))<=.001 if np.array_equal(remap,np.arange(len(W))) else error<=.001,'height storage check')
s=bpy.context.scene;s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=8;s.cycles.use_denoising=False;s.render.threads_mode='FIXED';s.render.threads=2
s.render.resolution_x=640;s.render.resolution_y=426;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG'
s.view_settings.view_transform='AgX'
s.world=bpy.data.worlds.new('Neutral ambient sky');s.world.use_nodes=True;s.world.node_tree.nodes.get('Background').inputs['Color'].default_value=(.8,.84,.9,1.);s.world.node_tree.nodes.get('Background').inputs['Strength'].default_value=.35
light=bpy.data.lights.new('Daylight','SUN');light.energy=2.8;light.angle=math.radians(3)
lo=bpy.data.objects.new('Daylight',light);s.collection.objects.link(lo);lo.rotation_euler=Vector((.5,.4,-.75)).to_track_quat('-Z','Y').to_euler()
zmin,zmax=meta['vertical_minmax_m']; rect=meta['safe_rectangle_m'];target=Vector((0.,0.,(zmin+zmax)/2))
cams={'west':(-5000.,0.),'southwest':(-5000./math.sqrt(2),-5000./math.sqrt(2))}
rows=[]
# Validate both fixed cameras/frusta before any render; no visual selection.
for name,xy in cams.items():
 camdata=bpy.data.cameras.new(name);cam=bpy.data.objects.new(name,camdata);s.collection.objects.link(cam);cam.location=(*xy,zmax+2600.)
 cam.rotation_euler=(target-cam.location).to_track_quat('-Z','Y').to_euler()
 camdata.sensor_fit='HORIZONTAL';camdata.lens_unit='FOV';camdata.angle=math.radians(35);camdata.clip_start=1.;camdata.clip_end=50000.
 bpy.context.view_layer.update()
 def margin(p):return min(p[0]-rect[0],rect[2]-p[0],p[1]-rect[1],rect[3]-p[1])
 require(cam.location.z>zmax and margin(cam.location)>=100.,'eye above surface in safe halo')
 hit=[]
 for corner in camdata.view_frame(scene=s):
  ray=cam.matrix_world.to_quaternion()@corner;require(ray.z<0.,'downward corner')
  t=(zmin-cam.location.z)/ray.z;require(t>0.,'positive near-plane intersection')
  q=cam.location+t*ray;require(margin(q)>=100.,'fixed camera full frustum inside actual terrain halo')
  hit.append([float(q.x),float(q.y),float(q.z),float(margin(q))])
 rows.append(dict(name=name,eye=list(cam.location),target=list(target),actual_fov_deg=math.degrees(camdata.angle),ground_plane=zmin,corner_intersections=hit,eye_margin_m=float(margin(cam.location))))
def save(p,v):
 with open(p,'x') as f:json.dump(v,f,indent=2,allow_nan=False)
save(root/'camera-evidence-continuation.json',dict(actual_import_vertices=len(W),actual_import_faces=len(F),world_position_max_abs_error_m=error,actual_F_topology_exact=True,all_frustum_rays_covered=True,safe_rectangle_m=rect,cameras=rows))
for r in rows:
 s.camera=bpy.data.objects[r['name']];s.render.filepath=str(root/(r['name']+'.png'))
 t=time.monotonic();bpy.ops.render.render(write_still=True);r['render_s']=time.monotonic()-t;r['sha256']=sha(root/(r['name']+'.png'))
save(root/'render-evidence.json',dict(cameras=rows,material='neutral PBR only',samples=8,denoise=False,cpu_threads=2,total_s=time.monotonic()-start))
