import bpy,numpy as np,math,time,json,sys,hashlib
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
HERE=Path(__file__).resolve().parent
import os
SRC=Path(os.environ['TERRAMESH_G1_SOURCE']).resolve()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(SRC/'enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
assert sha(SRC/'geometry.npz')=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'
assert not (HERE/'prototype.png').exists()
t0=time.monotonic()
bpy.ops.wm.read_factory_settings(use_empty=True)
s=bpy.context.scene
bpy.ops.import_scene.gltf(filepath=str(SRC/'enu-display.glb'))
[o]=[x for x in s.objects if x.type=='MESH']
g=np.load(SRC/'geometry.npz')
V=g['V_world'];F=g['F'];ng=g['N_glb'];N=np.column_stack((ng[:,0],-ng[:,2],ng[:,1])).astype(np.float32)
assert len(o.data.vertices)==len(V) and len(o.data.polygons)==len(F)
coords=np.empty(V.size,np.float32);o.data.vertices.foreach_get('co',coords)
assert np.array_equal(coords.reshape(-1,3),V)
a=o.data.attributes.new(name='source_normal_world',type='FLOAT_VECTOR',domain='POINT');a.data.foreach_set('vector',N.ravel())
mat=bpy.data.materials.new('Authored arid chalk/marl soil and rock grains');mat.use_nodes=True
nd=mat.node_tree.nodes;ln=mat.node_tree.links;nd.clear()
def node(kind,name):
 n=nd.new(kind);n.label=name;return n
def link(x,y):ln.new(x,y)
def mapr(x,fl,fh,tl,th,name,interp='SMOOTHSTEP'):
 n=node('ShaderNodeMapRange',name);n.clamp=True;n.interpolation_type=interp
 for k,v in [('From Min',fl),('From Max',fh),('To Min',tl),('To Max',th)]:n.inputs[k].default_value=v
 link(x,n.inputs['Value']);return n.outputs['Result']
def mix(f,c0,c1,name):
 n=node('ShaderNodeMixRGB',name);n.blend_type='MIX'
 if hasattr(f,'node'):link(f,n.inputs[0])
 else:n.inputs[0].default_value=f
 for c,i in ((c0,1),(c1,2)):
  if hasattr(c,'node'):link(c,n.inputs[i])
  else:n.inputs[i].default_value=(*c,1) if len(c)==3 else c
 return n.outputs[0]
def noise(vec,scale,detail,rough,label):
 n=node('ShaderNodeTexNoise',label);n.noise_dimensions='3D';n.inputs['Scale'].default_value=scale;n.inputs['Detail'].default_value=detail;n.inputs['Roughness'].default_value=rough
 link(vec,n.inputs['Vector']);return n.outputs['Fac']
def mathn(op,x,y,name):
 n=node('ShaderNodeMath',name);n.operation=op
 for v,i in ((x,0),(y,1)):
  if hasattr(v,'node'):link(v,n.inputs[i])
  else:n.inputs[i].default_value=v
 return n.outputs[0]
geom=node('ShaderNodeNewGeometry','world position');pos=geom.outputs['Position']
attr=node('ShaderNodeAttribute','untouched source normal');attr.attribute_name=a.name;attr.attribute_type='GEOMETRY'
norm=node('ShaderNodeVectorMath','unit source normal');norm.operation='NORMALIZE';link(attr.outputs['Vector'],norm.inputs[0]);normal=norm.outputs['Vector']
sep=node('ShaderNodeSeparateXYZ','source slope');link(normal,sep.inputs[0])
macro=noise(pos,.025,3,.62,'patch-scale 40m variation')
medium=noise(pos,.26,2.5,.63,'rock relief ~4m')
fine=noise(pos,2.7,2,.68,'gravel grain ~.37m')
stretch=node('ShaderNodeVectorMath','aperiodic low-angle rock band texture');stretch.operation='MULTIPLY';stretch.inputs[1].default_value=(.024,.024,.17);link(pos,stretch.inputs[0])
strata=noise(stretch.outputs[0],1.,2.4,.7,'variable marl/chalk exposures (illustrative)')
soil=mix(mapr(macro,.22,.78,0,1,'soil patch factor'),(.18,.112,.065),(.39,.285,.176),'pale ochre soil')
rock=mix(mapr(strata,.24,.76,0,1,'weathered rock factor'),(.21,.155,.103),(.53,.455,.345),'warm chalk / marl contrast')
slope=mapr(sep.outputs['Z'],.78,.98,1.,0.,'steeper slopes expose rock')
roughmix=mix(slope,soil,rock,'slope-conditioned ground')
col=mix(mapr(medium,.15,.85,.04,.29,'rock patches at metres'),roughmix,(.16,.11,.068),'subtle granular value contrast')
bs=node('ShaderNodeBsdfPrincipled','matte rock and soil')
link(col,bs.inputs['Base Color']);link(mapr(fine,.1,.9,.76,.98,'roughness detail'),bs.inputs['Roughness'])
bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.47
camera_data=node('ShaderNodeCameraData','distance for bump antialias fade');dist=camera_data.outputs['View Distance']
b1=node('ShaderNodeBump','meter-scale rock surface relief (shader only)');link(normal,b1.inputs['Normal']);link(medium,b1.inputs['Height']);b1.inputs['Distance'].default_value=.24;link(mapr(dist,100.,2500.,.65,0.,'far coarse bump fade'),b1.inputs['Strength'])
b2=node('ShaderNodeBump','small gravel relief (shader only)');link(b1.outputs['Normal'],b2.inputs['Normal']);link(fine,b2.inputs['Height']);b2.inputs['Distance'].default_value=.065;link(mapr(dist,25.,600.,.55,0.,'far fine bump fade'),b2.inputs['Strength'])
link(b2.outputs['Normal'],bs.inputs['Normal'])
out=node('ShaderNodeOutputMaterial','surface');link(bs.outputs['BSDF'],out.inputs['Surface']);o.data.materials.clear();o.data.materials.append(mat)
# New low scene from same terrain. A single actual ground ray to set altitude.
deps=bpy.context.evaluated_depsgraph_get();bvh=BVHTree.FromObject(o,deps)
xy=(9500.,-3500.);hit=bvh.ray_cast((xy[0],xy[1],10000),(0,0,-1),20000)[0];assert hit is not None
eye=Vector((xy[0],xy[1],hit.z+25.));az=math.radians(0);el=math.radians(-5)
dir=Vector((math.sin(az)*math.cos(el),math.cos(az)*math.cos(el),math.sin(el)))
camera=bpy.data.cameras.new('WNW low');cam=bpy.data.objects.new('WNW low',camera);s.collection.objects.link(cam);cam.location=eye;cam.rotation_euler=dir.to_track_quat('-Z','Y').to_euler();camera.type='PERSP';camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.
camera.lens=18/math.tan(math.radians(55)/2);camera.clip_start=.5;camera.clip_end=100000;s.camera=cam
s.world=bpy.data.worlds.new('Natural low afternoon sky');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear()
sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(27);sky.sun_rotation=math.radians(105)
bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
# Authored foreground stone clusters: separate meshes, not altered DEM.
# Original site-specific stone dimensions are not inferred; 0.5–1m visible rocks are illustrative.
import bmesh
rng=np.random.default_rng(20261225)
rockmat=bpy.data.materials.new('Authored chalk/chert stones');rockmat.use_nodes=True
rn=rockmat.node_tree.nodes;rl=rockmat.node_tree.links;rp=rn.get('Principled BSDF')
rp.inputs['Roughness'].default_value=.88;rp.inputs['Metallic'].default_value=0
tex=rn.new('ShaderNodeTexNoise');tex.inputs['Scale'].default_value=5.;tex.inputs['Detail'].default_value=3.;tex.inputs['Roughness'].default_value=.72
geo=rn.new('ShaderNodeNewGeometry');rl.new(geo.outputs['Position'],tex.inputs['Vector'])
ramp=rn.new('ShaderNodeValToRGB');ramp.color_ramp.elements[0].position=.18;ramp.color_ramp.elements[0].color=(.18,.12,.075,1);ramp.color_ramp.elements[1].position=.8;ramp.color_ramp.elements[1].color=(.48,.40,.28,1)
rl.new(tex.outputs['Fac'],ramp.inputs['Fac']);rl.new(ramp.outputs['Color'],rp.inputs['Base Color'])
bump=rn.new('ShaderNodeBump');bump.inputs['Strength'].default_value=.38;bump.inputs['Distance'].default_value=.025;rl.new(tex.outputs['Fac'],bump.inputs['Height']);rl.new(bump.outputs['Normal'],rp.inputs['Normal'])
templates=[]
for j in range(9):
 bm=bmesh.new()
 vs=[]
 # irregular convex points on ellipsoid, deliberately different template angular shapes
 for i in range(34):
  z=float(rng.uniform(-1,1));ang=float(rng.uniform(0,2*math.pi));r=math.sqrt(1-z*z);s0=float(rng.uniform(.76,1.12))
  vs.append(bm.verts.new((r*math.cos(ang)*s0*.5,r*math.sin(ang)*s0*.42,z*s0*.31)))
 hull=bmesh.ops.convex_hull(bm,input=vs,use_existing_faces=False)
 remove=[v for v in hull.get('geom_unused',[])+hull.get('geom_interior',[]) if isinstance(v,bmesh.types.BMVert) and v.is_valid]
 if remove:bmesh.ops.delete(bm,geom=list(set(remove)),context='VERTS')
 bmesh.ops.recalc_face_normals(bm,faces=list(bm.faces))
 # narrow bevel rounds in-between chips while retaining planar rock faces
 try:bmesh.ops.bevel(bm,geom=list(bm.edges),offset=.018,offset_type='OFFSET',segments=2,affect='EDGES',clamp_overlap=True)
 except (RuntimeError,TypeError):pass
 me=bpy.data.meshes.new(f'hand-shaped-rock-{j}');bm.to_mesh(me);bm.free();me.materials.append(rockmat);templates.append(me)
# Scatter along visible foreground ray footprint. Raycast each support point; minimum spacing avoids clumps intersecting.
rockcount=0;placed=[]
right=Vector((dir.y,-dir.x,0));forward=Vector((dir.x,dir.y,0)).normalized()
for rr in np.linspace(43,140,13):
 for kk in range(9):
  t=float(rr+rng.uniform(-3,3));side=float((kk-4)*(t*.09)+rng.uniform(-2,2))
  p0=Vector((eye.x,eye.y,0))+t*forward+side*right
  p,nm,ii,ds=bvh.ray_cast((p0.x,p0.y,10000),(0,0,-1),20000)
  if p is None or nm.z<.5:continue
  size=float(rng.uniform(.48,1.13))
  if any((p0.x-a0)**2+(p0.y-b0)**2<1.5**2 for a0,b0 in placed):continue
  placed.append((p0.x,p0.y))
  ob=bpy.data.objects.new(f'foreground rock {rockcount:03d}',templates[rockcount%len(templates)]);s.collection.objects.link(ob)
  # center low: bottom buried into actual terrain, no floating at support point
  ob.location=p+Vector((0,0,.13*size));ob.rotation_euler=(float(rng.uniform(-.16,.16)),float(rng.uniform(-.16,.16)),float(rng.uniform(0,2*math.pi)))
  ob.scale=(size,float(size*rng.uniform(.83,1.15)),float(size*rng.uniform(.86,1.16)));rockcount+=1
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=8;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225
s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=320;s.render.resolution_y=180;s.render.resolution_percentage=100
s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8
s.render.filepath=str(HERE/'prototype.png')
with (HERE/'scene-receipt.json').open('x') as f:json.dump({'source_GLb_SHA':sha(SRC/'enu-display.glb'),'geometry_exact':True,'eye_ENU':list(eye),'ground_z':float(hit.z),'camera_az_el_deg':[0,-5],'horizontal_fov_deg':55,'sun_az_alt_deg':[105,27],'exposure':-3.8,'material':'authored slope/rock variation/bump only; not measured geology','foreground_rock_count':rockcount,'rock_scale_m':'authored 0.48–1.13, actual terrain anchored','render_size':[320,180],'samples':8,'CPU_threads':2},f,indent=2)
bpy.ops.render.render(write_still=True)
assert (HERE/'prototype.png').is_file()
with (HERE/'render-result.json').open('x') as f:json.dump({'elapsed_s':time.monotonic()-t0,'png_sha':sha(HERE/'prototype.png'),'source_unchanged':sha(SRC/'enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'},f,indent=2)
