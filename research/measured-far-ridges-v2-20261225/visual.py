import bpy,numpy as np,math,time,json,sys,hashlib
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
HERE=Path(__file__).resolve().parent
SRC=HERE.parent/'terramesh-measured-geodetic-g1-private-20261225/actual'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(SRC/'enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
assert sha(SRC/'geometry.npz')=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'
large=('--' in sys.argv and sys.argv[sys.argv.index('--')+1:]==['large']);name='final1280.png' if large else 'prototype.png';assert not (HERE/name).exists()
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
loops=np.empty(F.size,np.int32);o.data.loops.foreach_get('vertex_index',loops)
assert np.array_equal(loops.reshape(-1,3),F)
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

# True source-based far-ridge camera scout. Fixed native-region ridge grid, one
# selection by visible depth bands, not a series of beauty renders.
deps=bpy.context.evaluated_depsgraph_get();bvh=BVHTree.FromObject(o,deps)
hf=36.;hor=math.tan(math.radians(hf)/2);ver=hor*9/16
def frame(az,pitch):
 a0,e0=math.radians(az),math.radians(pitch)
 f=Vector((math.sin(a0)*math.cos(e0),math.cos(a0)*math.cos(e0),math.sin(e0)))
 q0=f.to_track_quat('-Z','Y');return f,q0@Vector((1,0,0)),q0@Vector((0,1,0)),q0
def rays(eye,az,pitch):
 f,r,u,q0=frame(az,pitch);z=[];elev=[]
 for yy in np.linspace(-.97,.97,9):
  q1=[];q2=[]
  for xx in np.linspace(-.97,.97,11):
   dr=(f+float(xx)*hor*r+float(yy)*ver*u).normalized();hit,n,ii,ds=bvh.ray_cast(eye,dr,100000)
   q1.append(float(ds) if hit is not None else -1.);q2.append(float(hit.z) if hit is not None else -9999.)
  z.append(q1);elev.append(q2)
 return np.asarray(z),np.asarray(elev)
# V2: four explicitly selected shoulders from actual ENU contours in Ein Gedi
# vicinity. Source has deep eastern ravine cuts in this region. No broad scan.
# Elevation span of actual terrain hits is composition guidance only, not an
# acceptance proof. Far-halo grid cannot resolve narrow true gorge features.
if not large:
 rows=[]
 for x,y,az in [(6600.,-20800.,190.),(5700.,-25050.,190.),(5600.,-24800.,355.),(6300.,-24400.,220.)]:
  ground=bvh.ray_cast((x,y,10000),(0,0,-1),20000)[0]
  assert ground
  h=110.;pitch=-2.;eye=Vector((x,y,ground.z+h))
  z,elev=rays(eye,az,pitch);mask=z>0;q=z[mask];eh=elev[mask]
  if len(q)<30:continue
  cov=float(mask.mean());p10,p25,p50,p75,p90=map(float,np.percentile(q,[10,25,50,75,90]))
  near=float((q<500).mean());altspan=float(np.percentile(eh,90)-np.percentile(eh,10))
  cols=[]
  for i in range(z.shape[1]):
   zz=z[:,i][z[:,i]>0]
   cols.append(float(np.log(zz.max()/zz.min())) if len(zz)>=2 else 0.)
  mid=float(((q>=500)&(q<3500)).mean());far=float((q>=3500).mean())
  score=altspan+48*float(np.median(cols))+90*min(mid,far)-900*near-40*abs(cov-.75)
  if .35<=cov<=.94 and near<=.18 and p90>=2500:
   rows.append({'eye':list(eye),'ground':float(ground.z),'height':h,'az':az,'pitch':pitch,'score':score,'coverage':cov,'near_fraction_below_500':near,'mid_fraction':mid,'far_fraction':far,'actual_visible_height_p90_minus_p10_m':altspan,'depth_percentiles':[p10,p25,p50,p75,p90],'depth_grid':z.tolist()})
 rows.sort(key=lambda x:-x['score'])
 assert rows,'No plausible view of the four contour-derived shoulders'
 # Screen projected actual outer boundary segments. Endpoints and midpoints
 # are observed with actual BVH. Sampled closure diagnostic, not exact proof.
 outer=V[g['outer']].astype(float)
 def edge_screen(row):
  ee=Vector(row['eye']);ff,rr,uu,_=frame(row['az'],row['pitch'])
  xyz=outer-np.array(ee);p=np.column_stack((xyz@np.asarray(rr),xyz@np.asarray(uu),xyz@np.asarray(ff)))
  p2=np.roll(p,-1,axis=0)
  conditions=lambda q:np.column_stack((q[:,2]-.5,100000-q[:,2],q[:,2]*hor-q[:,0],q[:,2]*hor+q[:,0],q[:,2]*ver-q[:,1],q[:,2]*ver+q[:,1]))
  fa,fb=conditions(p),conditions(p2);active=~np.any((fa<0)&(fb<0),axis=1)
  num=0;uncovered=0
  for i in np.where(active)[0]:
   left,right=0.,1.
   for a,b in zip(fa[i],fb[i]):
    if a<0 and b>=0:left=max(left,-a/(b-a))
    elif a>=0 and b<0:right=min(right,-a/(b-a))
   if left>right:continue
   num+=1
   for t in (left,(left+right)*.5,right):
    point=(1-t)*outer[i]+t*outer[(i+1)%len(outer)];dv=Vector(point)-ee;dist=dv.length
    hit,n,idx,ds=bvh.ray_cast(ee,dv.normalized(),dist+.5)
    if hit is None or ds>dist-1.:uncovered+=1
  return {'frustum_outer_segments':num,'uncovered_endpoint_midpoint_samples':uncovered}
 chosen=None
 for row in rows:
  e=edge_screen(row)
  if e['uncovered_endpoint_midpoint_samples']==0:chosen=dict(row,outer_edge_sample_screen=e);break
 assert chosen is not None,'Four fixed shoulders no sampled boundary closure'
 with (HERE/'camera-scout.json').open('x') as f:json.dump({'eligible_count':len(rows),'chosen':chosen,'fixed_views':rows},f,indent=2)
else:
 chosen=json.loads((HERE/'camera-scout.json').read_text())['chosen']
eye=Vector(chosen['eye']);direction,right,up,rot=frame(chosen['az'],chosen['pitch'])
camera=bpy.data.cameras.new('Ein Gedi vicinity transverse wadi view');cam=bpy.data.objects.new('Ein Gedi vicinity transverse wadi view',camera)
s.collection.objects.link(cam);cam.location=eye;cam.rotation_euler=rot.to_euler()
camera.type='PERSP';camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.;camera.lens=18/hor
camera.clip_start=.5;camera.clip_end=100000;s.camera=cam
# The same authored dry palette as V3, with a single low side sun relative to
# fixed viewing heading. No geometry addition, foreground stone or atmosphere.
sun_rot=(chosen['az']+105)%360
s.world=bpy.data.worlds.new('Natural afternoon side sky');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear()
sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(27);sky.sun_rotation=math.radians(sun_rot)
bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=24 if large else 8;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225
s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=1280 if large else 320;s.render.resolution_y=720 if large else 180;s.render.resolution_percentage=100
s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8
s.render.filepath=str(HERE/name)
receipt={'source_GLb_SHA':sha(SRC/'enu-display.glb'),'geometry_exact':True,'face_indices_exact':True,'eye_ENU':list(eye),'ground_z':chosen['ground'],'camera_az_el_deg':[chosen['az'],chosen['pitch']],'horizontal_fov_deg':hf,'sun_rotation_elevation_deg':[sun_rot,27],'exposure':-3.8,'material':'authored slope/rock variation; not measured geology','foreground_rock_count':0,'render_size':[s.render.resolution_x,s.render.resolution_y],'samples':s.cycles.samples,'CPU_threads':2,'scout':chosen,'source_note':'NASADEM circa 2000 and later void-fill, approximately 30m native posting in central patch, coarser native-point-stride8 far halo, source surface/masks and contemporary human features unaudited. ENU display with EGM96 height via verified local grid. No claims ancient.'}
with (HERE/(name+'.scene.json')).open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True)
assert (HERE/name).is_file()
with (HERE/(name+'.result.json')).open('x') as f:json.dump({'elapsed_s':time.monotonic()-t0,'png_sha':sha(HERE/name),'source_unchanged':sha(SRC/'enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'},f,indent=2)
