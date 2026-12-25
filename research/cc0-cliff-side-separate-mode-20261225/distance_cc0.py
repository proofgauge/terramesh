import bpy,numpy as np,math,time,json,sys,hashlib
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
HERE=Path(__file__).resolve().parent
PRIOR=HERE.parent/'terramesh-measured-eingedi-west-extension-private-20261225';SRC=PRIOR/'actual'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(SRC/'west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'
assert sha(SRC/'geometry.npz')=='e08eb6ce37fee6168e53de9aacc16df5a8602cee7a0ddcce03c2c67f5a2627b3'
large=('--' in sys.argv and sys.argv[sys.argv.index('--')+1:]==['large']);name='far1280.png' if large else 'far320.png';assert not (HERE/name).exists()
t0=time.monotonic()
bpy.ops.wm.read_factory_settings(use_empty=True)
s=bpy.context.scene
bpy.ops.import_scene.gltf(filepath=str(SRC/'west-display.glb'))
[o]=[x for x in s.objects if x.type=='MESH']
g=np.load(SRC/'geometry.npz')
V=g['V_world'];F=g['F'];ng=g['N_glb'];N=np.column_stack((ng[:,0],-ng[:,2],ng[:,1])).astype(np.float32)
assert len(o.data.vertices)==len(V) and len(o.data.polygons)==len(F)
coords=np.empty(V.size,np.float32);o.data.vertices.foreach_get('co',coords)
assert np.array_equal(coords.reshape(-1,3),V)
loops=np.empty(F.size,np.int32);o.data.loops.foreach_get('vertex_index',loops)
assert np.array_equal(loops.reshape(-1,3),F)
a=o.data.attributes.new(name='source_normal_world',type='FLOAT_VECTOR',domain='POINT');a.data.foreach_set('vector',N.ravel())
mat=bpy.data.materials.new('Separate CC0 physical-scale exposure surface, original soil preserved');mat.use_nodes=True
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
bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.47
camera_data=node('ShaderNodeCameraData','physical-scale projected texture fade');dist=camera_data.outputs['View Distance']
# Official physical texture width1.8m only; no inflated kilometer-size stratum.
# Box/triplanar sampling; when the whole tile is subpixel we use exact
# area-mean material from the actual 16-bit PNGs instead of false repetition.
asset=json.loads((HERE/'assets/receipt.json').read_text());avg=json.loads((HERE/'source-area-mean.json').read_text())
assert asset['physical_width_m']==1.8 and asset['license']=='CC0-1.0' and avg['diffuse_sha']==asset['files']['Diffuse']['sha256'] and avg['rough_sha']==asset['files']['Rough']['sha256']
texco=node('ShaderNodeVectorMath','1.8m world-space triplanar coordinates');texco.operation='SCALE';texco.inputs['Scale'].default_value=1/1.8;link(pos,texco.inputs[0])
def boximg(key):
 row=asset['files'][key];path=HERE/'assets'/row['filename'];assert sha(path)==row['sha256']
 im=bpy.data.images.load(str(path),check_existing=False);assert tuple(im.size)==(1024,1024);im.colorspace_settings.name=row['color_space']
 tx=node('ShaderNodeTexImage','CC0 mapped '+key);tx.image=im;tx.projection='BOX';tx.projection_blend=.25;tx.interpolation='Linear';tx.extension='REPEAT'
 link(texco.outputs[0],tx.inputs['Vector']);return tx
diff=boximg('Diffuse');roughap=boximg('Rough')
width_px=(1280 if large else 320)*1.8/(2*math.tan(math.radians(42)/2))
tilepx=mathn('DIVIDE',width_px,dist,'one official tile apparent pixel width')
sample_weight=mapr(tilepx,.75,2.5,0.,1.,'smooth actual pixel-footprint transition')
diffuse_cc0=mix(sample_weight,tuple(avg['diffuse_linear_rgb_mean']),diff.outputs['Color'],'true source mean to physical mapped albedo')
meanr=avg['rough_mean'];roughcc0=mix(sample_weight,(meanr,meanr,meanr),roughap.outputs['Color'],'true source mean to mapped rough')
# An illustrative exposed steep-slope mask derived from exact source
# normals, not a map of measured geology. Gentle slopes keep prior shader.
expo=mapr(sep.outputs['Z'],.57,.91,1.,0.,'smooth steep-face exposed rock mask')
orig_rough=mapr(fine,.1,.9,.76,.98,'original soil roughness')
link(mix(expo,col,diffuse_cc0,'prior soil exact for low slope'),bs.inputs['Base Color'])
link(mix(expo,orig_rough,roughcc0,'prior soil roughness on gentle faces'),bs.inputs['Roughness'])
# Tangent-space GL normal is NOT box-projected incorrectly or magnified;
# it is already subpixel in the far shot. Existing source N/bump retained.
b1=node('ShaderNodeBump','meter-scale rock surface relief (shader only)');link(normal,b1.inputs['Normal']);link(medium,b1.inputs['Height']);b1.inputs['Distance'].default_value=.24;link(mapr(dist,100.,2500.,.65,0.,'far coarse bump fade'),b1.inputs['Strength'])
b2=node('ShaderNodeBump','small gravel relief (shader only)');link(b1.outputs['Normal'],b2.inputs['Normal']);link(fine,b2.inputs['Height']);b2.inputs['Distance'].default_value=.065;link(mapr(dist,25.,600.,.55,0.,'far fine bump fade'),b2.inputs['Strength'])
link(b2.outputs['Normal'],bs.inputs['Normal'])
out=node('ShaderNodeOutputMaterial','surface');link(bs.outputs['BSDF'],out.inputs['Surface']);o.data.materials.clear();o.data.materials.append(mat)

# True source-based far-ridge camera scout. Fixed native-region ridge grid, one
# selection by visible depth bands, not a series of beauty renders.
deps=bpy.context.evaluated_depsgraph_get();bvh=BVHTree.FromObject(o,deps)
hf=42.;hor=math.tan(math.radians(hf)/2);ver=hor*9/16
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
# Same already boundary-verified fixed west-native camera.
prev=json.loads((PRIOR/'prototype.png.scene.json').read_text());assert prev['source_GLb_SHA']==sha(SRC/'west-display.glb') and prev['horizontal_fov_deg']==42.
chosen=prev['scout'];assert chosen['outer_edge_sample_screen']['uncovered_endpoint_midpoint_samples']==0
eye=Vector(chosen['eye']);direction,right,up,rot=frame(chosen['az'],chosen['pitch'])
camera=bpy.data.cameras.new('Ein Gedi vicinity transverse wadi view');cam=bpy.data.objects.new('Ein Gedi vicinity transverse wadi view',camera)
s.collection.objects.link(cam);cam.location=eye;cam.rotation_euler=rot.to_euler()
camera.type='PERSP';camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.;camera.lens=18/hor
camera.clip_start=.5;camera.clip_end=100000;s.camera=cam
# The same authored dry palette as V3, with a single low side sun relative to
# fixed viewing heading. No geometry addition, foreground stone or atmosphere.
sun_rot=90. # absolute sky solar rotation held from daylight V1
s.world=bpy.data.worlds.new('Natural afternoon side sky');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear()
sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(55);sky.sun_rotation=math.radians(sun_rot)
bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=32;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225
s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=1280 if large else 320;s.render.resolution_y=720 if large else 180;s.render.resolution_percentage=100
s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8
s.render.filepath=str(HERE/name)
receipt={'source_GLb_SHA':sha(SRC/'west-display.glb'),'geometry_exact':True,'face_indices_exact':True,'eye_ENU':list(eye),'ground_z':chosen['ground'],'camera_az_el_deg':[chosen['az'],chosen['pitch']],'horizontal_fov_deg':hf,'sun_rotation_elevation_deg':[sun_rot,55],'exposure':-3.8,'material':'separate user-approved Poly Haven Cliff Side CC0 albedo/roughness only in smooth source-steep mask; prior gentle soil, no terrain height change; non-local geology','powered_by':'Poly Haven','cc0_source':'https://polyhaven.com/a/cliff_side','physical_width_m':1.8,'diffuse_linear_mean':avg['diffuse_linear_rgb_mean'],'rough_mean':avg['rough_mean'],'texture_projection':'true world box/triplanar 1.8m, smoothly mean-filtered by pixel width .75→2.5; GL tangent normal intentionally unused far','old_source_geometry_exact':True,'foreground_rock_count':0,'render_size':[s.render.resolution_x,s.render.resolution_y],'samples':s.cycles.samples,'CPU_threads':2,'scout':chosen,'lighting_change':'none; exact same west-expanded geometry/fixed camera/daylight sun rotation90/elevation55 and exposure; separate steep-face CC0 material only', 'source_note':'NASADEM circa 2000/later fills, additional Ein Gedi native 1arcsec actual points, remaining original G1 plus west native-point stride8 halo. EGM96 / ECEF/ENU. Contemporary unknown mask/human features. No claim ancient; view also changed from V2, cannot isolate LOD effect.'}
with (HERE/(name+'.scene.json')).open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True)
assert (HERE/name).is_file()
with (HERE/(name+'.result.json')).open('x') as f:json.dump({'elapsed_s':time.monotonic()-t0,'png_sha':sha(HERE/name),'source_unchanged':sha(SRC/'west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'},f,indent=2)
