import bpy,numpy as np,math,time,json,sys,hashlib
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent.parent;WEST=ROOT/'terramesh-measured-eingedi-west-extension-private-20261225';SRC=WEST/'actual'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(SRC/'west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'
assert sha(SRC/'geometry.npz')=='e08eb6ce37fee6168e53de9aacc16df5a8602cee7a0ddcce03c2c67f5a2627b3'
large=True;name='C-normal-rough-crop320.png';assert not (HERE/name).exists();assert sha(WEST/'prototype.png')=='6453182b3c701622cde1c218e0512f4968f080252eb5e37ba0023800210233de';assert sha(WEST/'fixed-camera.json')=='50f4322d8685ef3bbc3f54580a9625150283fdce5044e02b380ff58a627ff430'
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
# Explicit separate modern BOA effective diffuse signal, not calibrated albedo.
assert sha(HERE/'uv.npz')=='deecb206dfd9bd734b7927a09e5bf600c3ef904ae7133c91c9d375c0d7e6e02b'
assert sha(HERE.parent/'crop/actual-crop.npz')=='e3590840a80351a4e9175d38b0b3ddda0d3f2f63d84fa48de801c43fd7749f05'
uv=np.load(HERE/'uv.npz')['uv'];assert uv.shape==(len(V),2) and uv.dtype==np.float32
uv_name='source_utm32636_satellite_crop'
layer=o.data.uv_layers.new(name=uv_name);loopuv=np.ascontiguousarray(uv[F.ravel()])
layer.data.foreach_set('uv',loopuv.ravel());back=np.empty(loopuv.size,np.float32);layer.data.foreach_get('uv',back);assert np.array_equal(back,loopuv.ravel())
crop=np.load(HERE.parent/'crop/actual-crop.npz');rgb=crop['linear_BOA'];m=crop['valid_linear_support'];h,w=m.shape
assert rgb.shape==(h,w,3) and (h,w)==(1246,1168) and np.count_nonzero(m)==1402526 and rgb.dtype==np.float32
# Raster rows are north-to-south; Blender image rows are bottom-up.
y,x=np.indices((h,w),dtype=np.float32)
d=np.minimum.reduce([(x+.5)*10,(w-x-.5)*10,(y+.5)*10,(h-y-.5)*10])
p=np.clip(d/200,0,1);weight=(p*p*(3-2*p)*m).astype(np.float32)
assert np.isfinite(rgb).all() and np.isfinite(weight).all() and weight.min()==0 and weight.max()==1
def image(name,ar):
 im=bpy.data.images.new(name,width=w,height=h,alpha=True,float_buffer=True)
 im.colorspace_settings.name='Non-Color';im.alpha_mode='STRAIGHT'
 pix=np.ascontiguousarray(np.flipud(ar),dtype=np.float32);im.pixels.foreach_set(pix.ravel());im.update()
 test=np.empty(pix.size,np.float32);im.pixels.foreach_get(test);assert np.array_equal(test,pix.ravel())
 return im
rgb_image=image('2020-08-28 Copernicus Sentinel-2 C1 native measured BOA RGB',np.dstack((rgb,np.ones((h,w),np.float32))))
mask_image=image('Explicit valid land and 200m inward support (ours)',np.dstack((weight,weight,weight,np.ones((h,w),np.float32))))
uvn=node('ShaderNodeUVMap','Source native WGS84 → UTM32636');uvn.uv_map=uv_name
tex=node('ShaderNodeTexImage','Measured linear BOA RGB (modern, not albedo)');tex.image=rgb_image;tex.interpolation='Linear';tex.extension='CLIP';link(uvn.outputs['UV'],tex.inputs['Vector'])
gate=node('ShaderNodeTexImage','Valid SCL-safe inside crop only; no wrap');gate.image=mask_image;gate.interpolation='Closest';gate.extension='CLIP';link(uvn.outputs['UV'],gate.inputs['Vector'])
gate_sep=node('ShaderNodeSeparateColor','Explicit mask red component');gate_sep.mode='RGB';link(gate.outputs['Color'],gate_sep.inputs['Color'])
outcol=mix(gate_sep.outputs['Red'],col,tex.outputs['Color'],'Optional modern BOA proxy / exact authored fallback')
link(outcol,bs.inputs['Base Color']);old_rough=mapr(fine,.1,.9,.76,.98,'roughness detail')
bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.47
camera_data=node('ShaderNodeCameraData','distance for bump antialias fade');dist=camera_data.outputs['View Distance']
b1=node('ShaderNodeBump','meter-scale rock surface relief (shader only)');link(normal,b1.inputs['Normal']);link(medium,b1.inputs['Height']);b1.inputs['Distance'].default_value=.24;link(mapr(dist,100.,2500.,.65,0.,'far coarse bump fade'),b1.inputs['Strength'])
b2=node('ShaderNodeBump','small gravel relief (shader only)');link(b1.outputs['Normal'],b2.inputs['Normal']);link(fine,b2.inputs['Height']);b2.inputs['Distance'].default_value=.065;link(mapr(dist,25.,600.,.55,0.,'far fine bump fade'),b2.inputs['Strength'])
# C only: actual CC0 roughness and GL tangent-normal, no diffuse.
rockdir=ROOT/'terramesh-cc0-cliff-side-mode-private-20261225/assets'
npath=rockdir/'cliff_side_nor_gl_1k.png';rpath=rockdir/'cliff_side_rough_1k.png'
assert sha(npath)=='a55291598da38138d516c3701ff67a7ce30d4979930d30d6ab3c5e8667432f7e'
assert sha(rpath)=='4209e3dfe9a5872d2da8c20fe5c8818381ab17def9c62ac674b0756fd149e2e7'
def loadmap(p):
 im=bpy.data.images.load(str(p),check_existing=False);im.colorspace_settings.name='Non-Color';assert tuple(im.size)==(1024,1024)
 ar=np.empty(1024*1024*4,np.float32);im.pixels.foreach_get(ar)
 assert np.isfinite(ar).all()
 return im,ar.reshape(-1,4)
normal_im,nraw=loadmap(npath);rough_im,rraw=loadmap(rpath)
assert np.min(nraw[:,2])>.5 and np.min(rraw[:,0])>=0 and np.max(rraw[:,0])<=1
assert all('cliff_side_diff' not in im.name for im in bpy.data.images)
def vec(vals,label):
 n=node('ShaderNodeCombineXYZ',label)
 for i,v in enumerate(vals):
  if hasattr(v,'node'):link(v,n.inputs[i])
  else:n.inputs[i].default_value=v
 return n.outputs['Vector']
def vec2(op,a,b,label):
 n=node('ShaderNodeVectorMath',label);n.operation=op
 link(a,n.inputs[0]);link(b,n.inputs[1]);return n.outputs['Value'] if op=='DOT_PRODUCT' else n.outputs['Vector']
def scale(a,b,label):
 n=node('ShaderNodeVectorMath',label);n.operation='SCALE';link(a,n.inputs[0])
 if hasattr(b,'node'):link(b,n.inputs['Scale'])
 else:n.inputs['Scale'].default_value=b
 return n.outputs['Vector']
def normv(x,label):
 n=node('ShaderNodeVectorMath',label);n.operation='NORMALIZE';link(x,n.inputs[0]);return n.outputs['Vector']
def imageplane(im,coords,label):
 t=node('ShaderNodeTexImage',label);t.image=im;t.projection='FLAT';t.interpolation='Linear';t.extension='REPEAT';link(coords,t.inputs['Vector'])
 q=node('ShaderNodeSeparateColor',label+' RGB');q.mode='RGB';link(t.outputs['Color'],q.inputs['Color']);return q.outputs
pcoord=node('ShaderNodeSeparateXYZ','Exact ENU metres');link(pos,pcoord.inputs[0])
axes=['X','Y','Z'];aweights=[]
for ax in axes:aweights.append(mathn('POWER',mathn('ABSOLUTE',sep.outputs[ax],0,'abs '+ax),4,'projection weight '+ax))
weight_sum=mathn('ADD',mathn('ADD',aweights[0],aweights[1],'weight xy'),aweights[2],'weight total')
grads=[];roughs=[]
# Right-handed positive principal planes: YZ→+X, ZX→+Y, XY→+Z.
for idx,(ai,ui,vi) in enumerate(((0,1,2),(1,2,0),(2,0,1))):
 ax=axes[ai];ua=axes[ui];va=axes[vi]
 sign=mathn('SUBTRACT',mathn('MULTIPLY',mathn('GREATER_THAN',sep.outputs[ax],0,'side '+ax),2,'side sign2 '+ax),1,'side sign '+ax)
 u=mathn('DIVIDE',mathn('MULTIPLY',pcoord.outputs[ua],sign,'signed U '+ax),1.8,'physical U1.8m '+ax)
 v=mathn('DIVIDE',pcoord.outputs[va],1.8,'physical V1.8m '+ax)
 texuv=vec([u,v,0],ax+' projected UV, actual metres')
 nc=imageplane(normal_im,texuv,ax+' GL normal, noncolor');rr=imageplane(rough_im,texuv,ax+' roughness, noncolor')
 nx=mathn('SUBTRACT',mathn('MULTIPLY',nc['Red'],2,'decode nx2 '+ax),1,'decode nx '+ax)
 ny=mathn('SUBTRACT',mathn('MULTIPLY',nc['Green'],2,'decode ny2 '+ax),1,'decode ny '+ax)
 nz=mathn('SUBTRACT',mathn('MULTIPLY',nc['Blue'],2,'decode nz2 '+ax),1,'decode nz '+ax)
 sx=mathn('MULTIPLY',mathn('DIVIDE',nx,nz,'verified positive z slope U '+ax),sign,'signed normal slope U '+ax)
 sy=mathn('DIVIDE',ny,nz,'verified positive z slope V '+ax)
 v3=[0.,0.,0.];v3[ui]=sx;v3[vi]=sy
 wgt=mathn('DIVIDE',aweights[idx],weight_sum,'normalized weight '+ax)
 grads.append(scale(vec(v3,'world tangent slope '+ax),wgt,'weighted slope '+ax))
 roughs.append(mathn('MULTIPLY',rr['Red'],wgt,'weighted roughness '+ax))
G=vec2('ADD',vec2('ADD',grads[0],grads[1],'gradient XY'),grads[2],'gradient combined')
dot=vec2('DOT_PRODUCT',G,normal,'project onto normal');tangent=vec2('SUBTRACT',G,scale(normal,dot,'normal part'),'actual tangent-plane perturbation')
Ncc=normv(vec2('ADD',normal,tangent,'source N plus projected normal-map perturbation'),'normalized CC0 perturbed direction')
Rcc=mathn('ADD',mathn('ADD',roughs[0],roughs[1],'roughness XY'),roughs[2],'roughness total')
pixels=mathn('DIVIDE',1280/(2*math.tan(math.radians(42)/2))*1.8,dist,'physical projected tile upper bound full1280')
fade=mapr(pixels,.75,2.5,0.,1.,'same physical tile anti-alias distance fade')
f_cc=mathn('MULTIPLY',slope,fade,'existing rock exposure and distance')
f_old=mathn('SUBTRACT',1.,f_cc,'unchanged authored fallback')
rnew=mathn('ADD',mathn('MULTIPLY',old_rough,f_old,'keep B roughness'),mathn('MULTIPLY',Rcc,f_cc,'CC0 roughness only'),'roughness blend')
nnew=normv(vec2('ADD',scale(b2.outputs['Normal'],f_old,'keep B normal'),scale(Ncc,f_cc,'CC0 normal only'),'normal blend'),'normalized material blend')
link(rnew,bs.inputs['Roughness']);link(nnew,bs.inputs['Normal'])
out=node('ShaderNodeOutputMaterial','surface');link(bs.outputs['BSDF'],out.inputs['Surface']);o.data.materials.clear();o.data.materials.append(mat)

# Exact previously rendered fixed native west camera; no camera search.
hf=42.;hor=math.tan(math.radians(hf)/2);ver=hor*9/16
def frame(az,pitch):
 a0,e0=math.radians(az),math.radians(pitch)
 f=Vector((math.sin(a0)*math.cos(e0),math.cos(a0)*math.cos(e0),math.sin(e0)))
 q0=f.to_track_quat('-Z','Y');return f,q0@Vector((1,0,0)),q0@Vector((0,1,0)),q0
chosen=json.loads((WEST/'fixed-camera.json').read_text())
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
s.render.use_border=True;s.render.use_crop_to_border=True;s.render.border_min_x=0.;s.render.border_max_x=320/1280;s.render.border_min_y=0.;s.render.border_max_y=320/720
s.render.filepath=str(HERE/name)
receipt={'source_GLb_SHA':sha(SRC/'west-display.glb'),'geometry_exact':True,'face_indices_exact':True,'eye_ENU':list(eye),'ground_z':chosen['ground'],'camera_az_el_deg':[chosen['az'],chosen['pitch']],'horizontal_fov_deg':hf,'sun_rotation_elevation_deg':[sun_rot,55],'exposure':-3.8,'material':'same authored slope/roughness/bump; base-color only modern measured linear BOA with masked authored fallback','foreground_rock_count':0,'render_size':[s.render.resolution_x,s.render.resolution_y],'samples':s.cycles.samples,'CPU_threads':2,'scout':chosen,'lighting_change':'none; exact west camera/daylight world sun rotation90/elevation55, same exposure and sampling; base-color input only', 'source_note':'NASADEM circa 2000/later fills, additional Ein Gedi native 1arcsec actual points, remaining original G1 plus west native-point stride8 halo. EGM96 / ECEF/ENU. Contemporary unknown mask/human features. No claim ancient; view also changed from V2, cannot isolate LOD effect.'}
receipt.update({'old_A_png_SHA':sha(WEST/'prototype.png'),'source_crop_SHA':sha(HERE.parent/'crop/actual-crop.npz'),'source_UV_SHA':sha(HERE/'uv.npz'),'source_UV_loop_exact':True,'texture_buffer_f32_readback_exact':True,'source_scene':'S2B_T36RYV_20200828T082254_L2A','source_notice':'Contains modified Copernicus Sentinel data 2020','texture_native_shape':[h,w],'rgb_linear_no_grade':True,'mask_nearest_clipped':True,'mask_inward_fade_m_ours':200.,'no_geometric_change':True,'BOA_not_pure_albedo':True,'source_modern_features_unknown':True,'raw_crop_not_redistributed':True})
receipt.update({'base_B_high_SHA':sha(HERE/'final1280.png'),'full_frame_resolution':[1280,720],'crop_bottom_origin_pixels':[0,0,320,320],'actual_border':[s.render.border_min_x,s.render.border_min_y,s.render.border_max_x,s.render.border_max_y],'CC0_source':'https://polyhaven.com/a/cliff_side','CC0_license':'https://polyhaven.com/license','CC0_texture_width_m':1.8,'CC0_maps_only':['nor_gl','roughness'],'CC0_normal_sha':sha(npath),'CC0_rough_sha':sha(rpath),'normal_GL_readback_min_z':float((2*nraw[:,2]-1).min()),'CC0_diffuse_not_loaded':True,'normal_method':'three signed planar tangent gradients, projected into actual source tangent plane, normalize, weighted distance/slope fade','existing_B_base_color_unchanged':True})
with (HERE/(name+'.scene.json')).open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True)
assert (HERE/name).is_file()
with (HERE/(name+'.result.json')).open('x') as f:json.dump({'elapsed_s':time.monotonic()-t0,'png_sha':sha(HERE/name),'source_unchanged':sha(SRC/'west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'},f,indent=2)
