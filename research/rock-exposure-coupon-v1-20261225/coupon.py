import bpy,numpy as np,math,sys,time,json,hashlib
from pathlib import Path
from mathutils import Vector
D=Path(__file__).resolve().parent;t0=time.monotonic()
assert not (D/'A.png').exists() and not (D/'B.png').exists()
bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene
def sha(b):return hashlib.sha256(b).hexdigest()
def ss(x):u=np.clip(x,0,1);return u*u*(3-2*u)
rng=np.random.default_rng(2026122527)
xs=np.linspace(-1,1,201);ys=np.linspace(0,1.5,151);X,Y=np.meshgrid(xs,ys);ny,nx=X.shape
# Ossified bed ledges on a sloping rock face with broken short lateral fronts.
Z=.10+.28*Y+.032*X+.016*np.sin(2.9*X+3.7*Y)
bounds=[]
for j,(yc,ht,w,phase) in enumerate([(0.23,.061,.038,.4),(.57,.083,.035,2.1),(.94,.107,.041,1.2),(1.21,.063,.034,3.6)]):
 edge=yc+.052*np.sin(X*(4.5+j*1.1)+phase)+.027*np.sin(X*(13+j*2.3)+phase*1.8)
 width=w*(.81+.22*np.sin(X*6.2+phase))
 # Interrupted ledge height; large chips eroded at different actual positions.
 extent=.52+.48*ss((np.sin(X*(3.1+j*.7)+phase)+.27)/1.08)
 Z+=ht*extent*ss((Y-edge)/width)
 bounds.append(edge)
# Irregular angular aggregate micro-relief. Jittered sites, nearest vs next
# nearest actual surface displacement, independent from light or source photo.
scale=.067;nxg=math.ceil(2/scale)+3;nyg=math.ceil(1.5/scale)+3
sites=rng.uniform(.12,.88,(nyg,nxg,2));grainh=rng.uniform(-.004,.011,(nyg,nxg));mineral=rng.uniform(0.,1.,(nyg,nxg));value=rng.uniform(.91,1.08,(nyg,nxg))
u=(X+1)/scale+1;v=Y/scale+1;i=np.floor(u).astype(int);j=np.floor(v).astype(int)
best=np.full(X.shape,np.inf);second=best.copy();ii=np.zeros(X.shape,int);jj=ii.copy()
for dj in (-1,0,1):
 for di in (-1,0,1):
  J=j+dj;I=i+di;d=((u-I-sites[J,I,0])**2+(v-J-sites[J,I,1])**2)
  better=d<best;second=np.where(better,best,np.minimum(second,d));best=np.minimum(best,d);ii=np.where(better,I,ii);jj=np.where(better,J,jj)
assert np.isfinite(second).all()
ridge=ss((np.sqrt(second)-np.sqrt(best))/.19)
Z+=grainh[jj,ii]*ridge-.0035*(1-ridge)
# Actual finite shallow branching cracks, not dark paint. Short paths, most
# terminate before reaching an edge; no rectangular grid of seams.
cracks=[
 ([(-.88,.18),(-.64,.36),(-.69,.52),(-.45,.69)],.016,.027),
 ([(-.58,.57),(-.31,.68),(-.09,.66),(.1,.86)],.013,.016),
 ([(.15,.10),(.22,.36),(.06,.44),(.12,.52)],.015,.022),
 ([(.32,.72),(.42,.82),(.31,1.02),(.47,1.22)],.017,.032),
 ([(-.17,.93),(-.29,1.14),(-.23,1.32)],.014,.021),
 ([(.75,.38),(.53,.49),(.59,.68)],.011,.014),
 ([(.57,1.21),(.72,1.37),(.76,1.48)],.013,.018)]
cut=np.zeros_like(Z)
for pts,width,dep in cracks:
 p=np.asarray(pts);ls=np.linalg.norm(np.diff(p,axis=0),axis=1);cs=np.r_[0,np.cumsum(ls)]
 for k,(a,b) in enumerate(zip(p[:-1],p[1:])):
  ab=b-a;tt=np.clip(((X-a[0])*ab[0]+(Y-a[1])*ab[1])/(ab@ab),0.,1.)
  d=np.hypot(X-a[0]-tt*ab[0],Y-a[1]-tt*ab[1]);progress=(cs[k]+tt*ls[k])/cs[-1]
  z=dep*np.maximum(0.,1-(d/width)**2)**1.4*ss(progress/.12)*ss((1-progress)/.12)
  cut=np.maximum(cut,z)
Z-=cut
# Mineral layer color follows the actual deliberately authored bedding
# positions, not surface illumination/normal/occlusion. Coarse inclusion colors
# align with same aggregate sites that exist in the common geometry.
layer=np.zeros(X.shape,int)
for edge in bounds:layer+=(Y>=edge)
chalk=np.array([[.42,.36,.265],[.32,.261,.183],[.50,.455,.345],[.365,.305,.226],[.46,.4,.300]])
chert=np.array([.20,.168,.135])
minprob=np.array([.25,.16,.30,.20,.24])
m=mineral[jj,ii]
# angular clast, pale chalk matrix; color changes not determined by a crack's height.
mixfrac=ss((minprob[layer]+.08-m)/.16)
RGB=(chalk[layer]*(1-mixfrac[...,None])+chert*mixfrac[...,None])*value[jj,ii,None]
Vtop=np.column_stack((X.ravel(),Y.ravel(),Z.ravel())).astype(np.float32)
ids=np.arange(len(Vtop)).reshape(ny,nx);a=ids[:-1,:-1].ravel();b=ids[:-1,1:].ravel();c=ids[1:,1:].ravel();d=ids[1:,:-1].ravel()
Ftop=np.empty((2*len(a),3),np.int32);Ftop[::2]=np.column_stack((a,b,c));Ftop[1::2]=np.column_stack((a,c,d))
ring=np.r_[ids[0,:],ids[1:,-1],ids[-1,-2::-1],ids[-2:0:-1,0]]
bottom=Vtop[ring].copy();bottom[:,2]=-.10;bid=len(Vtop)+np.arange(len(ring));center=len(Vtop)+len(bottom)
V=np.vstack((Vtop,bottom,np.array([[0,.75,-.10]],np.float32)))
Fwall=[];Fb=[]
for k in range(len(ring)):
 q=(k+1)%len(ring);Fwall.extend(((ring[q],ring[k],bid[k]),(ring[q],bid[k],bid[q])));Fb.append((center,bid[q],bid[k]))
F=np.vstack((Ftop,np.asarray(Fwall,np.int32),np.asarray(Fb,np.int32)))
# Closed edge pair check, positive face areas, old material/geometry identical A/B.
st=F.ravel().astype(np.uint64);en=F[:,[1,2,0]].ravel().astype(np.uint64)
key=(np.minimum(st,en)<<np.uint64(32))|np.maximum(st,en);o=np.argsort(key);ks=key[o];ix=np.r_[0,np.flatnonzero(ks[1:]!=ks[:-1])+1];cnt=np.diff(np.r_[ix,len(ks)])
assert np.all(cnt==2);l=o[ix];r=o[ix+1];assert np.all(st[l]==en[r]) and np.all(en[l]==st[r]) and len(V)-len(ix)+len(F)==2
p=V.astype(float);cross=np.cross(p[F[:,1]]-p[F[:,0]],p[F[:,2]]-p[F[:,0]])
assert np.isfinite(cross).all() and np.all(np.linalg.norm(cross,axis=1)>0)
N=np.zeros(V.shape,float)
for k in range(3):np.add.at(N,F[:,k],cross)
N/=np.linalg.norm(N,axis=1)[:,None]
colors=np.vstack((RGB.reshape(-1,3),RGB.reshape(-1,3)[ring],np.mean(RGB,axis=(0,1))[None])).astype(np.float32)
assert np.isfinite(N).all() and np.isfinite(colors).all()
me=bpy.data.meshes.new('Actual closed fractured chalk/marl coupon')
me.from_pydata(V.tolist(),[],F.tolist());me.update()
for f in me.polygons:f.use_smooth=True
obj=bpy.data.objects.new('Independent closed outcrop specimen',me);s.collection.objects.link(obj)
aa=me.attributes.new('source_normal_world','FLOAT_VECTOR','POINT');aa.data.foreach_set('vector',N.astype(np.float32).ravel())
bb=me.attributes.new('mineral_rgb','FLOAT_VECTOR','POINT');bb.data.foreach_set('vector',colors.ravel())
# Same old measured material graph helpers, and a truly distinct B.
def material(which):
 mat=bpy.data.materials.new(which);mat.use_nodes=True;nd=mat.node_tree.nodes;ln=mat.node_tree.links;nd.clear()
 def node(k,l):n=nd.new(k);n.label=l;return n
 def link(a,b):ln.new(a,b)
 def mapr(x,fl,fh,tl,th,label):
  n=node('ShaderNodeMapRange',label);n.clamp=True;n.interpolation_type='SMOOTHSTEP'
  for k,v in [('From Min',fl),('From Max',fh),('To Min',tl),('To Max',th)]:n.inputs[k].default_value=v
  link(x,n.inputs['Value']);return n.outputs['Result']
 def mix(f,c0,c1,l):
  n=node('ShaderNodeMixRGB',l);n.blend_type='MIX'
  if hasattr(f,'node'):link(f,n.inputs[0])
  else:n.inputs[0].default_value=f
  for c,i in ((c0,1),(c1,2)):
   if hasattr(c,'node'):link(c,n.inputs[i])
   else:n.inputs[i].default_value=(*c,1)
  return n.outputs[0]
 def noise(vec,scale,detail,rough,label):
  n=node('ShaderNodeTexNoise',label);n.noise_dimensions='3D';n.inputs['Scale'].default_value=scale;n.inputs['Detail'].default_value=detail;n.inputs['Roughness'].default_value=rough
  link(vec,n.inputs['Vector']);return n.outputs['Fac']
 geo=node('ShaderNodeNewGeometry','world pos');pos=geo.outputs['Position']
 attr=node('ShaderNodeAttribute','fixed coupon source N');attr.attribute_name='source_normal_world'
 nm=node('ShaderNodeVectorMath','normalize source N');nm.operation='NORMALIZE';link(attr.outputs['Vector'],nm.inputs[0]);normal=nm.outputs['Vector']
 bs=node('ShaderNodeBsdfPrincipled','matte mineral');bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.47
 if which=='A exact prior noise palette':
  sep=node('ShaderNodeSeparateXYZ','slope');link(normal,sep.inputs[0])
  macro=noise(pos,.025,3,.62,'patch scale 40m');medium=noise(pos,.26,2.5,.63,'rock relief ~4m');fine=noise(pos,2.7,2,.68,'gravel grain ~.37m')
  stretch=node('ShaderNodeVectorMath','stretched bands');stretch.operation='MULTIPLY';stretch.inputs[1].default_value=(.024,.024,.17);link(pos,stretch.inputs[0]);strata=noise(stretch.outputs[0],1.,2.4,.7,'strata')
  soil=mix(mapr(macro,.22,.78,0,1,'soil'),(.18,.112,.065),(.39,.285,.176),'ochre');rock=mix(mapr(strata,.24,.76,0,1,'rock'),(.21,.155,.103),(.53,.455,.345),'chalk/marl')
  slope=mapr(sep.outputs['Z'],.78,.98,1.,0.,'slope');roughmix=mix(slope,soil,rock,'ground')
  col=mix(mapr(medium,.15,.85,.04,.29,'patches'),roughmix,(.16,.11,.068),'rock contrast');link(col,bs.inputs['Base Color']);link(mapr(fine,.1,.9,.76,.98,'rough'),bs.inputs['Roughness'])
  cd=node('ShaderNodeCameraData','distance');dist=cd.outputs['View Distance']
  b1=node('ShaderNodeBump','meter relief');link(normal,b1.inputs['Normal']);link(medium,b1.inputs['Height']);b1.inputs['Distance'].default_value=.24;link(mapr(dist,100.,2500.,.65,0.,'fade'),b1.inputs['Strength'])
  b2=node('ShaderNodeBump','gravel relief');link(b1.outputs['Normal'],b2.inputs['Normal']);link(fine,b2.inputs['Height']);b2.inputs['Distance'].default_value=.065;link(mapr(dist,25.,600.,.55,0.,'fade'),b2.inputs['Strength']);link(b2.outputs['Normal'],bs.inputs['Normal'])
 else:
  mineral=node('ShaderNodeAttribute','authored stratified mineral distribution');mineral.attribute_name='mineral_rgb'
  # Local mineral pigment variations, independent from geometry normal/lighting.
  grit=noise(pos,95.,2,.67,'aggregate microstructure ~1cm');
  coal=mix(mapr(grit,.12,.88,.0,.25,'fine pigment contrast'),mineral.outputs['Vector'],(.25,.215,.176),'subtle irregular fine pigments')
  link(coal,bs.inputs['Base Color'])
  gr=noise(pos,170.,1.3,.72,'gritty microscale roughness');link(mapr(gr,.15,.85,.79,.97,'rough stone'),bs.inputs['Roughness'])
  b3=node('ShaderNodeBump','tiny unpainted roughness relief');link(normal,b3.inputs['Normal']);link(gr,b3.inputs['Height']);b3.inputs['Strength'].default_value=.53;b3.inputs['Distance'].default_value=.0025;link(b3.outputs['Normal'],bs.inputs['Normal'])
 out=node('ShaderNodeOutputMaterial','surface');link(bs.outputs['BSDF'],out.inputs['Surface']);return mat
A=material('A exact prior noise palette');B=material('B distinct chalk marl mineral aggregate')
# Stable neutral ground plane (not copied landscape), same for both coupon views.
bpy.ops.mesh.primitive_plane_add(size=100,location=(0,0,-.102));ground=bpy.context.object
gm=bpy.data.materials.new('Neutral ground');gm.diffuse_color=(.128,.128,.128,1);gm.use_nodes=True;gbs=gm.node_tree.nodes.get('Principled BSDF');gbs.inputs['Base Color'].default_value=(.128,.128,.128,1);gbs.inputs['Roughness'].default_value=.95;ground.data.materials.append(gm)
camera=bpy.data.cameras.new('Coupon view');cam=bpy.data.objects.new('Coupon view',camera);s.collection.objects.link(cam);eye=Vector((1.5,-2.9,1.75));target=Vector((0,.70,.43));cam.location=eye;cam.rotation_euler=(target-eye).to_track_quat('-Z','Y').to_euler();camera.type='PERSP';camera.lens=55.;camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.;s.camera=cam
s.world=bpy.data.worlds.new('Same clear daylight');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear()
sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(55);sky.sun_rotation=math.radians(90)
bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=24;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225;s.render.threads_mode='FIXED';s.render.threads=2
s.render.resolution_x=480;s.render.resolution_y=320;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8
receipt={'scope':'closed synthetic coupon not measured terrain, same geometry and lighting A/B, independent mineral material only','size_m':[2.,1.5],'vertices':len(V),'faces':len(F),'closed_manifold_edges':len(ix),'position_hash':sha(V.tobytes()),'faces_hash':sha(F.tobytes()),'normal_hash':sha(N.astype(np.float32).tobytes()),'color_attribute_hash':sha(colors.tobytes()),'sample_step_m':.01,'camera':list(eye),'target':list(target),'sun_rotation_elevation_deg':[90,55],'render_size':[480,320],'samples':24,'CPU_threads':2,'cracks_max_depth_m':float(cut.max()),'actual_aggregate_scale_m':scale,'min_face_area_m2':float(np.linalg.norm(cross,axis=1).min()/2),'references_not_copied':True}
for name,mat in [('A.png',A),('B.png',B)]:
 assert sha(V.tobytes())==receipt['position_hash'] and sha(F.tobytes())==receipt['faces_hash']
 c=np.empty(V.size,np.float32);me.vertices.foreach_get('co',c);assert np.array_equal(c.reshape(-1,3),V)
 me.materials.clear();me.materials.append(mat);s.render.filepath=str(D/name)
 start=time.monotonic();bpy.ops.render.render(write_still=True)
 receipt[name]={'elapsed_s':time.monotonic()-start,'sha256':sha((D/name).read_bytes())}
 with (D/'receipt.json').open('w') as f:json.dump(receipt,f,indent=2)
receipt['elapsed_s']=time.monotonic()-t0
with (D/'receipt.json').open('w') as f:json.dump(receipt,f,indent=2)
