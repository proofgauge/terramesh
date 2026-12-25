import bpy,numpy as np,math,time,json,hashlib
from pathlib import Path
from mathutils import Vector
D=Path(__file__).resolve().parent;t0=time.monotonic();assert not (D/'prototype.png').exists()
bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene;rng=np.random.default_rng(2026122530)
xs=np.linspace(-1.4,1.4,561);zs=np.linspace(0,1.8,361);X,Z=np.meshgrid(xs,zs);nz,nx=X.shape
def hull(p):
 q=sorted(set(tuple(map(float,x)) for x in p))
 def c(a,b,d):return (b[0]-a[0])*(d[1]-a[1])-(b[1]-a[1])*(d[0]-a[0])
 lo=[];hi=[]
 for x in q:
  while len(lo)>=2 and c(lo[-2],lo[-1],x)<=0:lo.pop()
  lo.append(x)
 for x in q[::-1]:
  while len(hi)>=2 and c(hi[-2],hi[-1],x)<=0:hi.pop()
  hi.append(x)
 return np.asarray(lo[:-1]+hi[:-1])
# Each local wedge is a finite convex polygon and depth is an analytic
# piecewise-linear clipped minimum of inward distances to its edges.
# Sharp physical face boundaries, never a smooth periodic height-wave.
def recess(field,points,depth,wall):
 p=hull(points)
 x0=max(0,np.searchsorted(xs,p[:,0].min())-1);x1=min(nx,np.searchsorted(xs,p[:,0].max())+1)
 z0=max(0,np.searchsorted(zs,p[:,1].min())-1);z1=min(nz,np.searchsorted(zs,p[:,1].max())+1)
 if x1<=x0 or z1<=z0:return
 xx=X[z0:z1,x0:x1];zz=Z[z0:z1,x0:x1];dm=np.full(xx.shape,np.inf)
 for a,b in zip(p,np.roll(p,-1,axis=0)):
  e=b-a;d=(e[0]*(zz-a[1])-e[1]*(xx-a[0]))/np.linalg.norm(e)
  dm=np.minimum(dm,d)
 value=np.clip(dm/wall,0.,1.)*depth
 field[z0:z1,x0:x1]=np.maximum(field[z0:z1,x0:x1],value)
# Uneven broad parent fracture planes, still one actual surface with a
# single closed backing. Geometry depth range limited, no cavern holes.
base=.026+.016*X+.011*Z+np.maximum(0,.032*X-.035*Z+.019)+np.maximum(0,-.024*X+.042*Z-.051)
major=np.zeros_like(X)
# Sparse irregular wide and short deep face scars interrupted by nearby
# perpendicular joints; deliberately unequal thickness, orientation and length.
beds=[
 ([(-1.48,.23),(-1.06,.18),(-.68,.24),(-.37,.35),(-.48,.45),(-1.05,.43),(-1.49,.40)],.081,.045),
 ([(-1.00,.69),(-.65,.60),(.08,.66),(.42,.78),(.22,.92),(-.36,.90),(-.92,.85)],.099,.038),
 ([(.25,.25),(.73,.22),(1.40,.31),(1.51,.56),(.95,.59),(.55,.48),(.30,.42)],.071,.042),
 ([(-1.49,1.27),(-.93,1.19),(-.54,1.27),(-.30,1.41),(-.70,1.47),(-1.48,1.42)],.091,.044),
 ([(.11,1.05),(.51,1.06),(.99,.98),(1.45,1.10),(1.49,1.26),(.82,1.31),(.32,1.23)],.064,.029),
 ([(-.22,1.57),(.22,1.49),(.61,1.53),(.75,1.69),(.31,1.78),(-.24,1.73)],.047,.028)]
for p,dep,w in beds:recess(major,p,dep,w)
# Actual local angular spalls break the lips. Two size classes; no whole
# surface tiled Voronoi cells or cross-wall sine bands. Mostly near existing lip.
chip=np.zeros_like(X);num=0
for pts,dep,wall in beds:
 p=hull(pts)
 for j in range(26):
  i=int(rng.integers(len(p)));a,b=p[i],p[(i+1)%len(p)];t=float(rng.uniform(.04,.96));c=a+(b-a)*t+rng.normal(0,.016,2)
  angle=float(rng.uniform(-math.pi,math.pi));rx=float(rng.uniform(.024,.092));rz=float(rng.uniform(.018,.055))
  n=int(rng.integers(3,7));ang=np.linspace(0,2*math.pi,n,endpoint=False)+rng.uniform(-.23,.23,n)
  rr=rng.uniform(.65,1.25,n);P=np.column_stack((rx*rr*np.cos(ang),rz*rr*np.sin(ang)))@np.array([[math.cos(angle),math.sin(angle)],[-math.sin(angle),math.cos(angle)]])+c
  recess(chip,P,float(rng.uniform(.005,.024)),float(rng.uniform(.009,.027)));num+=1
# Short independent fracture traces ending/meeting one another, actual V/trapezoid
# grooves. No shadow painting. Cross a bed lip instead of carving uniform stripes.
joint=np.zeros_like(X)
paths=[
 ([(-.96,.26),(-.91,.45),(-.98,.63),(-.87,.86)],.013,.034),
 ([(-.38,.42),(-.32,.56),(-.39,.72),(-.28,.88)],.018,.048),
 ([(.51,.09),(.44,.27),(.59,.43),(.50,.60),(.64,.78)],.016,.041),
 ([(.91,.67),(.80,.89),(.87,1.03),(.73,1.24)],.013,.035),
 ([(-.80,1.13),(-.73,1.36),(-.86,1.55),(-.76,1.74)],.015,.050),
 ([(.02,1.17),(-.05,1.31),(.09,1.52),(.02,1.76)],.011,.028),
 ([(-1.28,.96),(-.97,1.00),(-.74,.98),(-.56,1.05)],.012,.024),
 ([(.25,.61),(.44,.65),(.72,.63),(.94,.72),(1.25,.68)],.011,.030),
 ([(.44,1.40),(.67,1.45),(.96,1.39),(1.37,1.47)],.009,.019)]
for pts,w,dep in paths:
 p=np.asarray(pts);L=np.linalg.norm(np.diff(p,axis=0),axis=1);C=np.r_[0,np.cumsum(L)]
 for k,(a,b) in enumerate(zip(p[:-1],p[1:])):
  pad=w*1.5;lo=np.minimum(a,b)-pad;hi=np.maximum(a,b)+pad
  x0=max(0,np.searchsorted(xs,lo[0])-1);x1=min(nx,np.searchsorted(xs,hi[0])+1);z0=max(0,np.searchsorted(zs,lo[1])-1);z1=min(nz,np.searchsorted(zs,hi[1])+1)
  if x1<=x0 or z1<=z0:continue
  xx=X[z0:z1,x0:x1];zz=Z[z0:z1,x0:x1];ab=b-a
  t=np.clip(((xx-a[0])*ab[0]+(zz-a[1])*ab[1])/(ab@ab),0.,1.);d=np.hypot(xx-a[0]-t*ab[0],zz-a[1]-t*ab[1]);s0=(C[k]+t*L[k])/C[-1]
  taper=np.minimum(1.,np.minimum(s0/.08,(1-s0)/.08));v=dep*taper*np.clip((w-d)/(.72*w),0.,1.)
  joint[z0:z1,x0:x1]=np.maximum(joint[z0:z1,x0:x1],v)
# Sparse real granular micro-spalls across the intact wall. Small irregular
# angular cuts at independent positions, not a material mosaic.
micro=np.zeros_like(X)
for i in range(650):
 c=rng.uniform([-1.4,0.],[1.4,1.8]);rx=float(rng.uniform(.012,.039));rz=float(rng.uniform(.009,.029));n=int(rng.integers(3,7));t=np.linspace(0,2*math.pi,n,endpoint=False)+rng.uniform(-.24,.24,n)+float(rng.uniform(-math.pi,math.pi));rr=rng.uniform(.63,1.26,n)
 p=c+np.column_stack((rx*rr*np.cos(t),rz*rr*np.sin(t)))
 recess(micro,p,float(rng.uniform(.002,.010)),float(rng.uniform(.004,.013)))
Y=base+major+np.maximum(chip,joint)+micro
assert np.isfinite(Y).all() and float(Y.max())<.27
# One actual triangulated front and closed thick backing. Continuous PL
# projection gives no passing-through or stacked/isolated rock pieces.
Vfront=np.column_stack((X.ravel(),Y.ravel(),Z.ravel())).astype(np.float32);ids=np.arange(len(Vfront)).reshape(nz,nx)
a=ids[:-1,:-1].ravel();b=ids[:-1,1:].ravel();c=ids[1:,1:].ravel();d=ids[1:,:-1].ravel();Ffront=np.empty((2*len(a),3),np.int32);Ffront[::2]=np.column_stack((a,b,c));Ffront[1::2]=np.column_stack((a,c,d))
ring=np.r_[ids[0,:],ids[1:,-1],ids[-1,-2::-1],ids[-2:0:-1,0]];back=Vfront[ring].copy();back[:,1]=.42;bid=len(Vfront)+np.arange(len(ring));center=len(Vfront)+len(back)
V=np.vstack((Vfront,back,np.array([[0.,.42,.9]],np.float32)));wall=[];fb=[]
for k in range(len(ring)):
 q=(k+1)%len(ring);wall.extend(((ring[q],ring[k],bid[k]),(ring[q],bid[k],bid[q])));fb.append((center,bid[q],bid[k]))
F=np.vstack((Ffront,np.asarray(wall,np.int32),np.asarray(fb,np.int32)))
st=F.ravel().astype(np.uint64);en=F[:,[1,2,0]].ravel().astype(np.uint64);key=(np.minimum(st,en)<<np.uint64(32))|np.maximum(st,en);o=np.argsort(key);ks=key[o];ix=np.r_[0,np.flatnonzero(ks[1:]!=ks[:-1])+1];cnt=np.diff(np.r_[ix,len(ks)])
assert np.all(cnt==2);l=o[ix];r=o[ix+1];assert np.all(st[l]==en[r]) and np.all(en[l]==st[r]) and len(V)-len(ix)+len(F)==2
p=V.astype(float);cross=np.cross(p[F[:,1]]-p[F[:,0]],p[F[:,2]]-p[F[:,0]]);assert np.isfinite(cross).all() and np.all(np.linalg.norm(cross,axis=1)>0)
assert np.all(cross[:len(Ffront),1]<0)
me=bpy.data.meshes.new('Single continuous fractured exposure wall');me.vertices.add(len(V));me.vertices.foreach_set('co',V.ravel());me.loops.add(len(F)*3);me.loops.foreach_set('vertex_index',F.ravel());me.polygons.add(len(F));me.polygons.foreach_set('loop_start',np.arange(len(F),dtype=np.int32)*3);me.polygons.foreach_set('loop_total',np.full(len(F),3,np.int32));me.polygons.foreach_set('use_smooth',np.zeros(len(F),bool));me.update(calc_edges=True)
ob=bpy.data.objects.new('Independent coherent sedimentary outcrop wall',me);s.collection.objects.link(ob)
# Exactly the same author-built coupon and view; only a separate explicitly
# authorized CC0 PBR material. No geometry, AO or displacement changes.
expected='4b6caf6e1953b7445fa26375025679fd128593d19f1fe34a5b00f74e19dec47b'
assert hashlib.sha256(V.tobytes()+F.tobytes()).hexdigest()==expected
asset=json.loads((D/'assets/receipt.json').read_text())
assert asset['asset']=='cliff_side' and asset['license']=='CC0-1.0' and asset['physical_width_m']==1.8
# x maps +U, z maps +V; these cross towards outward -Y as normal map expects.
uv=np.column_stack((V[:,0]/1.8+.5,V[:,2]/1.8)).astype(np.float32)
layer=me.uv_layers.new(name='CliffSideUV');layer.data.foreach_set('uv',uv[F.ravel()].ravel())
mat=bpy.data.materials.new('CC0 Poly Haven Cliff Side — separate visual material')
mat.use_nodes=True;n=mat.node_tree.nodes;l=mat.node_tree.links;bs=n.get('Principled BSDF')
bs.inputs['Metallic'].default_value=0;bs.inputs['IOR'].default_value=1.47
tc=n.new('ShaderNodeUVMap');tc.uv_map=layer.name
def mapimg(key):
 row=asset['files'][key];path=D/'assets'/row['filename']
 assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']
 im=bpy.data.images.load(str(path),check_existing=False)
 assert tuple(im.size)==(1024,1024)
 im.colorspace_settings.name=row['color_space']
 tx=n.new('ShaderNodeTexImage');tx.image=im;tx.interpolation='Linear';tx.extension='REPEAT'
 l.new(tc.outputs['UV'],tx.inputs['Vector']);return tx
diff=mapimg('Diffuse');rough=mapimg('Rough');norm=mapimg('nor_gl')
l.new(diff.outputs['Color'],bs.inputs['Base Color']);l.new(rough.outputs['Color'],bs.inputs['Roughness'])
nm=n.new('ShaderNodeNormalMap');nm.space='TANGENT';nm.uv_map=layer.name;nm.inputs['Strength'].default_value=1.0
l.new(norm.outputs['Color'],nm.inputs['Color']);l.new(nm.outputs['Normal'],bs.inputs['Normal'])
me.materials.append(mat)
# Wall frame close crop, avoiding a toy cut-out silhouette. Actual daylight
# and diagonal incidence; real light/shadow only, no shadows in albedo.
camera=bpy.data.cameras.new('Close angled exposure');cam=bpy.data.objects.new('Close angled exposure',camera);s.collection.objects.link(cam);eye=Vector((.66,-2.8,1.06));target=Vector((0.,.06,.91));cam.location=eye;cam.rotation_euler=(target-eye).to_track_quat('-Z','Y').to_euler();camera.type='PERSP';camera.lens=62.;camera.sensor_fit='HORIZONTAL';camera.sensor_width=36.;s.camera=cam
s.world=bpy.data.worlds.new('Daylight wall surface');s.world.use_nodes=True;n=s.world.node_tree.nodes;n.clear();sky=n.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=550.;sky.air_density=1.;sky.dust_density=.55;sky.ozone_density=1.;sky.sun_elevation=math.radians(42);sky.sun_rotation=math.radians(240);bg=n.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;wo=n.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=32;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225;s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=320;s.render.resolution_y=240;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.render.film_transparent=False;s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8;s.render.filepath=str(D/'prototype.png')
receipt={'scope':'same continuous independent wall coupon with authorized CC0 material only; original DEM unchanged','material_source':'https://polyhaven.com/a/cliff_side','powered_by':'Poly Haven','physical_texture_width_m':1.8,'same_geometry_exact':True,'AO_displacement_untouched':True,'wall_size_m':[2.8,1.8],'step_m':.005,'vertices':len(V),'triangles':len(F),'paired_edges':len(ix),'closed_oriented':True,'major_wedge_regions':len(beds),'actual_lip_spalls':num,'short_fracture_paths':len(paths),'micro_spalls':650,'front_depth_min_max_m':[float(Y.min()),float(Y.max())],'max_joint_depth_m':float(joint.max()),'max_wedge_depth_m':float(major.max()),'geometry_hash':hashlib.sha256(V.tobytes()+F.tobytes()).hexdigest(),'camera':list(eye),'target':list(target),'sun_rot_alt':[240,42],'samples':32,'size':[320,240],'CPU_threads':2,'no_reference_image_copied':True}
with(D/'receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True);receipt.update(elapsed_s=time.monotonic()-t0,png_sha=hashlib.sha256((D/'prototype.png').read_bytes()).hexdigest())
with(D/'result.json').open('x') as f:json.dump(receipt,f,indent=2)
