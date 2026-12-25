import bpy,numpy as np,math,json,time,sys,hashlib
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
import bmesh
D=Path(__file__).resolve().parent
mode=sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []
large=mode==['large'];name='final1280.png' if large else 'prototype.png';assert not(D/name).exists();t0=time.monotonic()
rng=np.random.default_rng(20261225)
bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene
def ss(t):t=np.clip(t,0,1);return t*t*(3-2*t)
def ax(parts):return np.unique(np.concatenate([np.arange(a,b+step*.1,step) for a,b,step in parts]))
xs=ax([(-6000,-950,35),(-950,950,4),(950,6000,35)])
ys=ax([(-1400,-500,25),(-500,2400,4),(2400,6500,16),(6500,12000,45)])
# exact same full surface; variable axes concentrate triangles near scene, no disconnected tile panels.
X,Y=np.meshgrid(xs,ys);ny,nx=X.shape
def noise(scale,gen=rng):
 u=(xs-xs[0])/scale;v=(ys-ys[0])/scale;i=np.floor(u).astype(int);j=np.floor(v).astype(int);fx=ss(u-i);fy=ss(v-j)
 tab=gen.uniform(-1,1,(j.max()+2,i.max()+2))
 a=tab[j[:,None],i[None,:]]*(1-fx[None,:])+tab[j[:,None],i[None,:]+1]*fx[None,:]
 b=tab[j[:,None]+1,i[None,:]]*(1-fx[None,:])+tab[j[:,None]+1,i[None,:]+1]*fx[None,:]
 return a*(1-fy[:,None])+b*fy[:,None]
def center(y):return 90*np.sin(y/750+.1)+48*np.sin(y/280+.7)+.012*y
q=X-center(Y);side=np.where(q<0,-1.,1.);d=np.abs(q)
floor=17+.012*(Y+500)+5*np.sin(Y/960)
left=130+27*np.sin(Y/960+1.4)+22*np.sin(Y/280+.8)
right=172+42*np.sin(Y/1200+.2)+31*np.sin(Y/450+1.1)
amp=np.where(q<0,left,right)
w0=43+18*np.sin(Y/510)+np.where(q<0,12.,0.)
u=np.maximum(0,d-w0)
# Several actual irregular ledges/exposure breaks. The y variation prevents horizontal machine bands.
v1=67+12*np.sin(Y/310+side)
v2=45+8*np.sin(Y/220+1.1*side)
v3=85+20*np.sin(Y/500+side*.8)
banks=.31*ss(u/v1)+.25*ss((u-v1-13)/v2)+.29*ss((u-v1-v2-24)/v3)+.15*ss((u-v1-v2-v3-32)/105)
H=floor+amp*banks
# Nonuniform independent ridge masses with asymmetry and different lengths. The trunk remains open.
hills=[(-600,170,85,430,600),(-1050,1100,154,535,950),(720,430,138,490,740),
       (930,1710,160,660,790),(-1250,2850,230,760,950),(-350,3500,105,640,650),
       (1550,3700,235,790,990),(240,5350,239,940,1200),(-2000,5550,310,1100,1500),
       (2500,6300,290,1150,1300),(-500,7200,285,1600,1500),(-3100,9000,370,1500,1800),
       (1150,9500,350,1450,1800),(4300,8000,240,1350,1800)]
for cx,cy,h,wx,wy in hills:
 r=((X-cx)/wx)**2+((Y-cy)/wy)**2
 # rounded ridge masses with irregular shoulder modulation, not a repeated sine terrain.
 H+=h*np.exp(-r*1.6)*ss((d-150)/320)
H+=(noise(220)*22+noise(95)*11+noise(45)*4)*banks
# Actual carved tributaries and smaller rill branches. Purely authored shape, not hydraulic simulation.
carve=np.zeros_like(H)
def channel(points,width,depth):
 p=np.array(points,float)
 # same source axes, localized actual footprint; smooth depth taper at ends
 pad=width*1.5
 x0=max(0,np.searchsorted(xs,p[:,0].min()-pad)-1);x1=min(nx,np.searchsorted(xs,p[:,0].max()+pad)+1)
 y0=max(0,np.searchsorted(ys,p[:,1].min()-pad)-1);y1=min(ny,np.searchsorted(ys,p[:,1].max()+pad)+1)
 if x1<=x0 or y1<=y0:return
 xx=X[y0:y1,x0:x1];yy=Y[y0:y1,x0:x1];v=np.zeros_like(xx)
 lens=np.linalg.norm(np.diff(p,axis=0),axis=1);cum=np.r_[0,np.cumsum(lens)]
 for k,(a,b) in enumerate(zip(p[:-1],p[1:])):
  ab=b-a;l2=float(ab@ab);t=np.clip(((xx-a[0])*ab[0]+(yy-a[1])*ab[1])/l2,0.,1.)
  px=a[0]+t*ab[0];py=a[1]+t*ab[1];dd=np.hypot(xx-px,yy-py);progress=(cum[k]+t*lens[k])/cum[-1]
  taper=ss(progress/.13)*ss((1-progress)/.19)
  w=width*(.70+.30*progress);cut=depth*taper*np.maximum(0.,1-(dd/w)**2)**2
  v=np.maximum(v,cut)
 carve[y0:y1,x0:x1]=np.maximum(carve[y0:y1,x0:x1],v)
# Larger winding valleys crossing hillsides into the main wadi, differing length and direction.
for sign,yj,reach,dy in [(-1,410,920,350),(1,820,1050,480),(-1,1450,970,-330),(1,2040,1150,-480),(-1,2900,1450,400),(1,3550,1300,520)]:
 c=center(yj);p=[(c+sign*reach,yj+dy),(c+sign*reach*.68,yj+dy*.65+40),(c+sign*reach*.38,yj+dy*.25-30),(c+sign*60,yj)]
 channel(p,43+float(rng.uniform(0,14)),55+float(rng.uniform(0,20)))
# Unequal short erosion rills on exposed slopes, some fork upstream. Shape each is distinct.
for sign in (-1,1):
 for yj in np.arange(-200,3000,95):
  yj=float(yj+rng.uniform(-45,45));c=center(yj);reach=float(rng.uniform(180,390));dy=float(rng.uniform(-105,105))
  p0=(c+sign*reach,yj+dy);p1=(c+sign*reach*.72,yj+dy*.55+float(rng.uniform(-30,30)));p2=(c+sign*reach*.40,yj+float(rng.uniform(-25,25)));p3=(c+sign*65,yj)
  width=float(rng.uniform(6,15));dep=float(rng.uniform(8,25));
  if sign<0:channel([p0,p1,p2,p3],width,dep)
  if rng.random()<.7:
   b0=(p0[0]+sign*float(rng.uniform(20,85)),p0[1]+float(rng.choice([-1,1])*rng.uniform(35,100)))
   bm=((b0[0]+p1[0])/2,(b0[1]+p1[1])/2+float(rng.uniform(-22,22)))
   if sign<0:channel([b0,bm,p1],width*.65,dep*.65)
# V4 right rock exposure only: remove the repeated small stripe rows, preserve big tributaries and left bank.
# A separate deterministic substream leaves V3 background noise and stone shapes unchanged.
cliff=np.random.default_rng(2026122504)
for yj in [-250,-173,-32,66,245,287,490,720,784,831,1114,1403,1467,1572,1810,2101,2152,2440,2589,2817,2978]:
 c=center(yj);reach=float(cliff.uniform(145,460));dy=float(cliff.uniform(-170,170));end=float(cliff.uniform(63,155))
 p0=(c+reach,yj+dy);p1=(c+reach*.76,yj+dy*.45+float(cliff.uniform(-62,62)));p2=(c+reach*.46,yj+float(cliff.uniform(-60,60)));p3=(c+end,yj+float(cliff.uniform(-40,40)))
 width=float(cliff.uniform(8,27));depth=float(cliff.uniform(10,28));channel([p0,p1,p2,p3],width,depth)
 for arm in range(int(cliff.integers(0,4))):
  sg=float(cliff.choice([-1,1]));v=(p0[0]+float(cliff.uniform(-30,95)),p0[1]+sg*float(cliff.uniform(43,160)))
  mid=((v[0]+p1[0])/2+float(cliff.uniform(-20,20)),(v[1]+p1[1])/2+float(cliff.uniform(-30,30)))
  channel([v,mid,p1],width*float(cliff.uniform(.5,.83)),depth*float(cliff.uniform(.43,.76)))
H-=carve
# Broken ledge fronts: independently warp actual rock shelf thresholds on right flank only.
# Macro terrain, valley floor, left shoulder, distant hill mass, view and material are unchanged.
fract=(q>0)*ss((u-15)/40)*ss((340-u)/90)*ss((Y+450)/150)*ss((3450-Y)/550)
f0=noise(75,cliff)*17+noise(23,cliff)*5
f1=noise(55,cliff)*27+noise(18,cliff)*8
f2=noise(92,cliff)*21+noise(31,cliff)*6
warped=.31*ss((u+f0)/v1)+.25*ss((u-v1-13+f1)/v2)+.29*ss((u-v1-v2-24+f2)/v3)+.15*ss((u-v1-v2-v3-32)/105)
H+=amp*fract*(warped-banks)
H+=(noise(18)*2.4+noise(7)*.95)*banks + noise(37)*.32
# Actual jagged irregular rock edges only on steep faces; not globally roughened hills.
sy,sx=np.gradient(H,ys,xs); steep=ss((np.hypot(sx,sy)-.36)/.6)
H+=(noise(23)*2.8+noise(10)*1.6)*steep
# Mesh topology over whole continuous domain, actual geometry not material fake.
verts=np.column_stack((X.ravel(),Y.ravel(),H.ravel())).astype(np.float32)
idx=np.arange(nx*ny,dtype=np.int32).reshape(ny,nx);a=idx[:-1,:-1].ravel();b=idx[:-1,1:].ravel();d0=idx[1:,:-1].ravel();z=idx[1:,1:].ravel()
faces=np.empty((2*len(a),3),np.int32);faces[::2]=np.column_stack((a,b,z));faces[1::2]=np.column_stack((a,z,d0))
me=bpy.data.meshes.new('Independent wadi relief');me.vertices.add(len(verts));me.vertices.foreach_set('co',verts.ravel());me.loops.add(len(faces)*3);me.loops.foreach_set('vertex_index',faces.ravel());me.polygons.add(len(faces));me.polygons.foreach_set('loop_start',np.arange(len(faces),dtype=np.int32)*3);me.polygons.foreach_set('loop_total',np.full(len(faces),3,np.int32));me.polygons.foreach_set('use_smooth',np.ones(len(faces),bool));me.update(calc_edges=True)
o=bpy.data.objects.new('Authored layered ravines and rock hills',me);s.collection.objects.link(o)
print('MESH',len(verts),len(faces),'range',float(H.min()),float(H.max()),flush=True)
# Spatially varying rock and dirt material, actual geometry normals. No lighting painted into color.
mat=bpy.data.materials.new('Natural-looking ochre chalk marl');mat.use_nodes=True
nds=mat.node_tree.nodes;ln=mat.node_tree.links;nds.clear()
def node(k,l):n=nds.new(k);n.label=l;return n
def mapr(x,a,b,c,d):
 n=node('ShaderNodeMapRange','range');n.clamp=True;n.interpolation_type='SMOOTHSTEP'
 for k,v in [('From Min',a),('From Max',b),('To Min',c),('To Max',d)]:n.inputs[k].default_value=v
 ln.new(x,n.inputs['Value']);return n.outputs['Result']
def mix(t,a,b,label):
 n=node('ShaderNodeMixRGB',label)
 if hasattr(t,'node'):ln.new(t,n.inputs[0])
 else:n.inputs[0].default_value=t
 for v,j in ((a,1),(b,2)):
  if hasattr(v,'node'):ln.new(v,n.inputs[j])
  else:n.inputs[j].default_value=(*v,1)
 return n.outputs[0]
def noise_shader(v,scale,det=.0,rough=.6):
 n=node('ShaderNodeTexNoise','rough texture');n.inputs['Scale'].default_value=scale;n.inputs['Detail'].default_value=det;n.inputs['Roughness'].default_value=rough;ln.new(v,n.inputs['Vector']);return n.outputs['Fac']
geo=node('ShaderNodeNewGeometry','world slope');pos=geo.outputs['Position'];nm=geo.outputs['Normal'];sep=node('ShaderNodeSeparateXYZ','exposed slopes');ln.new(nm,sep.inputs[0])
macro=noise_shader(pos,.03,2.5,.65);medium=noise_shader(pos,.42,2.5,.65);fine=noise_shader(pos,3.5,2.3,.7)
stretch=node('ShaderNodeVectorMath','elongated irregular beds');stretch.operation='MULTIPLY';stretch.inputs[1].default_value=(.012,.019,.14);ln.new(pos,stretch.inputs[0]);bands=noise_shader(stretch.outputs[0],1.,2.1,.58)
soil=mix(mapr(macro,.12,.87,0,1),(.155,.09,.044),(.32,.224,.115),'soil brown')
rock=mix(mapr(bands,.27,.75,0,1),(.21,.147,.078),(.58,.50,.36),'chalk/light marl')
slope=mapr(sep.outputs['Z'],.65,.98,1.,0.)
co=mix(slope,soil,rock,'steep exposure');co=mix(mapr(medium,.2,.8,.02,.25),co,(.15,.095,.052),'weathering')
bs=node('ShaderNodeBsdfPrincipled','matte limestone');ln.new(co,bs.inputs['Base Color']);ln.new(mapr(fine,.1,.9,.78,.97),bs.inputs['Roughness']);bs.inputs['Metallic'].default_value=0
cd=node('ShaderNodeCameraData','distance');distance=cd.outputs['View Distance']
bump=node('ShaderNodeBump','coarse rough exposed faces');ln.new(medium,bump.inputs['Height']);bump.inputs['Distance'].default_value=.38;ln.new(mapr(distance,40,1800,.7,.05),bump.inputs['Strength'])
fineb=node('ShaderNodeBump','fine rough stone');ln.new(bump.outputs['Normal'],fineb.inputs['Normal']);ln.new(fine,fineb.inputs['Height']);fineb.inputs['Distance'].default_value=.075;ln.new(mapr(distance,8,450,.7,0),fineb.inputs['Strength']);ln.new(fineb.outputs['Normal'],bs.inputs['Normal'])
out=node('ShaderNodeOutputMaterial','surface');ln.new(bs.outputs['BSDF'],out.inputs['Surface']);me.materials.append(mat)
# Actual low level on elevated left shoulder; look along and across the valley.
deps=bpy.context.evaluated_depsgraph_get();bv=BVHTree.FromObject(o,deps)
xy=(-117.,100.);p=bv.ray_cast((xy[0],xy[1],2000),(0,0,-1),4000)[0];assert p
eye=Vector((xy[0],xy[1],p.z+7.5));target=Vector((145.,870.,80.));direction=(target-eye).normalized()
ca=bpy.data.cameras.new('Shoulder overlook');cam=bpy.data.objects.new('Shoulder overlook',ca);s.collection.objects.link(cam);cam.location=eye;cam.rotation_euler=direction.to_track_quat('-Z','Y').to_euler();ca.type='PERSP';ca.sensor_fit='HORIZONTAL';ca.sensor_width=36;ca.lens=18/math.tan(math.radians(62)/2);ca.clip_start=.2;ca.clip_end=30000;s.camera=cam
# Rough hand-made 3D stones. Each template irregular convex hull, bevel for rounded edges/chips.
stone=bpy.data.materials.new('Irregular weathered stone');stone.use_nodes=True;rn=stone.node_tree.nodes;rl=stone.node_tree.links;rp=rn.get('Principled BSDF');rp.inputs['Roughness'].default_value=.89
rtex=rn.new('ShaderNodeTexNoise');rtex.inputs['Scale'].default_value=5;rtex.inputs['Detail'].default_value=3;rg=rn.new('ShaderNodeNewGeometry');rl.new(rg.outputs['Position'],rtex.inputs['Vector'])
ramp=rn.new('ShaderNodeValToRGB');ramp.color_ramp.elements[0].position=.15;ramp.color_ramp.elements[0].color=(.16,.10,.055,1);ramp.color_ramp.elements[1].position=.86;ramp.color_ramp.elements[1].color=(.55,.45,.29,1);rl.new(rtex.outputs['Fac'],ramp.inputs['Fac']);rl.new(ramp.outputs['Color'],rp.inputs['Base Color'])
rbu=rn.new('ShaderNodeBump');rbu.inputs['Distance'].default_value=.025;rbu.inputs['Strength'].default_value=.5;rl.new(rtex.outputs['Fac'],rbu.inputs['Height']);rl.new(rbu.outputs['Normal'],rp.inputs['Normal'])
temps=[]
for j in range(11):
 bm=bmesh.new();vs=[]
 for k in range(38):
  z0=float(rng.uniform(-1,1));an=float(rng.uniform(0,2*math.pi));r0=math.sqrt(1-z0*z0)*float(rng.uniform(.74,1.09))
  vs.append(bm.verts.new((r0*math.cos(an)*.5,r0*math.sin(an)*.44,z0*float(rng.uniform(.78,1.04))*.31)))
 hull=bmesh.ops.convex_hull(bm,input=vs,use_existing_faces=False);rm=[v for v in hull.get('geom_unused',[])+hull.get('geom_interior',[]) if isinstance(v,bmesh.types.BMVert) and v.is_valid]
 if rm:bmesh.ops.delete(bm,geom=list(set(rm)),context='VERTS')
 bmesh.ops.recalc_face_normals(bm,faces=list(bm.faces))
 try:bmesh.ops.bevel(bm,geom=list(bm.edges),offset=.024,offset_type='OFFSET',segments=2,affect='EDGES',clamp_overlap=True)
 except (RuntimeError,TypeError):pass
 m=bpy.data.meshes.new('Rock shape '+str(j));bm.to_mesh(m);bm.free();m.materials.append(stone);temps.append(m)
forward=Vector((direction.x,direction.y,0)).normalized();rightv=Vector((forward.y,-forward.x,0));rocks=0;placed=[]
for i in range(235):
 rr=float(rng.uniform(5,125));off=float(rng.uniform(-.58,.58)*rr)
 p0=Vector((eye.x,eye.y,0))+rr*forward+off*rightv
 hit,n,_,_=bv.ray_cast((p0.x,p0.y,2000),(0,0,-1),4000)
 if hit is None or n.z<.55:continue
 sz=float(rng.uniform(.35,1.15)) if i>15 else float(rng.uniform(1.1,2.2))
 if any((p0.x-cx)**2+(p0.y-cy)**2<(sz*.95)**2 for cx,cy in placed):continue
 placed.append((p0.x,p0.y));ob=bpy.data.objects.new('Stone '+str(rocks),temps[rocks%len(temps)]);s.collection.objects.link(ob)
 ob.location=hit+Vector((0,0,.13*sz));ob.scale=(sz,sz*float(rng.uniform(.85,1.12)),sz*float(rng.uniform(.82,1.08)));ob.rotation_euler=(float(rng.uniform(-.12,.12)),float(rng.uniform(-.12,.12)),float(rng.uniform(0,2*math.pi)));rocks+=1
# Selected actual foreground outcrops on the left/right border of the intended composition.
# These are separate authored rock masses with real 3D edges, no source mesh.
for ii,(rr,off,sz) in enumerate([(7,-3.6,2.8),(11,-5.7,3.6),(17,-8.2,4.6),(26,-11.7,5.5),(12,5.8,2.3),(24,10.,2.8)]):
 p0=Vector((eye.x,eye.y,0))+rr*forward+off*rightv
 hit,n,_,_=bv.ray_cast((p0.x,p0.y,2000),(0,0,-1),4000)
 if hit is None or n.z<.35:continue
 ob=bpy.data.objects.new('Rock outcrop '+str(ii),temps[ii%len(temps)]);s.collection.objects.link(ob);ob.location=hit+Vector((0,0,.13*sz))
 ob.scale=(sz,sz*.75,sz*.72);ob.rotation_euler=(float(rng.uniform(-.18,.18)),float(rng.uniform(-.18,.18)),float(rng.uniform(0,2*math.pi)));rocks+=1
# Side sunlight, Nishita natural sky.
s.world=bpy.data.worlds.new('Clear dry sky');s.world.use_nodes=True;wn=s.world.node_tree.nodes;wn.clear();sk=wn.new('ShaderNodeTexSky');sk.sky_type='NISHITA';sk.sun_disc=True;sk.sun_size=math.radians(.53);sk.sun_intensity=1;sk.altitude=500;sk.air_density=1;sk.dust_density=.65;sk.ozone_density=1.;sk.sun_elevation=math.radians(33);sk.sun_rotation=math.radians(160)
bg=wn.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1;wo=wn.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sk.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=24 if large else 8;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225
s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=1280 if large else 320;s.render.resolution_y=720 if large else 180;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8;s.render.film_transparent=False;s.render.filepath=str(D/name)
receipt={'authored_geometry_only':True,'terrain_vertices':len(verts),'terrain_triangles':len(faces),'rocks':rocks,'eye':list(eye),'target':list(target),'geometry_extent':[float(xs.min()),float(xs.max()),float(ys.min()),float(ys.max())],'samples':s.cycles.samples,'size':[s.render.resolution_x,s.render.resolution_y],'cpu_threads':2,'no_source_dem':True,'scene_scope':'illustrative arid rockscape, not exact historical or erosion simulation'}
with (D/(name+'.scene.json')).open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True)
receipt.update(elapsed_s=time.monotonic()-t0,image_sha256=hashlib.sha256((D/name).read_bytes()).hexdigest())
with(D/(name+'.result.json')).open('x') as f:json.dump(receipt,f,indent=2)
