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
 width=float(cliff.uniform(5.5,12));depth=float(cliff.uniform(1.6,5.8));channel([p0,p1,p2,p3],width,depth)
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
warped=.40*ss((u+.4*f0)/108)+.36*ss((u-115+.55*f1)/84)+.24*ss((u-210+.5*f2)/115)
H+=amp*fract*(warped-banks)
# V7 right wall only: a field of discontinuous peeled rib/slab fronts. Narrow shallow fissures
# replace deep shadow holes; actual surface relief creates chipped planes with irregular widths.
# Not a shadow texture. Original ground slope/view/light/material unchanged.
peel_rng=np.random.default_rng(2026122507)
peel=np.zeros_like(H)
for k in range(92):
 yj=float(peel_rng.uniform(-240,2350));xc=float(center(yj)+peel_rng.uniform(105,355))
 L=float(peel_rng.uniform(12,48));W=float(peel_rng.uniform(6,21));ht=float(peel_rng.uniform(2.5,7.8))
 ang=float(peel_rng.uniform(-.55,.55));ca0,sa0=math.cos(ang),math.sin(ang)
 pad=L+W+3
 x0=max(0,np.searchsorted(xs,xc-pad)-1);x1=min(nx,np.searchsorted(xs,xc+pad)+1)
 y0=max(0,np.searchsorted(ys,yj-pad)-1);y1=min(ny,np.searchsorted(ys,yj+pad)+1)
 if x1<=x0 or y1<=y0:continue
 xx=X[y0:y1,x0:x1]-xc;yy=Y[y0:y1,x0:x1]-yj
 a0=ca0*xx+sa0*yy;b0=-sa0*xx+ca0*yy
 edge=ss((L-np.abs(a0))/float(peel_rng.uniform(3.5,8.5)))*ss((W-np.abs(b0))/float(peel_rng.uniform(3.0,6.5)))
 # fractured tapered tabular surface; lower part irregularly detached from adjacent slabs
 tilt=.68+.32*ss((a0+L)/(2*L));chip=1-.24*ss((b0+.06*a0-.2*W)/(max(3.,W*.35)))
 value=ht*edge*tilt*chip
 peel[y0:y1,x0:x1]=np.maximum(peel[y0:y1,x0:x1],value)
H+=fract*peel

H+=(noise(18)*2.4+noise(7)*.95)*banks + noise(37)*.32
# Actual jagged irregular rock edges only on steep faces; not globally roughened hills.
sy,sx=np.gradient(H,ys,xs); steep=ss((np.hypot(sx,sy)-.36)/.6)
H+=(noise(23)*2.8+noise(10)*1.6)*steep
# V6: additional irregular, staggered FAR ridge masses only. The close canyon, wall, ground and stones
# stay from V5; these actual terrain surface forms are not copied and do not alter the camera.
far_rng=np.random.default_rng(2026122506)
farwarp=noise(240,far_rng)
farrelief=np.zeros_like(H)
for j,(cx,cy,h,rx,wy,phase) in enumerate([(-330,2980,165,830,500,.2),(450,4780,240,1200,780,1.6),(-280,7500,310,1750,1050,2.8)]):
 xx=(X-cx)/rx
 # Irregular ridgeline paths, different widths on facing/back slopes. Broad compact masses rather than repeated dunes.
 crest=cy+115*np.sin((X-cx)/390+phase)+62*np.sin((X-cx)/155+phase*1.6)+55*farwarp
 width=wy*(1+.23*np.sin((X-cx)/510+phase)+.12*farwarp)*np.where(Y<crest,.66,1.25)
 yy=(Y-crest)/width
 longitudinal=np.maximum(0,1-xx*xx)**2
 across=np.maximum(0,1-yy*yy)**2
 flank=ss((np.abs(X-center(Y))-85)/190)
 individual=h*longitudinal*across*flank*(.77+.16*np.sin((X-cx)/270+phase)+.10*farwarp)
 farrelief+=individual*ss((Y-2000)/380)
H+=farrelief
# V9 actual bedrock footing and talus apron on the right wall alone. The discontinuous shelves
# are authored rock geometry, not a painted stripe or pasted reference. Each blends into the ground.
talus_rng=np.random.default_rng(2026122509)
talus=np.zeros_like(H);bedrock=np.zeros_like(H);shelf_seeds=[]
for yj0 in (-250,-93,38,190,302,480,630,812,935,1103,1270,1410,1620,1782,1940,2160,2325,2540,2775,2950,3210):
 yj=float(yj0+talus_rng.uniform(-45,45));length=float(talus_rng.uniform(36,95));low=float(talus_rng.uniform(-34,-8));pk=float(talus_rng.uniform(22,48));high=float(talus_rng.uniform(82,138));height=float(talus_rng.uniform(3.8,12.0))
 phase=float(talus_rng.uniform(0,2*math.pi));du=d-w0+7*np.sin(Y/31+phase)+4*np.sin(Y/14+2*phase)
 longitudinal=ss((length-np.abs(Y-yj))/float(talus_rng.uniform(10,24)))
 cross=np.where(du<pk,ss((du-low)/(pk-low)),ss((high-du)/(high-pk)))
 footprint=longitudinal*cross*(q>0)
 chunk=height*footprint*(.78+.22*ss((du-pk+16)/31))
 talus=np.maximum(talus,chunk)
 bedrock=np.maximum(bedrock,footprint*ss((du-low)/24))
 shelf_seeds.append((yj,length,low,pk,high,height))
# Uneven actual exposed shelf edges and shallow rubble texture at metre scale only within the apron.
talus+=bedrock*(noise(13,talus_rng)*1.2+noise(6,talus_rng)*.55)
H+=talus
# Mesh topology over whole continuous domain, actual geometry not material fake.
verts=np.column_stack((X.ravel(),Y.ravel(),H.ravel())).astype(np.float32)
idx=np.arange(nx*ny,dtype=np.int32).reshape(ny,nx);a=idx[:-1,:-1].ravel();b=idx[:-1,1:].ravel();d0=idx[1:,:-1].ravel();z=idx[1:,1:].ravel()
faces=np.empty((2*len(a),3),np.int32);faces[::2]=np.column_stack((a,b,z));faces[1::2]=np.column_stack((a,z,d0))
me=bpy.data.meshes.new('Independent wadi relief');me.vertices.add(len(verts));me.vertices.foreach_set('co',verts.ravel());me.loops.add(len(faces)*3);me.loops.foreach_set('vertex_index',faces.ravel());me.polygons.add(len(faces));me.polygons.foreach_set('loop_start',np.arange(len(faces),dtype=np.int32)*3);me.polygons.foreach_set('loop_total',np.full(len(faces),3,np.int32));me.polygons.foreach_set('use_smooth',np.ones(len(faces),bool));me.update(calc_edges=True)
o=bpy.data.objects.new('Authored layered ravines and rock hills',me);s.collection.objects.link(o)
exposure_attr=me.attributes.new('bedrock_footing',type='FLOAT',domain='POINT');exposure_attr.data.foreach_set('value',np.ascontiguousarray(bedrock,dtype=np.float32).ravel())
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
ba=node('ShaderNodeAttribute','actual exposed bedrock footing mask');ba.attribute_name='bedrock_footing';mx=node('ShaderNodeMath','same wall rock material exposed at apron');mx.operation='MAXIMUM';ln.new(slope,mx.inputs[0]);ln.new(ba.outputs['Fac'],mx.inputs[1]);co=mix(mx.outputs[0],soil,rock,'steep or actual rock shelf');co=mix(mapr(medium,.2,.8,.02,.25),co,(.15,.095,.052),'weathering')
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
# V5 only rock population, shape, surface palette and terrain contact. Terrain, camera and sun unchanged.
from mathutils import Quaternion
rrng=np.random.default_rng(2026122505)
palettes=[((.16,.108,.062),(.46,.37,.245)),((.22,.18,.13),(.61,.55,.43)),((.09,.075,.058),(.31,.25,.17)),
          ((.13,.11,.09),(.44,.40,.34)),((.23,.125,.076),(.48,.30,.17)),((.24,.18,.115),(.69,.57,.39))]
rockmats=[]
for mindex,(lo,hi) in enumerate(palettes):
 stone=bpy.data.materials.new('Weathered stone '+str(mindex));stone.use_nodes=True
 rn=stone.node_tree.nodes;rl=stone.node_tree.links;rp=rn.get('Principled BSDF');rp.inputs['Roughness'].default_value=.88;rp.inputs['Metallic'].default_value=0.
 tex=rn.new('ShaderNodeTexNoise');tex.inputs['Scale'].default_value=4.5;tex.inputs['Detail'].default_value=3.3;tex.inputs['Roughness'].default_value=.68
 geo=rn.new('ShaderNodeNewGeometry');rl.new(geo.outputs['Position'],tex.inputs['Vector'])
 ramp=rn.new('ShaderNodeValToRGB');ramp.color_ramp.elements[0].position=.12;ramp.color_ramp.elements[0].color=(*lo,1);ramp.color_ramp.elements[1].position=.85;ramp.color_ramp.elements[1].color=(*hi,1)
 rl.new(tex.outputs['Fac'],ramp.inputs['Fac'])
 uv=rn.new('ShaderNodeTexCoord');sep0=rn.new('ShaderNodeSeparateXYZ');rl.new(uv.outputs['Generated'],sep0.inputs[0]);dust=rn.new('ShaderNodeMapRange');dust.clamp=True;dust.interpolation_type='SMOOTHSTEP'
 dust.inputs['From Min'].default_value=0.;dust.inputs['From Max'].default_value=.34;dust.inputs['To Min'].default_value=.52;dust.inputs['To Max'].default_value=0.;rl.new(sep0.outputs['Z'],dust.inputs['Value'])
 mix0=rn.new('ShaderNodeMixRGB');rl.new(dust.outputs['Result'],mix0.inputs[0]);rl.new(ramp.outputs['Color'],mix0.inputs[1]);mix0.inputs[2].default_value=(.23,.15,.085,1);rl.new(mix0.outputs[0],rp.inputs['Base Color'])
 bu=rn.new('ShaderNodeBump');bu.inputs['Distance'].default_value=.017;bu.inputs['Strength'].default_value=.50;rl.new(tex.outputs['Fac'],bu.inputs['Height']);rl.new(bu.outputs['Normal'],rp.inputs['Normal'])
 rockmats.append(stone)

templates=[]
# Displaced ellipsoids with partly rounded surfaces and an independently clipped facet.
for j in range(12):
 bm=bmesh.new();bmesh.ops.create_icosphere(bm,subdivisions=3,radius=1.0)
 phases=rrng.uniform(0,2*math.pi,4)
 axes=np.array([.51,float(rrng.uniform(.32,.47)),float(rrng.uniform(.23,.38))])
 direction0=Vector((float(rrng.normal()),float(rrng.normal()),float(rrng.uniform(.1,1)))).normalized()
 plane=float(rrng.uniform(.22,.39))
 for v in bm.verts:
  u=np.asarray(v.co,dtype=float);u/=np.linalg.norm(u)
  factor=1+.085*math.sin(4.1*u[0]+3.2*u[1]+phases[0])+.067*math.sin(3.3*u[2]-4.3*u[1]+phases[1])+.035*math.sin(8.7*u[0]+5.1*u[2]+phases[2])
  p=Vector(tuple(u*axes*factor));q=p.dot(direction0)
  # a single broken/chipped planar facet on most templates
  if j%4!=0 and q>plane:p-=direction0*(q-plane)
  # weathered flat underside, not a perfect sphere
  p.z=max(p.z,-axes[2]*.78);v.co=p
 bmesh.ops.recalc_face_normals(bm,faces=list(bm.faces))
 for face in bm.faces:
  clipped=(j%4!=0 and all(abs(v.co.dot(direction0)-plane)<.0005 for v in face.verts))
  face.smooth=not clipped;face.material_index=1 if clipped else 0
 m=bpy.data.meshes.new('Subrounded chipped stone '+str(j));bm.to_mesh(m);bm.free();m.materials.append(rockmats[j%6]);m.materials.append(rockmats[(j+1)%6]);templates.append(m)
# Actual stratified larger stones: irregular rounded ring profiles, shallow physical seam and chipped cap.
# One coherent surface, no floating stacked plates.
for j in range(4):
 n=28;v=[];f=[];mi=[]
 levels=[-.29,-.23,-.12,-.065,-.025,.018,.068,.15,.235,.285]
 radii=[.57,.83,.97,.93,.85,.94,.96,.84,.62,.34]
 phase=float(rrng.uniform(0,2*math.pi));stretch=float(rrng.uniform(.33,.46))
 for k,(z,rad) in enumerate(zip(levels,radii)):
  for i in range(n):
   T=2*math.pi*i/n
   wob=1+.095*math.sin(3*T+phase)+.05*math.sin(6*T+.7*phase)+.032*math.sin(11*T+phase)
   v.append((.54*rad*wob*math.cos(T)+.05*z,.0+stretch*rad*wob*math.sin(T)-.045*z,z+.025*math.sin(T+phase)+.014*math.sin(3*T+phase)))
 for k in range(len(levels)-1):
  for i in range(n):
   a=k*n+i;b=k*n+(i+1)%n;c=(k+1)*n+(i+1)%n;d=(k+1)*n+i;f.append((a,b,c,d));mi.append(1 if k in (3,4) else 0)
 bot=len(v);v.append((0,0,-.30));top=len(v);v.append((.01,-.01,.288))
 for i in range(n):
  f.append((bot,(i+1)%n,i));mi.append(0);f.append((top,(len(levels)-1)*n+i,(len(levels)-1)*n+(i+1)%n));mi.append(0)
 m=bpy.data.meshes.new('Layered broken boulder '+str(j));m.from_pydata(v,[],f);m.update();m.materials.append(rockmats[(j+1)%6]);m.materials.append(rockmats[3])
 for p0,i0 in zip(m.polygons,mi):p0.material_index=i0;p0.use_smooth=True
 templates.append(m)
# Stable ground contact: align rounded stone up with actual slope normal, then sample the actual
# terrain under a set of lower shell vertices; embed the bottom, not a centre-only floating placement.
forward=Vector((direction.x,direction.y,0)).normalized();rightv=Vector((forward.y,-forward.x,0))
placed=[];rocks=0;rock_receipt={'large_layered':0,'rounded':0,'gravel':0,'contact_rejected':0}
def putstone(rr,off,sz,layered=False):
 global rocks
 p0=Vector((eye.x,eye.y,0))+rr*forward+off*rightv
 hit,n,_,_=bv.ray_cast((p0.x,p0.y,2000),(0,0,-1),4000)
 if hit is None or n.z<.40:return False
 if any((p0.x-cx)**2+(p0.y-cy)**2 < (.55*(sz+old))**2 for cx,cy,old in placed):return False
 idx=int(rrng.integers(12,16) if layered else rrng.integers(0,12));m=templates[idx]
 q=n.to_track_quat('Z','Y')@Quaternion((0,0,1),float(rrng.uniform(0,2*math.pi)))
 scale=Vector((sz,sz*float(rrng.uniform(.86,1.14)),sz*float(rrng.uniform(.86,1.12))))
 coords=np.array([tuple(v.co) for v in m.vertices]);low=np.argsort(coords[:,2])[:max(12,int(len(coords)*.28))]
 if len(low)>26:low=low[np.linspace(0,len(low)-1,26).astype(int)]
 relative=[q@Vector(tuple(row*scale)) for row in coords];needs=[]
 for k in low:
  v0=relative[int(k)];p1,_,_,_=bv.ray_cast((hit.x+v0.x,hit.y+v0.y,2000),(0,0,-1),4000)
  if p1 is not None:needs.append(float(p1.z-v0.z))
 if len(needs)<8:rock_receipt['contact_rejected']+=1;return False
 z0=float(np.quantile(needs,.32))-.065*sz
 # Ensure most tested support shell lies in actual ground; visible upper volume retained.
 if not (max(v.z for v in relative)+z0>hit.z+.08*sz and np.mean(np.array(needs)>=z0)>=.5):
  rock_receipt['contact_rejected']+=1;return False
 ob=bpy.data.objects.new('Naturally seated stone '+str(rocks),m);s.collection.objects.link(ob);ob.location=(hit.x,hit.y,z0);ob.rotation_mode='QUATERNION';ob.rotation_quaternion=q;ob.scale=scale
 placed.append((hit.x,hit.y,sz));rocks+=1
 rock_receipt['large_layered' if layered else 'gravel' if sz<.34 else 'rounded']+=1
 return True
# Sparse prominent layered outcrops at edges; many open stretches of ground retained.
for rr,off,sz in [(7,-3.6,2.65),(16,-7.8,3.75),(27,-11.9,4.7),(12,5.8,1.85),(29,13.,2.35)]:
 putstone(rr,off,sz,True)
# Unequal gravel groups and clear areas, not even scatter. Small rocks around a handful of larger members.
clusters=[(10,-4.8,1.8,20),(16,4.6,2.7,19),(28,-9.5,4.2,17),(38,7.,4.5,20),(55,-13,6.5,15),(76,11.,5.5,14),(99,-24,7.,17),(120,25,8.,13)]
for rr,off,rad,count in clusters:
 for ii in range(count):
  t=rr+float(rrng.normal(0,rad*.55));o0=off+float(rrng.normal(0,rad*.45))
  if t<3:continue
  sz=float(rrng.uniform(.15,.37) if ii%3==0 else rrng.uniform(.40,.97))
  putstone(t,o0,sz)
for jj in range(28):
 t=float(rrng.uniform(13,135));o0=float(rrng.uniform(-.49,.49)*t);putstone(t,o0,float(rrng.uniform(.5,1.16)))
# Attached angular debris from the wall: larger fragments near the rock foot, smaller/sparser
# toward the valley centre. Separate physical rocks on terrain, no imported asset or source shape.
talus_templates=[]
for j in range(7):
 bm=bmesh.new();vs=[]
 for i in range(24):
  z=float(talus_rng.uniform(-1,1));ang=float(talus_rng.uniform(0,2*math.pi));r=math.sqrt(1-z*z)*float(talus_rng.uniform(.76,1.1))
  vs.append(bm.verts.new((.54*r*math.cos(ang),.39*r*math.sin(ang),.31*z*float(talus_rng.uniform(.78,1.1)))))
 h=bmesh.ops.convex_hull(bm,input=vs,use_existing_faces=False);unused=[v for v in h.get('geom_unused',[])+h.get('geom_interior',[]) if isinstance(v,bmesh.types.BMVert) and v.is_valid]
 if unused:bmesh.ops.delete(bm,geom=list(set(unused)),context='VERTS')
 bmesh.ops.recalc_face_normals(bm,faces=list(bm.faces))
 try:bmesh.ops.bevel(bm,geom=list(bm.edges),offset=.018,offset_type='OFFSET',segments=1,affect='EDGES',clamp_overlap=True)
 except (RuntimeError,TypeError):pass
 for face in bm.faces:face.smooth=False
 m=bpy.data.meshes.new('Broken angular talus '+str(j));bm.to_mesh(m);bm.free();m.materials.append(rockmats[(j+1)%6]);talus_templates.append(m)
talus_count=0;talus_placed=[];talus_rejected=0
for yj,length,low,pk,high,height in shelf_seeds:
 for i in range(int(talus_rng.integers(12,24))):
  pfrac=float(talus_rng.beta(1.8,2.1));dy=float(talus_rng.normal(0,length*.38));y0=yj+dy
  # A sparse taper from wall toe outwards: smaller pieces and less dense near centre.
  if pfrac>.78 and talus_rng.random()<.6:continue
  ux=105-137*pfrac
  x0=float(center(y0)+43+18*math.sin(y0/510)+ux+talus_rng.uniform(-7,7))
  sz=float(.35+(1-pfrac)**1.45*talus_rng.uniform(2.5,10.5))
  if any((x0-a)**2+(y0-b)**2<(.60*(sz+c))**2 for a,b,c in talus_placed):continue
  hit,n,_,_=bv.ray_cast((x0,y0,2000),(0,0,-1),4000)
  if hit is None or n.z<.38:continue
  m=talus_templates[int(talus_rng.integers(7))];sc=Vector((sz,sz*float(talus_rng.uniform(.78,1.12)),sz*float(talus_rng.uniform(.78,1.20))))
  rot=n.to_track_quat('Z','Y')@Quaternion((0,0,1),float(talus_rng.uniform(0,2*math.pi)))
  coords=np.array([tuple(v.co) for v in m.vertices]);relative=[rot@Vector(tuple(v0*sc)) for v0 in coords];inds=np.argsort(coords[:,2])[:max(10,int(len(coords)*.33))]
  need=[]
  for k in inds:
   v0=relative[int(k)];p1,_,_,_=bv.ray_cast((hit.x+v0.x,hit.y+v0.y,2000),(0,0,-1),4000)
   if p1 is not None:need.append(float(p1.z-v0.z))
  if len(need)<6:talus_rejected+=1;continue
  z0=float(np.quantile(need,.28))-.09*sz
  if max(v0.z for v0 in relative)+z0<=hit.z+.06*sz:talus_rejected+=1;continue
  ob=bpy.data.objects.new('Wall fall fragment '+str(talus_count),m);s.collection.objects.link(ob);ob.location=(hit.x,hit.y,z0);ob.rotation_mode='QUATERNION';ob.rotation_quaternion=rot;ob.scale=sc
  talus_placed.append((hit.x,hit.y,sz));talus_count+=1
# V8 camera-only variant. All V7 terrain, lighting, and actual foreground rock objects from old camera remain.
newxy=(-610.,200.)
newp=bv.ray_cast((newxy[0],newxy[1],2000),(0,0,-1),4000)[0];assert newp
eye=Vector((newxy[0],newxy[1],newp.z+16.0))
target=Vector((450.,2800.,120.));direction=(target-eye).normalized()
cam.location=eye;cam.rotation_euler=direction.to_track_quat('-Z','Y').to_euler();ca.lens=18/math.tan(math.radians(62)/2)
# Side sunlight, Nishita natural sky.
s.world=bpy.data.worlds.new('Clear dry sky');s.world.use_nodes=True;wn=s.world.node_tree.nodes;wn.clear();sk=wn.new('ShaderNodeTexSky');sk.sky_type='NISHITA';sk.sun_disc=True;sk.sun_size=math.radians(.53);sk.sun_intensity=1;sk.altitude=500;sk.air_density=1;sk.dust_density=.65;sk.ozone_density=1.;sk.sun_elevation=math.radians(33);sk.sun_rotation=math.radians(160)
bg=wn.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1;wo=wn.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sk.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],wo.inputs['Surface'])
s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=24 if large else 8;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225
s.render.threads_mode='FIXED';s.render.threads=2;s.render.resolution_x=1280 if large else 320;s.render.resolution_y=720 if large else 180;s.render.resolution_percentage=100;s.render.image_settings.file_format='PNG';s.render.image_settings.color_mode='RGB';s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-3.8;s.render.film_transparent=False;s.render.filepath=str(D/name)
receipt={'authored_geometry_only':True,'terrain_vertices':len(verts),'terrain_triangles':len(faces),'rocks':rocks,'rock_population':rock_receipt,'talus_rocks':talus_count,'talus_contact_rejected':talus_rejected,'talus_shelves':len(shelf_seeds),'eye':list(eye),'target':list(target),'geometry_extent':[float(xs.min()),float(xs.max()),float(ys.min()),float(ys.max())],'samples':s.cycles.samples,'size':[s.render.resolution_x,s.render.resolution_y],'cpu_threads':2,'no_source_dem':True,'scene_scope':'illustrative arid rockscape, not exact historical or erosion simulation'}
with (D/(name+'.scene.json')).open('x') as f:json.dump(receipt,f,indent=2)
bpy.ops.render.render(write_still=True)
receipt.update(elapsed_s=time.monotonic()-t0,image_sha256=hashlib.sha256((D/name).read_bytes()).hexdigest())
with(D/(name+'.result.json')).open('x') as f:json.dump(receipt,f,indent=2)
