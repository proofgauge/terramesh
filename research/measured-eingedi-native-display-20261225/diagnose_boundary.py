import bpy,numpy as np,math,time,json,sys,hashlib
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
HERE=Path(__file__).resolve().parent
SRC=HERE/'actual'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(SRC/'native-display.glb')=='701cf0fb0062ec11727b28965fdaee836255ba37e788da4d8da16af02da464dd'
assert sha(SRC/'geometry.npz')=='893069215470da5456a0c9008d3eec72525ce36672760efb673ededabe98ebe3'
large=('--' in sys.argv and sys.argv[sys.argv.index('--')+1:]==['large']);name='final1280.png' if large else 'prototype.png';assert not (HERE/name).exists()
t0=time.monotonic()
bpy.ops.wm.read_factory_settings(use_empty=True)
s=bpy.context.scene
bpy.ops.import_scene.gltf(filepath=str(SRC/'native-display.glb'))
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
# Actual native contour-selected rim, V3. One camera, no candidate search.
# The former V2 coarse slope hid most gorge. This site is near a true drop
# with an oblique sightline towards the cut head. Same material/light rule.
if not large:
 x,y,az,pitch,h=5900.,-23800.,325.,-5.,110.
 ground=bvh.ray_cast((x,y,10000),(0,0,-1),20000)[0];assert ground
 eye=Vector((x,y,ground.z+h));z,elev=rays(eye,az,pitch);mask=z>0;q=z[mask];eh=elev[mask]
 assert len(q)>0
 p10,p25,p50,p75,p90=map(float,np.percentile(q,[10,25,50,75,90]))
 rows=[{'eye':list(eye),'ground':float(ground.z),'height':h,'az':az,'pitch':pitch,'coverage':float(mask.mean()),'near_fraction_below_500':float((q<500).mean()),'actual_visible_height_p90_minus_p10_m':float(np.percentile(eh,90)-np.percentile(eh,10)),'depth_percentiles':[p10,p25,p50,p75,p90],'depth_grid':z.tolist()}]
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

 result=[]
 for az1 in [325.,345.]:
  row=dict(rows[0]);row['az']=az1
  z,elev=rays(Vector(row['eye']),az1,row['pitch'])
  q=z[z>0]
  result.append(dict(az=az1,screen=edge_screen(row),depth_p10_50_90=np.percentile(q,[10,50,90]).tolist(),near500=float((q<500).mean()),coverage=float((z>0).mean())))
 print('BOUNDARY_ONLY',json.dumps(result))
