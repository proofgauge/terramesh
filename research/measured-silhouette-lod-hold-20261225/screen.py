"""Actual old mesh first-hit and source-native protrusion screen; no render."""
import bpy,numpy as np,json,math,hashlib,subprocess,os,time
from pathlib import Path
from mathutils import Vector
from mathutils.bvhtree import BVHTree
D=Path(__file__).resolve().parent; OLD=D.parent/'terramesh-measured-eingedi-west-extension-private-20261225';S=OLD/'actual'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(S/'west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'
assert sha(S/'geometry.npz')=='e08eb6ce37fee6168e53de9aacc16df5a8602cee7a0ddcce03c2c67f5a2627b3'
assert sha(OLD/'fixed-camera.json')=='50f4322d8685ef3bbc3f54580a9625150283fdce5044e02b380ff58a627ff430'
assert sha(OLD/'prototype.png')=='6453182b3c701622cde1c218e0512f4968f080252eb5e37ba0023800210233de'
t=time.monotonic();bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=str(S/'west-display.glb'));[o]=[o for o in bpy.context.scene.objects if o.type=='MESH']
g=np.load(S/'geometry.npz');V=g['V_world'];F=g['F']
a=np.empty(V.size,np.float32);o.data.vertices.foreach_get('co',a);assert np.array_equal(a.reshape(-1,3),V)
a=np.empty(F.size,np.int32);o.data.loops.foreach_get('vertex_index',a);assert np.array_equal(a.reshape(-1,3),F)
bv=BVHTree.FromObject(o,bpy.context.evaluated_depsgraph_get())
cam=json.loads((OLD/'fixed-camera.json').read_text());eye=Vector(cam['eye']);az,p=map(math.radians,(cam['az'],cam['pitch']))
f=Vector((math.sin(az)*math.cos(p),math.cos(az)*math.cos(p),math.sin(p)));rot=f.to_track_quat('-Z','Y');r=rot@Vector((1,0,0));u=rot@Vector((0,1,0))
hor=math.tan(math.radians(42)/2);ver=hor*9/16
dep=np.full((180,320),-1.,float);fi=np.full((180,320),-1,np.int32)
for y in range(180):
 for x in range(320):
  v=(f+((x+.5)/160-1)*hor*r+((y+.5)/90-1)*ver*u).normalized()
  hit,n,i,z=bv.ray_cast(eye,v,100000)
  if hit is not None:dep[y,x]=float(z);fi[y,x]=int(i)
np.savez(D/'old-screen.npz',depth=dep,face=fi,eye=np.array(eye,float),basis=np.asarray([r,u,f],float))
env=os.environ.copy();env.update(PROJ_NETWORK='OFF',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
subprocess.run(['/usr/bin/python3','-B',str(D/'project.py')],check=True,env=env,timeout=30)
c=np.load(D/'candidates.npz');P=c['P'];cell=c['cells'];col=c['column'];seen=np.zeros(len(P),bool);delta=np.full(len(P),np.nan)
for j,v in enumerate(P):
 d=Vector(v)-eye;dist=d.length
 hit,n,i,z=bv.ray_cast(eye,d.normalized(),100000)
 if hit is None:seen[j]=True
 else:
  delta[j]=float(z-dist);seen[j]=delta[j]>=30
rc={tuple(map(int,q)) for q in cell[seen]};groups=[];unseen=set(rc)
while unseen:
 q=min(unseen);unseen.remove(q);part={q};front=[q]
 while front:
  a,b=front.pop()
  for z in ((a-8,b),(a+8,b),(a,b-8),(a,b+8)):
   if z in unseen:unseen.remove(z);part.add(z);front.append(z)
 indices=np.array([j for j in np.flatnonzero(seen) if tuple(cell[j]) in part],int)
 xs=sorted(set(map(int,col[indices])));runs=[];cur=[]
 for x in xs:
  if cur and x!=cur[-1]+1:runs.append(cur);cur=[]
  cur.append(x)
 if cur:runs.append(cur)
 length=max(map(len,runs),default=0)
 groups.append(dict(cells=sorted(part),witnesses=len(indices),max_consecutive_columns=length,columns=xs,delta_y_max_px=float(c['dy'][indices].max())))
selection=sorted(q for a in groups if a['max_consecutive_columns']>=4 for q in a['cells'])
pass_=0<len(selection)<=256
out={**json.loads((D/'projection-receipt.json').read_text()),'exact_old_import_pass':True,'actual_old_ray_count':int(dep.size),'native_candidate_actual_ray_count':len(P),'old_occluded_or_not_beyond_30m':int((~seen).sum()),'positive_potential_exposure':int(seen.sum()),'max_native_upward_px':float(c['dy'].max()) if len(P) else None,'groups':groups,'selected_cells':selection,'selected_count':len(selection),'gate':'PASS' if pass_ else 'HOLD','reason':'qualified discrete source-adjacent continuous columns' if pass_ else 'no >=4 consecutive exposed columns in same connected source cell component or >256 cells cap','negative_depressions_not_screened':True,'old_depth_grid_sample_not_full_native_visibility_proof':True,'elapsed_s':time.monotonic()-t}
np.savez(D/'visibility.npz',seen=seen,old_range_minus_native=delta)
(D/'screen-receipt.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
