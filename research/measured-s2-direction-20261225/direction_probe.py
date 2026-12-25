"""Read-only direct cosine / finite-mesh shadow potential. No render."""
import pathlib as P,sys,hashlib,json,time,math
import numpy as np,bpy
from mathutils.bvhtree import BVHTree
D=P.Path(__file__).resolve().parent;ROOT=D.parent;S=ROOT/'terramesh-measured-scenic-s1-adapter-private-20261225';G=ROOT/'terramesh-measured-geodetic-g1-private-20261225/actual';C=ROOT/'terramesh-measured-scenic-s1-private-20261225/geometry-actual'
def sha(p):return hashlib.sha256(P.Path(p).read_bytes()).hexdigest()
def req(a,m):
 if not bool(a):raise RuntimeError(m)
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2,allow_nan=False)
t=time.monotonic();req(bpy.app.version==(4,3,2),'fixed Blender read-only')
for p,h in [(G/'geometry.npz','adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'),(G/'enu-display.glb','a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'),(S/'render-actual/high-passes.npz','dfb5296e5c1d3a1a9a8f5db0c8ce6a4b28e15fd4032a076db999924b531c68a0'),(S/'render-actual/low-passes.npz','a050ceb17703cb7333ca6324d827a6985ec6c1c80239e52b584b4e7f344b2f28'),(S/'render-preflight/setup-receipt.json','e567deaf9f7205be363f0b3cc79479182a29dd4a1f0c622b30b766e2375229c9'),(C/'CAMERA-RECEIPT.json','9e474f4f669d60289b63adf528c988f074c21b4f0eef31a4ea5280210374ce15')]:req(sha(p)==h,'immutable source '+p.name)
g=np.load(G/'geometry.npz');V=g['V_world'];F=g['F'];Ng=g['N_glb'];N=np.column_stack((Ng[:,0],-Ng[:,2],Ng[:,1])).astype(float);R=g['R_ENU']
rec=json.loads((C/'CAMERA-RECEIPT.json').read_text());sol=rec['solar'];lo,la=map(math.radians,sol['center_lonlat'])
s,c=math.sin(lo),math.cos(lo);p,q=math.sin(la),math.cos(la);Rc=np.array([[-s,c,0],[-p*c,-p*s,q],[q*c,q*s,p]])
alt=math.asin(sol['center_true_ENU'][2]);desired=R@Rc.T@np.array([0.,-math.cos(alt),math.sin(alt)])
az=float(np.float32(math.atan2(desired[0],desired[1])%(2*math.pi)));el=float(np.float32(math.asin(desired[2])))
new=np.array([math.sin(az)*math.cos(el),math.cos(az)*math.cos(el),math.sin(el)])
old=np.array(json.loads((S/'render-preflight/setup-receipt.json').read_text())['settings']['sun_readback'])
req(abs(np.linalg.norm(new)-1)<1e-12 and abs(np.linalg.norm(old)-1)<1e-12,'unit old/new sun')
sun_info=dict(old_actual=old.tolist(),new_center_true_az_deg=180.,same_center_true_alt_deg=math.degrees(alt),local_noon_declination_deg=math.degrees(la+alt-math.pi/2),new_desired_common_ENU=desired.tolist(),new_expected_shader_common_ENU=new.tolist(),new_expected_sun_rotation_rad=az,new_expected_sun_elevation_rad=el,new_common_az_deg=math.degrees(az)%360,new_common_alt_deg=math.degrees(el),source_camera_to_sun_horizontal_angle_deg_low=[math.degrees(math.acos(-old[0]/np.linalg.norm(old[:2]))),math.degrees(math.acos(-new[0]/np.linalg.norm(new[:2])))])
bpy.ops.wm.read_factory_settings(use_empty=True);bpy.ops.import_scene.gltf(filepath=str(G/'enu-display.glb'));oo=[x for x in bpy.context.scene.objects if x.type=='MESH'];req(len(oo)==1,'one actual source mesh');o=oo[0];m=o.data
ww=np.empty(3*len(m.vertices),np.float32);m.vertices.foreach_get('co',ww);req(np.array_equal(ww.reshape(V.shape),V) and np.array_equal(np.array(o.matrix_world,float),np.eye(4)),'exact actual source world V')
m.calc_loop_triangles();fi=np.empty(3*len(m.loop_triangles),np.int32);m.loop_triangles.foreach_get('vertices',fi);fi=fi.reshape(F.shape)
canon=lambda a:np.take_along_axis(a,(np.argmin(a,axis=1)[:,None]+np.arange(3)[None,:])%3,axis=1)
req(np.array_equal(canon(fi),canon(F)),'actual oriented face same IDs')
bv=BVHTree.FromObject(o,bpy.context.evaluated_depsgraph_get())
def stat(x):
 v=np.quantile(x,[0,.10,.50,.90,1]);return dict(n=len(x),min=float(v[0]),p10=float(v[1]),p50=float(v[2]),p90=float(v[3]),max=float(v[4]),spread_p90_p10=float(v[3]-v[1]),stop_p90_p10=float(math.log2(v[3]/v[1])) if v[1]>0 else None)
reports=[];raw={}
for name in ('high','low'):
 d=np.load(S/'render-actual'/(name+'-passes.npz'));mask=d['stable_ground']&(d['index']==1);face=d['stable_face_ids'];first=d['stable_first_hit'];req(len(face)==np.count_nonzero(mask) and np.all((face>=0)&(face<len(F))),'actual stable source ID map')
 tri=V[F[face]].astype(float);e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0];a=np.sum(e1*e1,axis=1);b=np.sum(e2*e2,axis=1);c=np.sum(e1*e2,axis=1);det=a*b-c*c;req(np.all(det>0),'source triangles')
 g1=(b[:,None]*e1-c[:,None]*e2)/det[:,None];g2=(a[:,None]*e2-c[:,None]*e1)/det[:,None];dp=first-tri[:,0];w1=np.sum(dp*g1,axis=1);w2=np.sum(dp*g2,axis=1);w=np.column_stack((1-w1-w2,w1,w2))
 pos=np.einsum('fi,fij->fj',w,tri);req(float(np.max(np.linalg.norm(first-pos,axis=1)))<.02 and np.min(w)>-1e-3,'actual BVH projected source face position')
 normals=np.einsum('fi,fij->fj',w,N[F[face]]);normals/=np.linalg.norm(normals,axis=1)[:,None]
 gn=np.cross(e1,e2);gn/=np.linalg.norm(gn,axis=1)[:,None];req(np.all(np.sum(gn*normals,axis=1)>0),'source shading same face hemisphere')
 off=.02+4*np.max(np.spacing(np.abs(pos.astype(np.float32))),axis=1).astype(float);orig=pos+off[:,None]*gn
 data=[]
 for tag,L in [('old',old),('new',new)]:
  sc=np.clip(normals@L,0,1);gc=gn@L;front=gc>0
  hit=np.full(len(face),-1,np.int32);dist=np.full(len(face),np.nan);amb=np.zeros(len(face),bool)
  for i in np.flatnonzero(front):
   loc,no,j,distance=bv.ray_cast(tuple(orig[i]),tuple(L),100000.)
   if loc is not None:
    hit[i]=j;dist[i]=distance;amb[i]=(j==face[i] or distance<=off[i])
  vis=front&(hit<0);direct=sc*vis;raw[name+'_'+tag+'_direct']=direct;raw[name+'_'+tag+'_ambiguous']=amb;raw[name+'_'+tag+'_face_hit']=hit;raw[name+'_'+tag+'_shadow_distance']=dist
  data.append(dict(tag=tag,cosine=stat(sc),source_nonpositive_count=int(np.count_nonzero(sc==0)),geom_backface=int(np.count_nonzero(~front)),finite_mesh_cast_shadow=int(np.count_nonzero((hit>=0)&~amb)),ambiguous=int(amb.sum()),ambiguous_fraction=float(np.mean(amb)),direct_shadow_fraction=float(np.mean(direct[~amb]==0))))
 raw[name+'_source_normals']=normals;raw[name+'_source_face_ids']=face;raw[name+'_source_positions']=pos;raw[name+'_offset_m']=off
 common=~(raw[name+'_old_ambiguous']|raw[name+'_new_ambiguous'])
 # Common stable depth-contiguous adjacency audit.
 pm=np.full(mask.shape,-1,np.int32);pm[mask]=np.arange(len(face));pairs=[];distmap=np.linalg.norm(pos-np.array(next(x for x in rec['cameras'] if x['name']==name)['eye']),axis=1)
 for a,b in [(pm[:,:-1],pm[:,1:]),(pm[:-1,:],pm[1:,:])]:
  valid=(a>=0)&(b>=0);i=a[valid];j=b[valid];k=common[i]&common[j]&(np.abs(distmap[i]-distmap[j])<=np.maximum(20,.02*np.minimum(distmap[i],distmap[j])));pairs.append(np.column_stack((i[k],j[k])))
 ij=np.concatenate(pairs)
 for it in data:
  x=raw[name+'_'+it['tag']+'_direct'];it['visible_direct_common']=stat(x[common]);it['common_shadow_fraction']=float(np.mean(x[common]==0));it['adjacent_pairs']=len(ij);it['adjacent_abs_delta_p50_p90']=np.quantile(np.abs(x[ij[:,0]]-x[ij[:,1]]),[.5,.9]).tolist() if len(ij) else None
 a,b=data;va=a['visible_direct_common'];vb=b['visible_direct_common']
 spread=vb['spread_p90_p10']-va['spread_p90_p10'];stop=None if va['stop_p90_p10'] is None or vb['stop_p90_p10'] is None else vb['stop_p90_p10']-va['stop_p90_p10']
 shadow=b['common_shadow_fraction']-a['common_shadow_fraction'];strong_shadow=vb['p10']==0 and va['p10']>0 and shadow>=.05
 meaning=vb['p50']>.20 and max(a['ambiguous_fraction'],b['ambiguous_fraction'])<=.005 and (spread>=.10 or (stop is not None and stop>=.25) or strong_shadow)
 reports.append(dict(view=name,stable_ground=len(face),common_usable=int(common.sum()),offset_m_minmax=[float(off.min()),float(off.max())],source_hemisphere=True,data=data,change_spread=spread,change_stops=stop,change_shadow_fraction=shadow,meaningful_low_criterion=bool(meaning),no_contrast_regression=bool(spread>=0 or (stop is not None and stop>=0) or shadow>=0)))
with (D/'direction-proxy-arrays.npz').open('xb') as f:np.savez(f,**raw)
save(D/'RAW-RECEIPT.json',dict(source_sha=sha(P.Path(__file__)),plan_sha=sha(D/'PREFLIGHT-PLAN.md'),arrays_sha=sha(D/'direction-proxy-arrays.npz'),sun=sun_info,actual_source_vertices=len(V),actual_source_faces=len(F),no_render=True))
status='MEANINGFUL_DIRECTION_CANDIDATE' if reports[1]['meaningful_low_criterion'] and reports[0]['no_contrast_regression'] else 'HOLD_NO_MEANINGFUL_DIRECTION_GAIN'
ev=dict(status=status,sun=sun_info,views=reports,finite_mesh_shadow_only=True,sky_BSDF_unknown=True,no_render=True,elapsed_s=time.monotonic()-t)
save(D/'evidence.json',ev);print(json.dumps(ev))
