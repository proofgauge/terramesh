import pathlib as P,sys,time,hashlib,json,math,os
os.environ['PROJ_NETWORK']='OFF'
import numpy as np
D=P.Path(__file__).resolve().parent;ROOT=D.parent
WEST=ROOT/'terramesh-measured-eingedi-west-extension-private-20261225/actual'
B=ROOT/'terramesh-sentinel-l2a-reflectance-private-20261225/aws-c1-new-date/render'
G=ROOT/'terramesh-measured-geodetic-g1-private-20261225'
sys.path.insert(0,str(G))
from g1 import hashfile,write_glb,read_glb
t0=time.monotonic()
assert hashfile(WEST/'geometry.npz')=='e08eb6ce37fee6168e53de9aacc16df5a8602cee7a0ddcce03c2c67f5a2627b3' and hashfile(WEST/'west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'
assert hashfile(B/'uv.npz')=='deecb206dfd9bd734b7927a09e5bf600c3ef904ae7133c91c9d375c0d7e6e02b' and hashfile(B/'final1280.png')=='405112e94a6e75d708f81155ecbd8f28ab44b97b9b88fae54a128108dc8d088b'
screen=ROOT/'terramesh-measured-silhouette-lod-private-20261225/old-screen.npz';assert hashfile(screen)=='7d11ac58eeacea657fd643e60da772e2a5a8f26b03a975ce888e74b542c2ce5f'
g=np.load(WEST/'geometry.npz');V0=g['V_world'];F0=g['F'];rc=g['source_rowcol'];rawH=g['raw_H'];N0=g['N_glb'];outer=g['outer'];uv0=np.load(B/'uv.npz')['uv'];V=V0.astype(float)
assert V0.shape==(635085,3) and len(F0)==1257992 and len(rawH)==len(V0)
s=np.load(screen);x,y=232,70;dep=float(s['depth'][y,x]);face=int(s['face'][y,x]);assert dep>0 and face>=0
hor=math.tan(math.radians(42)/2);ver=hor*9/16;basis=s['basis'];ray=basis[2]+((x+.5)/160-1)*hor*basis[0]+((y+.5)/90-1)*ver*basis[1];ray/=np.linalg.norm(ray);center=s['eye']+dep*ray
n=N0[F0[face]].astype(float).mean(0);N=np.array([n[0],-n[2],n[1]]);N/=np.linalg.norm(N);down=N[:2]/np.linalg.norm(N[:2]);along=np.array([-down[1],down[0]])
r0,r1,c0,c1=1926,1942,1287,1303;steps=8
def S(x):
 q=np.clip(x,0,1);return q*q*(3-2*q)
def field(p):
 p=np.asarray(p,float);q=p[...,:2]-center[:2];u=q@down;v=q@along
 mask=np.maximum(0,1-(u/100)**2-(v/180)**2)**2
 h=p[...,2]-center[2]-.02*v
 return mask*(11*(S((h-3)/5)-S((h-8)/24))+6*(S((h+31)/4)-S((h+27)/16)))
RR=rc[F0];lo=RR.min(1);hi=RR.max(1);sel=(lo[:,0]>=r0)&(hi[:,0]<=r1)&(lo[:,1]>=c0)&(hi[:,1]<=c1)&((hi-lo)==1).all(1)
Rids=np.flatnonzero(sel);assert len(Rids)==512 and np.unique(F0[Rids]).size==289 and face in set(Rids)
# Original every native vertex coordinates / orthometric H stay untouched.
field0=field(V);affected=set(map(int,F0[Rids].ravel()))
add=[];uvadd=[];dzadd=[];edgepts={};ff=[];Fref=F0[Rids]
def append(p,uv,dz):
 p=np.array(p,float);p[2]+=dz
 add.append(p.astype(np.float32));uvadd.append(np.array(uv,np.float32));dzadd.append(float(dz))
 return len(V0)+len(add)-1
def edgepoint(i,j,k):
 # k/steps from i to j. Canonical endpoint orientation prevents cracks.
 if k==0:return i
 if k==steps:return j
 if i>j:i,j,k=j,i,steps-k
 key=(i,j,k)
 if key not in edgepts:
  t=k/steps;p=(1-t)*V[i]+t*V[j]
  dz=float(field(p)-(1-t)*field0[i]-t*field0[j])
  edgepts[key]=append(p,(1-t)*uv0[i].astype(float)+t*uv0[j].astype(float),dz)
 return edgepts[key]
for tri in Fref:
 a,b,c=map(int,tri);ix={}
 for j in range(steps+1):
  for k in range(steps+1-j):
   i=steps-j-k
   if k==0:out=edgepoint(a,b,j)
   elif j==0:out=edgepoint(a,c,k)
   elif i==0:out=edgepoint(b,c,k)
   else:
    w=np.array([i,j,k],float)/steps;p=w@V[tri];dz=float(field(p)-w@field0[tri]);out=append(p,w@uv0[tri].astype(float),dz)
   ix[j,k]=out
 for j in range(steps):
  for k in range(steps-j):
   ff.append((ix[j,k],ix[j+1,k],ix[j,k+1]))
   if j+k<steps-1:ff.append((ix[j+1,k],ix[j+1,k+1],ix[j,k+1]))
assert len(ff)==512*steps*steps
# Find refined patch boundary; each added edge is shared with one exact
# neighboring original triangle. Field must vanish at boundary and along it.
e=np.sort(np.concatenate((Fref[:,[0,1]],Fref[:,[1,2]],Fref[:,[2,0]])),axis=1)
ue,cnt=np.unique(e,axis=0,return_counts=True);bedges=ue[cnt==1];assert len(bedges)==64
bedgedelta=[]
for a,b in bedges:
 for k in range(1,steps):
  i=edgepoint(int(a),int(b),k);bedgedelta.append(dzadd[i-len(V0)])
assert max(map(abs,bedgedelta),default=0)==0
be=(bedges[:,0].astype(np.uint64)<<np.uint64(32))|bedges[:,1].astype(np.uint64)
keys=[]
for a,b in ((0,1),(1,2),(2,0)):
 i=np.minimum(F0[:,a],F0[:,b]).astype(np.uint64);j=np.maximum(F0[:,a],F0[:,b]).astype(np.uint64);keys.append((i<<np.uint64(32))|j)
km=np.column_stack(keys);trans=np.any(np.isin(km,be),axis=1)&~sel
Tids=np.flatnonzero(trans);assert len(Tids)>0
for f in F0[Tids]:
 a,b,c=map(int,f);verts=[a,b,c];affected.update(verts);ring=[]
 for i,j in zip(verts,verts[1:]+verts[:1]):
  ring.append(i);q=(np.uint64(min(i,j))<<np.uint64(32))|np.uint64(max(i,j))
  if q in be:ring.extend(edgepoint(i,j,k) for k in range(1,steps))
 cen=append(V[f].mean(0),uv0[f].astype(float).mean(0),0.)
 ff.extend((cen,ring[i],ring[(i+1)%len(ring)]) for i in range(len(ring)))
oldkeep=~(sel|trans);VV=np.vstack((V0,np.asarray(add,np.float32)));FF=np.vstack((F0[oldkeep],np.asarray(ff,np.uint32)));UV=np.vstack((uv0,np.asarray(uvadd,np.float32)))
assert np.array_equal(VV[:len(V0)],V0) and np.array_equal(UV[:len(uv0)],uv0) and np.array_equal(FF[:oldkeep.sum()],F0[oldkeep])
# Finite positive XY triangles (heightfield), exact shared-edge pairing, same native outer ring.
p=VV.astype(float);cross=np.cross(p[FF[:,1]]-p[FF[:,0]],p[FF[:,2]]-p[FF[:,0]])
assert np.isfinite(cross).all() and (cross[:,2]>0).all()
a=FF.ravel().astype(np.uint64);b=FF[:,[1,2,0]].ravel().astype(np.uint64);K=(np.minimum(a,b)<<np.uint64(32))|np.maximum(a,b);o=np.argsort(K);ss=K[o];ix=np.r_[0,np.flatnonzero(ss[1:]!=ss[:-1])+1];ct=np.diff(np.r_[ix,len(ss)])
assert np.all((ct==1)|(ct==2));ii=ix[ct==2];aa=o[ii];bb=o[ii+1];assert np.all(a[aa]==b[bb]) and np.all(a[bb]==b[aa])
boundary=(np.minimum(outer,np.roll(outer,-1)).astype(np.uint64)<<np.uint64(32))|np.maximum(outer,np.roll(outer,-1)).astype(np.uint64)
assert np.array_equal(np.sort(boundary),ss[ix[ct==1]]) and len(VV)-len(ix)+len(FF)==1
NN=np.zeros(VV.shape,float)
for i in range(3):np.add.at(NN,FF[:,i],cross)
NN/=np.linalg.norm(NN,axis=1)[:,None];assert np.isfinite(NN).all() and np.all(NN[:,2]>0)
Ng=np.column_stack((NN[:,0],NN[:,2],-NN[:,1])).astype('<f4');Pg=np.column_stack((VV[:,0],VV[:,2],-VV[:,1])).astype('<f4')
unchanged=np.ones(len(V0),bool);unchanged[list(affected)]=False;assert np.array_equal(Ng[:len(V0)][unchanged],N0[unchanged])
out=D/'actual';out.mkdir()
provenance={'mode':'authored local geologic detail hypothesis, not measured','old_measured_native_vertices_exact':True,'raw_dem_untouched':True,'source': 'NASA NASADEM source, DOI10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001; separate illustrative shape','source_photo_copied':False,'author_assumption':True}
write_glb(out/'hypothesis.glb',Pg,FF,Ng,provenance);verify=read_glb(out/'hypothesis.glb',Pg,FF,Ng)
np.savez(out/'geometry.npz',V_world=VV,F=FF,N_glb=Ng,uv=UV,old_source_rowcol=rc,old_raw_H=rawH,is_hypothesis=np.r_[np.zeros(len(V0),bool),np.ones(len(add),bool)],new_delta_z_m=np.array(dzadd))
rec={**provenance,**verify,'input_old_geometry_sha':hashfile(WEST/'geometry.npz'),'output_geometry_sha':hashfile(out/'geometry.npz'),'source_raw_H_sha':hashlib.sha256(rawH.tobytes()).hexdigest(),'native_rectangle':[r0,r1,c0,c1],'center_world':center.tolist(),'source_face':face,'source_depth_m':dep,'source_normal_world':N.tolist(),'downslope':down.tolist(),'refined_original_native_faces':len(Rids),'transition_original_faces':len(Tids),'unaffected_old_faces_exact':int(oldkeep.sum()),'unaffected_old_normals_exact_count':int(unchanged.sum()),'new_hypothesis_vertices':len(add),'triangle_count':len(FF),'new_delta_z_minmax_m':[float(min(dzadd)),float(max(dzadd))],'new_delta_abs_p95_m':float(np.percentile(np.abs(dzadd),95)),'patch_boundary_delta_max_m':max(map(abs,bedgedelta)),'minimum_projected_triangle_area_m2':float(cross[:,2].min()/2),'source_outer_same':True,'satellite_UV_old_exact':True,'field_params_ours':{'support_downhill_contour_m':[100,180],'dip':.02,'upper':[3,11,5,24],'lower':[-31,6,4,16],'subdivision':steps},'mesh_scope':'old measured raw file untouched, display-only hypothetical inside local patch','elapsed_s':time.monotonic()-t0}
(out/'receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
