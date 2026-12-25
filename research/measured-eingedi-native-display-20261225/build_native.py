import pathlib as P,sys,time,hashlib,json,os
os.environ['PROJ_NETWORK']='OFF'
import numpy as np
from osgeo import gdal
D=P.Path(__file__).resolve().parent; ROOT=D.parent
G=ROOT/'terramesh-measured-geodetic-g1-private-20261225'
sys.path.insert(0,str(G))
from g1 import model,forward,maxabs,hashfile,require,write_glb,read_glb,L
t=time.monotonic();out=D/'actual';out.mkdir()
require(hashfile(G/'g1.py')=='788b099073513dd1f4f07551738cc5ebbeca103898c0e5b36effff4639ffa8da','exact G1 helper')
require(hashfile(G/'actual/geometry.npz')=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426','exact old source geometry')
require(hashfile(G/'actual/enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0','exact old GLB')
require(hashfile(L.SRC)==L.SRC_SHA,'exact authorized original source')
g=np.load(G/'actual/geometry.npz');oldV=g['V_world'];oldF=g['F'];rc=g['source_rowcol'];oldN=g['N_glb'];bd=g['outer'];cells=g['cell_faces']
R0,R1,C0,C1,k=L.R0,L.R1,L.C0,L.C1,L.STEP
ra,rb,ca,cb=1779,2179,1006,1446
assert (ra-R0)%k==(rb-R0)%k==(ca-C0)%k==(cb-C0)%k==0 and ra>L.RB+k and R0<ra<rb<R1 and C0<ca<cb<C1
# Native coordinates and ID reuse.
lookup={tuple(v):int(i) for i,v in enumerate(rc) if v[0]>=ra-k and v[0]<=rb+k and v[1]>=ca-k and v[1]<=cb+k}
rr,cc=np.indices((rb-ra+1,cb-ca+1));rr+=ra;cc+=ca
shape=rr.shape;rcall=np.column_stack((rr.ravel(),cc.ravel())).astype(np.int32)
coarse=((rr-ra)%8==0)&((cc-ca)%8==0);ids=np.empty(shape,np.int64)
ids[coarse]=[lookup[tuple(v)] for v in rcall[coarse.ravel()]]
ids[~coarse]=len(oldV)+np.arange(np.count_nonzero(~coarse))
assert len(np.unique(ids))==len(rcall)
ds=gdal.OpenEx(str(L.SRC),gdal.OF_RASTER|gdal.OF_READONLY);b=ds.GetRasterBand(1);gt=ds.GetGeoTransform()
assert ds.GetSpatialRef().GetAuthorityCode(None)=='4326' and ds.GetMetadataItem('AREA_OR_POINT')=='Point' and b.DataType==gdal.GDT_Int16 and b.GetNoDataValue()==-32768 and b.GetUnitType()=='m' and gt[2]==gt[4]==0
H=b.ReadAsArray(ca,ra,shape[1],shape[0]);mask=b.GetMaskBand().ReadAsArray(ca,ra,shape[1],shape[0]);assert H.dtype==np.int16 and not np.any(H==-32768) and np.all(mask!=0)
lo=gt[0]+(cc+.5)*gt[1];la=gt[3]+(rr+.5)*gt[5]
m=model();XYZ,h,parity=forward(lo.ravel(),la.ravel(),H.ravel().astype(float),m,True)
enu64=(XYZ-g['origin_ECEF'])@g['R_ENU'].T;U=enu64.astype('<f4').reshape((*shape,3))
assert np.array_equal(U[coarse],oldV[ids[coarse]]) and np.array_equal(H[coarse],g['raw_H'][ids[coarse]])
V=np.concatenate((oldV,U[~coarse]));assert len(V)==604779 and np.array_equal(V[:len(oldV)],oldV)
# Replace only this native rectangle and one layer of exterior fan cells.
i0=(ra-R0)//k;i1=(rb-R0)//k;j0=(ca-C0)//k;j1=(cb-C0)//k
keep=np.ones(len(oldF),bool);fan=[]
for i in range(i0-1,i1+1):
 for j in range(j0-1,j1+1):
  inner=i0<=i<i1 and j0<=j<j1
  seam=None
  if j==j0-1 and i0<=i<i1:seam=2
  elif j==j1 and i0<=i<i1:seam=0
  elif i==i0-1 and j0<=j<j1:seam=1
  elif i==i1 and j0<=j<j1:seam=3
  if not inner and seam is None:continue
  old=cells[i,j][cells[i,j]>=0];assert len(old)==2 and np.all(keep[old]);keep[old]=False
  if inner:continue
  r=R0+i*k;c=C0+j*k;vertsrc=[(r,c),(r+k,c),(r+k,c+k),(r,c+k)]
  poly=[lookup[x] for x in vertsrc]
  a,bb=vertsrc[seam],vertsrc[(seam+1)%4];dr=(bb[0]-a[0])//k;dc=(bb[1]-a[1])//k
  chain=[int(ids[a[0]+l*dr-ra,a[1]+l*dc-ca]) for l in range(1,k)]
  expanded=[]
  for z in range(4):expanded.append(poly[z]);expanded.extend(chain if z==seam else [])
  v=expanded.index(poly[(seam+2)%4]);pp=expanded[v:]+expanded[:v]
  fan.extend((pp[0],pp[z],pp[z+1]) for z in range(1,len(pp)-1))
a=ids[:-1,:-1].ravel();b0=ids[:-1,1:].ravel();c0=ids[1:,1:].ravel();d0=ids[1:,:-1].ravel()
fine=np.empty((2*len(a),3),np.uint32);fine[::2]=np.column_stack((a,d0,c0));fine[1::2]=np.column_stack((a,c0,b0))
F=np.concatenate((oldF[keep],fine,np.asarray(fan,np.uint32)))
assert len(F)==1198756 and np.count_nonzero(~keep)==5920 and len(fan)==1890
# One upward oriented, conforming open disk over same boundary.
p=V.astype(float);x=np.cross(p[F[:,1]]-p[F[:,0]],p[F[:,2]]-p[F[:,0]])
assert np.isfinite(x).all() and np.all(x[:,2]>0)
s=F.ravel().astype(np.uint64);e=F[:,[1,2,0]].ravel().astype(np.uint64)
key=(np.minimum(s,e)<<np.uint64(32))|np.maximum(s,e)
o=np.argsort(key);ks=key[o];ix=np.r_[0,np.flatnonzero(ks[1:]!=ks[:-1])+1];cnt=np.diff(np.r_[ix,len(ks)])
assert np.all((cnt==1)|(cnt==2))
ii=ix[cnt==2];aa=o[ii];bb=o[ii+1];assert np.all(s[aa]==e[bb]) and np.all(s[bb]==e[aa])
B=(np.minimum(bd,np.roll(bd,-1)).astype(np.uint64)<<np.uint64(32))|np.maximum(bd,np.roll(bd,-1)).astype(np.uint64)
assert np.array_equal(np.sort(B),ks[ix[cnt==1]]) and len(V)-len(ix)+len(F)==1
N=np.zeros(V.shape,float)
for i in range(3):np.add.at(N,F[:,i],x)
N/=np.linalg.norm(N,axis=1)[:,None];assert np.isfinite(N).all() and np.all(N[:,2]>0)
Nglb=np.column_stack((N[:,0],N[:,2],-N[:,1])).astype('<f4');Pglb=np.column_stack((V[:,0],V[:,2],-V[:,1])).astype('<f4')
touched=np.unique(np.r_[oldF[~keep].ravel(),fine.ravel(),np.asarray(fan).ravel()]);untouched=np.ones(len(oldV),bool);untouched[touched[touched<len(oldV)]]=False
# Old untouched geometry stays bit-exact. A small normal-roundoff difference can
# arise from vectorized accummulation; measured not used as art acceptance.
normal_delta=np.max(np.abs(Nglb[:len(oldV)][untouched].astype(float)-oldN[untouched]))
HH=np.r_[g['raw_H'],H[~coarse]];RC=np.vstack((rc,rcall[~coarse.ravel()]))
assert HH.dtype==np.int16 and len(HH)==len(V) and np.array_equal(HH[ids],H)
provenance={'source_doi':'10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001','source_sha':L.SRC_SHA,'license':'NASA CC0','old_G1_exact':True,'native_patch':[ra,rb,ca,cb],'source_H_exact':True,'historical':False,'source_mask_unknown':'NUM/SWB not checked','display':'same verified G1 ENU with additional true native 1arcsec points; no invented smaller scale'}
write_glb(out/'native-display.glb',Pglb,F,Nglb,provenance);verify=read_glb(out/'native-display.glb',Pglb,F,Nglb)
with (out/'geometry.npz').open('xb') as f:np.savez(f,V_world=V,F=F,N_glb=Nglb,outer=bd,source_rowcol=RC,raw_H=HH,patch_ids=ids,patch_H=H,patch_ENU=U)
receipt={**provenance,**verify,'npz_sha':hashfile(out/'geometry.npz'),'old_position_exact':True,'old_unaffected_faces':int(np.count_nonzero(keep)),'old_untouched_normal_max_component_delta':float(normal_delta),'new_native_vertices':len(V)-len(oldV),'new_fine_faces':len(fine),'transition_faces':len(fan),'vertices':len(V),'faces':len(F),'edges':len(ix),'boundary_edges':len(bd),'min_xy_face_area_m2':float(x[:,2].min()/2),'native_H_range_m':[int(H.min()),int(H.max())],'datum':m[-1],'datum_parity':parity,'elapsed_s':time.monotonic()-t}
with(out/'receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
print(json.dumps(receipt))
