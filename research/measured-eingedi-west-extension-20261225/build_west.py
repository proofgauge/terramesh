import pathlib as P,sys,time,hashlib,json,os
os.environ['PROJ_NETWORK']='OFF'
import numpy as np
from osgeo import gdal
D=P.Path(__file__).resolve().parent; ROOT=D.parent
G=ROOT/'terramesh-measured-geodetic-g1-private-20261225'
OLD=ROOT/'terramesh-measured-eingedi-native-display-private-20261225/actual'
sys.path.insert(0,str(G))
from g1 import model,forward,hashfile,require,write_glb,read_glb,L
t=time.monotonic();out=D/'actual';out.mkdir()
assert hashfile(G/'actual/geometry.npz')=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'
assert hashfile(OLD/'geometry.npz')=='893069215470da5456a0c9008d3eec72525ce36672760efb673ededabe98ebe3'
assert hashfile(OLD/'native-display.glb')=='701cf0fb0062ec11727b28965fdaee836255ba37e788da4d8da16af02da464dd'
assert hashfile(L.SRC)==L.SRC_SHA
gg=np.load(G/'actual/geometry.npz');g=np.load(OLD/'geometry.npz')
oldV=g['V_world'];oldF=g['F'];rc=g['source_rowcol'];oldN=g['N_glb'];oldH=g['raw_H'];oldbd=g['outer']
r0,r1,c0,c1,k=3,2499,6,694,8
R=r1-r0+1;C=c1-c0+1
assert R==2497 and C==689 and (R-1)%8==(C-1)%8==0
# Original full native ring includes the entire shared seam and east etc.
oldbdrc=rc[oldbd];oldlookup={tuple(x):int(v) for x,v in zip(oldbdrc,oldbd)}
seam=[(r,c1) for r in range(r0,r1+1)];assert all(x in oldlookup for x in seam)
# Actual grid coordinate list: all coarse vertices plus west,north,south native edges.
rr,cc=np.indices((R,C));rr+=r0;cc+=c0
select=(((rr-r0)%k==0)&((cc-c0)%k==0))|(rr==r0)|(rr==r1)|(cc==c0)
add=select&(cc!=c1);newrc=np.column_stack((rr[add],cc[add])).astype(np.int32)
assert len(newrc)==30306
lookup={**oldlookup,**{tuple(x):len(oldV)+i for i,x in enumerate(newrc)}}
ds=gdal.OpenEx(str(L.SRC),gdal.OF_RASTER|gdal.OF_READONLY);b=ds.GetRasterBand(1);gt=ds.GetGeoTransform()
assert ds.GetSpatialRef().GetAuthorityCode(None)=='4326' and ds.GetMetadataItem('AREA_OR_POINT')=='Point' and b.DataType==gdal.GDT_Int16 and b.GetNoDataValue()==-32768 and b.GetUnitType()=='m' and gt[2]==gt[4]==0
H=b.ReadAsArray(c0,r0,C,R);mask=b.GetMaskBand().ReadAsArray(c0,r0,C,R)
assert H.dtype==np.int16 and not np.any(H==-32768) and np.all(mask!=0)
seamids=np.array([oldlookup[x] for x in seam]);assert np.array_equal(oldH[seamids],H[:,-1])
lo=gt[0]+(newrc[:,1]+.5)*gt[1];la=gt[3]+(newrc[:,0]+.5)*gt[5];h=H[add]
m=model();xyz,_,parity=forward(lo,la,h.astype(float),m,True)
u=((xyz-gg['origin_ECEF'])@gg['R_ENU'].T).astype('<f4')
# Explicit seam coordinate verification against exact SOURCE native H.
lon=np.full(R,gt[0]+(c1+.5)*gt[1]);lat=gt[3]+(np.arange(r0,r1+1)+.5)*gt[5]
exyz,_=forward(lon,lat,H[:,-1].astype(float),m)
assert np.array_equal(((exyz-gg['origin_ECEF'])@gg['R_ENU'].T).astype('<f4'),oldV[seamids])
V=np.concatenate((oldV,u));RC=np.vstack((rc,newrc));HH=np.r_[oldH,h]
assert len(V)==635085 and len(np.unique(RC,axis=0))==len(V) and np.array_equal(V[:len(oldV)],oldV)
# New strip only, every side of each exterior coarse cell uses the actual
# native chain. East is matched to original native seam without replacing old faces.
ff=[]
for r in range(r0,r1,k):
 for c in range(c0,c1,k):
  xy=[(r,c),(r+k,c),(r+k,c+k),(r,c+k)]
  poly=[lookup[x] for x in xy];seams=[]
  if c==c0:seams.append(0)
  if r+k==r1:seams.append(1)
  if c+k==c1:seams.append(2)
  if r==r0:seams.append(3)
  if len(seams)==2:
   on=set(seams)|{(s+1)%4 for s in seams};apexs=list(set(range(4))-on);assert len(apexs)==1;apex=apexs[0]
  elif len(seams)==1:apex=(seams[0]+2)%4
  else:apex=0
  expanded=[]
  for s in range(4):
   expanded.append(poly[s])
   if s in seams:
    a,z=xy[s],xy[(s+1)%4];dr=(z[0]-a[0])//k;dc=(z[1]-a[1])//k
    expanded.extend(lookup[(a[0]+l*dr,a[1]+l*dc)] for l in range(1,k))
  i=expanded.index(poly[apex]);pp=expanded[i:]+expanded[:i]
  ff.extend((pp[0],pp[j],pp[j+1]) for j in range(1,len(pp)-1))
ff=np.asarray(ff,np.uint32);F=np.concatenate((oldF,ff));assert len(ff)==59236 and len(F)==1257992 and np.array_equal(F[:len(oldF)],oldF)
# Extended actual outer boundary, assembled from the old exact ring and
# new native N/S/W source rows; original seam is internal.
eC=3598
ring=[(r0,c) for c in range(c0,eC+1)]+[(r,eC) for r in range(r0+1,r1+1)]+[(r1,c) for c in range(eC-1,c0-1,-1)]+[(r,c0) for r in range(r1-1,r0,-1)]
bd=np.asarray([lookup[x] for x in ring],np.int64);assert len(bd)==12176 and len(np.unique(bd))==len(bd)
p=V.astype(float);x=np.cross(p[F[:,1]]-p[F[:,0]],p[F[:,2]]-p[F[:,0]])
assert np.isfinite(x).all() and np.all(x[:,2]>0)
s=F.ravel().astype(np.uint64);e=F[:,[1,2,0]].ravel().astype(np.uint64)
key=(np.minimum(s,e)<<np.uint64(32))|np.maximum(s,e);o=np.argsort(key);ks=key[o];ix=np.r_[0,np.flatnonzero(ks[1:]!=ks[:-1])+1];cnt=np.diff(np.r_[ix,len(ks)])
assert np.all((cnt==1)|(cnt==2));ii=ix[cnt==2];aa=o[ii];bb=o[ii+1]
assert np.all(s[aa]==e[bb]) and np.all(s[bb]==e[aa])
B=(np.minimum(bd,np.roll(bd,-1)).astype(np.uint64)<<np.uint64(32))|np.maximum(bd,np.roll(bd,-1)).astype(np.uint64)
assert np.array_equal(np.sort(B),ks[ix[cnt==1]]) and len(V)-len(ix)+len(F)==1
N=np.zeros(V.shape,float)
for i in range(3):np.add.at(N,F[:,i],x)
N/=np.linalg.norm(N,axis=1)[:,None];assert np.isfinite(N).all() and np.all(N[:,2]>0)
Nglb=np.column_stack((N[:,0],N[:,2],-N[:,1])).astype('<f4');Pglb=np.column_stack((V[:,0],V[:,2],-V[:,1])).astype('<f4')
untouched=np.ones(len(oldV),bool);untouched[seamids]=False;assert np.array_equal(Nglb[:len(oldV)][untouched],oldN[untouched])
provenance={'source_doi':'10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001','license':'NASA CC0','source_sha':L.SRC_SHA,'native_source_H_exact':True,'old_native_display_exact_PF':True,'extension_R_C':[r0,r1,c0,c1],'stride':8,'full_native_outer_and_seam':True,'historical':False}
write_glb(out/'west-display.glb',Pglb,F,Nglb,provenance);verify=read_glb(out/'west-display.glb',Pglb,F,Nglb)
with (out/'geometry.npz').open('xb') as f:np.savez(f,V_world=V,F=F,N_glb=Nglb,outer=bd,source_rowcol=RC,raw_H=HH)
receipt={**provenance,**verify,'npz_sha':hashfile(out/'geometry.npz'),'old_unaffected_normals_exact':True,'new_native_point_count':len(newrc),'new_faces':len(ff),'vertices':len(V),'faces':len(F),'edges':len(ix),'boundary_edges':len(bd),'min_xy_area_m2':float(x[:,2].min()/2),'source_strip_height_minmax':[int(H.min()),int(H.max())],'datum_parity':parity,'elapsed_s':time.monotonic()-t}
with (out/'receipt.json').open('x') as f:json.dump(receipt,f,indent=2)
print(json.dumps(receipt))
