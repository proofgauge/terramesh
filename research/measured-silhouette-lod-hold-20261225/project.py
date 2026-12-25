"""Screen candidate omitted native points only; no scene generation."""
import os,sys,json,math,pathlib as P,time
os.environ['PROJ_NETWORK']='OFF'
import numpy as np
from osgeo import gdal
D=P.Path(__file__).resolve().parent; ROOT=D.parent
OLD=ROOT/'terramesh-measured-eingedi-west-extension-private-20261225'
G=ROOT/'terramesh-measured-geodetic-g1-private-20261225'
sys.path.insert(0,str(G))
from g1 import model,forward,hashfile,L
def main():
 t=time.monotonic()
 g=np.load(OLD/'actual/geometry.npz'); V=g['V_world']; F=g['F']; rc=g['source_rowcol']; H0=g['raw_H']
 z=np.load(D/'old-screen.npz'); eye=z['eye']; B=z['basis']; depth=z['depth']; fi=z['face']
 assert depth.shape==fi.shape==(180,320)
 r0,c0,k=3,6,8
 rr=rc[F];lo=rr.min(axis=1);hi=rr.max(axis=1)
 iscoarse=((hi-lo)==k).all(axis=1)&((lo-[r0,c0])%k==0).all(axis=1)&(((rr==lo[:,None,:])|(rr==hi[:,None,:])).all(axis=(1,2)))
 ids=np.flatnonzero(iscoarse); lk={}
 for i in ids:
  q=tuple(map(int,lo[i]));lk.setdefault(q,[]).append(int(i))
 ordinary={q:ff for q,ff in lk.items() if len(ff)==2 and len(np.unique(F[ff]))==4}
 def around(q):
  r,c=q;return ((r-k,c),(r+k,c),(r,c-k),(r,c+k))
 eligible={q:ff for q,ff in ordinary.items() if all(n in ordinary for n in around(q))}
 cell_edges={}
 down,up=depth[:-1],depth[1:]
 edges=(down>0)&((up<0)|((up-down>=250)&(up-down>=.25*down)))
 ys,xs=np.where(edges)
 for y,x in zip(ys,xs):
  i=int(fi[y,x]); assert i>=0
  q=tuple(map(int,lo[i]))
  if q in eligible and i in eligible[q]:
   cell_edges.setdefault(q,[]).append((int(x),float(y)+.5))
 assert hashfile(L.SRC)==L.SRC_SHA
 ds=gdal.OpenEx(str(L.SRC),gdal.OF_RASTER|gdal.OF_READONLY);band=ds.GetRasterBand(1);gt=ds.GetGeoTransform()
 assert ds.GetSpatialRef().GetAuthorityCode(None)=='4326' and band.DataType==gdal.GDT_Int16 and band.GetNoDataValue()==-32768 and ds.GetMetadataItem('AREA_OR_POINT')=='Point'
 S=band.ReadAsArray();mask=band.GetMaskBand().ReadAsArray()
 ref=np.load(G/'actual/geometry.npz'); origin=ref['origin_ECEF']; R=ref['R_ENU']; m=model()
 cells=[];rv=[];cv=[];pv=[];ov=[];dif=[];cols=[];basey=[];newy=[]
 in_count=0;outside=0;near_count=0;up_count=0
 focal=320/(2*math.tan(math.radians(42)/2))
 def projection(p):
  a=(p.astype(float)-eye)@B.T
  return np.column_stack((a[:,0]/a[:,2]*focal+159.5,a[:,1]/a[:,2]*focal+89.5,a[:,2]))
 for q,ex in sorted(cell_edges.items()):
  r,c=q;fs=eligible[q]; vi=np.unique(F[fs]);assert np.array_equal(S[rc[vi,0],rc[vi,1]],H0[vi])
  ri,ci=np.meshgrid(np.arange(r+1,r+8),np.arange(c+1,c+8),indexing='ij');ri=ri.ravel();ci=ci.ravel()
  H=S[ri,ci];assert np.all(mask[ri,ci]!=0) and np.all(H!=-32768)
  lon=gt[0]+(ci+.5)*gt[1];lat=gt[3]+(ri+.5)*gt[5]
  xyz,_=forward(lon,lat,H.astype(float),m)
  p=((xyz-origin)@R.T).astype(np.float32)
  # Actual PL at same XY. Interior source nodes, never extrapolate.
  value=np.full(len(p),np.nan)
  for ix in fs:
   a,b,d=V[F[ix]].astype(float); mat=np.column_stack((b[:2]-a[:2],d[:2]-a[:2]))
   uv=np.linalg.solve(mat,(p[:,:2].astype(float)-a[:2]).T).T
   valid=(uv[:,0]>=-1e-12)&(uv[:,1]>=-1e-12)&(uv.sum(axis=1)<=1+1e-12)
   value[valid]=a[2]+uv[valid,0]*(b[2]-a[2])+uv[valid,1]*(d[2]-a[2])
  outside+=int(np.count_nonzero(~np.isfinite(value)))
  old=p.astype(float);old[:,2]=value
  pp=projection(p);op=projection(old)
  near=np.zeros(len(p),bool)
  for x,y in ex:near|=(np.abs(op[:,0]-x)<=1.5)&(np.abs(op[:,1]-y)<=2.)
  near_count+=int(near.sum());in_count+=len(p)
  good=np.isfinite(value)&near&(pp[:,2]>0)&(op[:,2]>0)&(pp[:,1]-op[:,1]>=1.5)&(p[:,2]>value)&(pp[:,0]>=-.5)&(pp[:,0]<319.5)&(pp[:,1]>=-.5)&(pp[:,1]<179.5)
  up_count+=int(good.sum())
  for i in np.where(good)[0]:
   cells.append(q);rv.append(int(ri[i]));cv.append(int(ci[i]));pv.append(p[i]);ov.append(old[i]); dif.append(float(pp[i,1]-op[i,1]));cols.append(int(np.floor(pp[i,0]+.5)));basey.append(float(op[i,1]));newy.append(float(pp[i,1]))
 out=dict(edge_pixels=len(xs),ordinary_cells=len(ordinary),eligible_cells=len(eligible),screen_cells=len(cell_edges),native_omitted_points=in_count,noninterpolated=outside,old_PL_edge_near_points=near_count,upward_ge1p5_candidates=up_count,elapsed_s=time.monotonic()-t)
 np.savez(D/'candidates.npz',cells=np.asarray(cells,dtype=np.int32).reshape(-1,2),r=np.asarray(rv,np.int32),c=np.asarray(cv,np.int32),P=np.asarray(pv,np.float32).reshape(-1,3),old=np.asarray(ov,float).reshape(-1,3),dy=np.asarray(dif,float),column=np.asarray(cols,np.int32),base_y=np.asarray(basey,float),native_y=np.asarray(newy,float))
 (D/'projection-receipt.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
