#!/usr/bin/env python3
"""Boundary-only native edge restoration; same L1 interior and exact sightline contract."""
import pathlib as P,sys,time,json,math
import numpy as np
D=P.Path(__file__).resolve().parent;ROOT=D.parent
L1=ROOT/'terramesh-measured-horizon-lod-private-20261225'
sys.path.insert(0,str(L1))
import lod as L
from lod import require,hashfile,jsonwrite,digest,topology,interp,horizon,basis,percent,write_glb,read_glb
from osgeo import gdal
from pyproj import Transformer
LS='20dd6f354fee7853b2f7fa7e8ec5022401379d1a947b8a79be5b1311544a906f'
N='0945e58b6cd5cacfb77dac8c485ac263eab2fb71bfedae800cc658fd201fca00'
G='ec4794d4080e7ca071ebbb42e925985c377d7f49c66ae051883a5c908dbac000'
def ring(R,C):
 return np.array([(0,j) for j in range(C)]+[(i,C-1) for i in range(1,R)]+[(R-1,j) for j in range(C-2,-1,-1)]+[(i,0) for i in range(R-2,0,-1)],dtype=int)
def extend(V,F,ids,cell,b,outer_values,k):
 nr,nc=ids.shape;R=(nr-1)*k+1;C=(nc-1)*k+1;rc=ring(R,C)
 coarse=(rc[:,0]%k==0)&(rc[:,1]%k==0);ov=np.asarray(outer_values)
 require(ov.shape==(len(rc),3) and np.array_equal(ids[rc[coarse,0]//k,rc[coarse,1]//k],b),'legacy coarse ring order')
 require(np.array_equal(V[b],ov[coarse]),'legacy coarse boundary native exact')
 bnew=np.empty(len(rc),np.int64);bnew[coarse]=b;bnew[~coarse]=len(V)+np.arange(np.count_nonzero(~coarse))
 vnew=np.concatenate((V,ov[~coarse]),axis=0)
 lookup={tuple(x):int(v) for x,v in zip(rc,bnew)}
 fnew=F.copy();extra=[];cells=np.full(cell.shape[:2]+(2*k,),-1,np.int32);cells[:,:,:cell.shape[2]]=cell
 modified=[];corners=0
 # Only actual perimeter coarse cells. All other face rows, source coordinates, cell maps remain exact.
 for i in range(nr-1):
  for j in range(nc-1):
   if not(i in (0,nr-2) or j in (0,nc-2)):continue
   xy=[(i*k,j*k),((i+1)*k,j*k),((i+1)*k,(j+1)*k),(i*k,(j+1)*k)]
   poly=[int(ids[i,j]),int(ids[i+1,j]),int(ids[i+1,j+1]),int(ids[i,j+1])]
   seams=[s for s in range(4) if ((xy[s][0]==xy[(s+1)%4][0] and xy[s][0] in (0,R-1)) or (xy[s][1]==xy[(s+1)%4][1] and xy[s][1] in (0,C-1)))]
   require(len(seams) in (1,2),'coarse perimeter side count')
   if len(seams)==2:
    on=set(seams)|{(s+1)%4 for s in seams};apexes=sorted(set(range(4))-on);require(len(apexes)==1,'unique interior corner apex');apex=apexes[0];corners+=1
   else:apex=(seams[0]+2)%4
   expanded=[]
   for s in range(4):
    expanded.append(poly[s])
    if s in seams:
     a,bb=xy[s],xy[(s+1)%4];dr=(bb[0]-a[0])//k;dc=(bb[1]-a[1])//k
     expanded.extend(lookup[(a[0]+l*dr,a[1]+l*dc)] for l in range(1,k))
   piv=expanded.index(poly[apex]);poly=expanded[piv:]+expanded[:piv]
   nf=np.asarray([(poly[0],poly[l],poly[l+1]) for l in range(1,len(poly)-1)],np.uint32)
   old=cell[i,j][cell[i,j]>=0];require(len(old)==2 and len(nf)==2+len(seams)*(k-1),'outer-only replacement faces')
   fnew[old]=nf[:2];modified.extend(map(int,old));start=len(F)+len(extra);extra.extend(nf[2:]);cells[i,j]=-1;cells[i,j,:len(nf)]=np.r_[old,np.arange(start,start+len(nf)-2)]
 require(corners==4,'four doubly-subdivided corners')
 fnew=np.concatenate((fnew,np.asarray(extra,np.uint32)),axis=0)
 modified=np.array(sorted(modified),np.int64);unaffected=np.ones(len(F),bool);unaffected[modified]=False
 require(np.array_equal(fnew[:len(F)][unaffected],F[unaffected]),'unchanged interior exact face ids')
 require(np.array_equal(vnew[:len(V)],V) and np.array_equal(vnew[bnew],ov),'old vertex prefix and full raw footprint')
 touched=np.unique(np.r_[F[modified].ravel(),fnew[modified].ravel(),fnew[len(F):].ravel()])
 return vnew,fnew,cells,bnew,modified,touched,rc
def omits(z,lon,lat,V,F,cells,proj,B):
 R0,R1,C0,C1,k=L.R0,L.R1,L.C0,L.C1,L.STEP
 RA,RB,CA,CB=L.RA,L.RB,L.CA,L.CB
 dt=[];screen=[];unmatched=0;unmatched_view=0;omitted=0;visible=0;C=np.arange(C0,C1+1)
 for start in range(0,len(lat),48):
  R=np.arange(R0+start,min(R1+1,R0+start+48));rr,cc=np.meshgrid(R,C,indexing='ij')
  stored=((rr>=RA)&(rr<=RB)&(cc>=CA)&(cc<=CB))|(((rr-R0)%k==0)&((cc-C0)%k==0))|(rr==R0)|(rr==R1)|(cc==C0)|(cc==C1)
  r=rr[~stored];c=cc[~stored]
  if len(r)==0:continue
  xx,yy=proj.transform(lon[c-C0],lat[r-R0]);xy=np.column_stack((xx-L.E0,yy-L.N0)).astype(np.float32).astype(float)
  zs=z[r-R0,c-C0].astype(float);ri=np.minimum((r-R0)//k,cells.shape[0]-1);ci=np.minimum((c-C0)//k,cells.shape[1]-1)
  val=interp(xy,V,F,cells,ri,ci);ok=np.isfinite(val)
  omitted+=len(ok);unmatched+=int(np.count_nonzero(~ok))
  a=(np.column_stack((xy,zs))-L.EYE)@B.T;b=(np.column_stack((xy,np.where(ok,val,zs)))-L.EYE)@B.T
  def vis(p):return (p[:,2]>=1.)&(np.abs(p[:,0])<=L.T*p[:,2])&(np.abs(p[:,1])<=L.TY*p[:,2])
  va=vis(a);vb=vis(b);unmatched_view+=int(np.count_nonzero(~ok&va));v=ok&(va|vb)
  visible+=int(np.count_nonzero(v));dt.append((val[ok]-zs[ok]).astype(np.float32))
  if v.any():
   sa=a[v,:2]/a[v,2,None];sb=b[v,:2]/b[v,2,None];screen.append(np.linalg.norm(sa-sb,axis=1)*(320/(2*L.T)))
 h=np.concatenate(dt);s=np.concatenate(screen)
 require(omitted==6822991 and len(h)+unmatched==omitted,'exact omitted tally')
 return dict(omitted_native_count=omitted,matched_count=len(h),unmatched_count=unmatched,unmatched_raw_view=unmatched_view,raw_interpolation_signed_m=percent(h),view_screen_error_px=percent(s),screen_count=visible,precision_gate=(len(s)>0 and np.quantile(s,.95)<=1 and s.max()<=5 and unmatched==0),no_extrapolation=True)
def selftest(out):
 out.mkdir();require(hashfile(L1/'lod.py')==LS,'pinned L1 helper')
 L.selftest(out/'l1-inherited')
 # Preserve invalid adjacent-near precondition as negative control, matching original failed fixture.
 i0,_,f0,c0,b0,_=L.layout(5,5,2,1,3,1,3)
 p0=np.zeros((int(i0.max())+1,3),np.float32);r0,d0=np.indices((5,5));p0[i0.ravel()]=np.column_stack((d0.ravel()*2,-r0.ravel()*2,np.zeros(25)))
 y0,x0=np.indices((5,5));p0[:25]=np.column_stack((x0.ravel()+2,-y0.ravel()-2,np.zeros(25)))
 rc0=ring(9,9);v0=np.column_stack((rc0[:,1],-rc0[:,0],np.zeros(len(rc0)))).astype(np.float32)
 rejected=False
 try:extend(p0,f0,i0,c0,b0,v0,2)
 except ValueError as e:rejected=str(e)=='outer-only replacement faces'
 require(rejected,'old adjacent near must reject')
 # Actual precondition: near transition cells separated from exterior cells by >=1 coarse ring.
 ids,inside,F,cell,b,fn=L.layout(7,7,2,2,4,2,4)
 p=np.zeros((int(ids.max())+1,3),np.float32);rr,cc=np.indices((7,7));p[ids.ravel()]=np.column_stack((cc.ravel()*2,-rr.ravel()*2,np.zeros(49)))
 y,x=np.indices((5,5));p[:25]=np.column_stack((x.ravel()+4,-y.ravel()-4,np.zeros(25)))
 rc=ring(13,13);v=np.column_stack((rc[:,1],-rc[:,0],np.zeros(len(rc)))).astype(np.float32)
 # Slightly curved footprint at inserted raw points, signed independent elevations.
 ins=(rc[:,0]%2!=0)|(rc[:,1]%2!=0)
 v[ins&(rc[:,0]==0),1]+=.07;v[ins&(rc[:,0]==12),1]-=.05;v[ins&(rc[:,1]==0),0]-=.03;v[ins&(rc[:,1]==12),0]+=.08
 v[ins,2]=np.where(rc[ins,1]%3==0,-1.,2.)
 V,F2,c,b2,m,t,_=extend(p,F,ids,cell,b,v,2);_,info=topology(V,F2,b2)
 require(info['vertices']==89 and info['faces']==128 and info['boundary_edges']==48 and info['edges']==216,'known synthetic double-side counts')
 require(np.array_equal(V[:len(p)],p) and np.array_equal(V[b2],v) and np.array_equal(F2[:fn],F[:fn]),'synthetic exact raw/near')
 require(np.count_nonzero(c[0,0]>=0)==4 and np.count_nonzero(c[0,1]>=0)==3,'corner and side expected fan counts')
 bad=0
 for kind in ('missing','flip','dup'):
  f=F2.copy()
  if kind=='missing':f=f[:-1]
  if kind=='flip':f[-1]=f[-1,::-1]
  if kind=='dup':f[-1]=f[-2]
  try:topology(V,f,b2)
  except ValueError:bad+=1
 require(bad==3,'invalid corner/edge manifold controls')
 # all stored actual outer points excluded; omitted native interior support test.
 test=np.array([[.5,-.5],[.8,.02],[-1,-1]])
 a=interp(test,V,F2,c,np.array([0,0,0]),np.array([0,0,0]));require(np.isfinite(a[:2]).all() and np.isnan(a[2]),'bent footprint coverage and no extrapolation')
 jsonwrite(out/'selftest.json',dict(status='PASS',topology=info,corner_fan=4,side_fan=3,invalid=bad,adjacent_near_invalid_rejected=True,inherited_l1_exact_frustum=True,bent_footprint=True))
def actual(out):
 t=time.monotonic();out.mkdir()
 require(hashfile(L1/'lod.py')==LS and hashfile(L1/'actual/geometry.npz')==N and hashfile(L1/'actual/halo.glb')==G and hashfile(L.SRC)==L.SRC_SHA and hashfile(L.NEAR)==L.NEAR_SHA and hashfile(L.OLDGLB)==L.OLDGLB_SHA,'immutable L1/source/near')
 old=np.load(L1/'actual/geometry.npz');V=old['V_world'];F=old['F'];Nold=old['N_glb'];Pold=old['V_glb'];ids=old['coarse_ids'];cell=old['cell_faces'];b=old['outer'];B=old['B']
 require(np.array_equal(B,basis()[0]) and np.array_equal(old['eye'],L.EYE),'same represented camera')
 ds=gdal.OpenEx(str(L.SRC),gdal.OF_RASTER|gdal.OF_READONLY);g=ds.GetGeoTransform();band=ds.GetRasterBand(1)
 require(ds.GetSpatialRef().GetAuthorityCode(None)=='4326' and ds.GetMetadataItem('AREA_OR_POINT')=='Point' and band.DataType==gdal.GDT_Int16 and band.GetNoDataValue()==-32768 and band.GetUnitType()=='m' and g[2]==g[4]==0,'raw source schema')
 z=band.ReadAsArray(L.C0,L.R0,L.C1-L.C0+1,L.R1-L.R0+1);mask=band.GetMaskBand().ReadAsArray(L.C0,L.R0,L.C1-L.C0+1,L.R1-L.R0+1)
 require(z.dtype==np.int16 and np.all(mask!=0) and not np.any(z==-32768),'source valid no fill')
 lon=g[0]+(np.arange(L.C0,L.C1+1)+.5)*g[1];lat=g[3]+(np.arange(L.R0,L.R1+1)+.5)*g[5]
 rc=ring(*z.shape);proj=Transformer.from_crs(4326,32636,always_xy=True,allow_ballpark=False)
 X,Y=proj.transform(lon[rc[:,1]],lat[rc[:,0]])
 outer=np.column_stack((X-L.E0,Y-L.N0,z[rc[:,0],rc[:,1]])).astype('<f4')
 v,f,c,b2,mod,touch,rc2=extend(V,F,ids,cell,b,outer,L.STEP)
 require(np.array_equal(rc,rc2) and len(V)==421344 and len(v)==430794 and len(f)==850786 and len(b2)==10800 and not np.any(touch<312417),'expected actual counts/near untouched')
 cross,top=topology(v,f,b2);require(top['edges']==1281579,'expected edge count')
 nn=np.zeros(v.shape,float)
 for j in range(3):np.add.at(nn,f[:,j],cross)
 nn/=np.linalg.norm(nn,axis=1)[:,None]
 normals=np.column_stack((nn[:,0],nn[:,2],-nn[:,1])).astype('<f4')
 keep=np.ones(len(V),bool);keep[touch[touch<len(V)]]=False
 normals[:len(V)][keep]=Nold[keep]
 Pnew=np.column_stack((v[:,0],v[:,2],-v[:,1])).astype('<f4')
 require(np.array_equal(Pnew[:len(V)],Pold) and np.array_equal(normals[:len(V)][keep],Nold[keep]) and np.array_equal(f[:622592],F[:622592]) and np.array_equal(normals[:312417],Nold[:312417]),'exact unaffected legacy P/N/F')
 provenance=dict(source_doi='10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001',distributor_doi='10.5069/G93T9FD9',license='NASA CC0',raw_sha=L.SRC_SHA,L1_geometry=N,L1_glb=G,plan=hashfile(D/'PLAN.md'),source_window=[L.C0,L.R0,L.C1,L.R1],far_stride=8,outer_stride=1,near_exact=True,vertical_crs='EGM96 signed metres; raw unchanged',horizontal_crs='EPSG32636',origin=[L.E0,L.N0],modern_only=True,source_mask_unknown='NUM/SWB absent; invalid0; no refill; no identified modern pixels',curvature='flat UTM preserved; prior sag diagnostic precision HOLD, no geodetic test')
 write_glb(out/'halo.glb',Pnew,f,normals,provenance);verify=read_glb(out/'halo.glb',Pnew,f,normals)
 with (out/'geometry.npz').open('xb') as g:np.savez(g,V_world=v,V_glb=Pnew,N_glb=normals,F=f,outer=b2,coarse_ids=ids,cell_faces=c,B=B,h=old['h'],eye=L.EYE,outer_rowcol=rc,modified_face_ids=mod,affected_normal_ids=touch)
 jsonwrite(out/'RAW-RECEIPT.json',dict(geometry_sha=hashfile(out/'geometry.npz'),**verify,source_sha=L.SRC_SHA,L1_geometry=N,L1_glb=G,L1_helper=LS,plan_sha=hashfile(D/'PLAN.md'),source_file_sha=hashfile(P.Path(__file__)),topology=top,near_PNF_exact=True,all_legacy_P_exact=True,unaffected_old_F=len(F)-len(mod),unaffected_N=int(keep.sum()),new_outer_points=len(v)-len(V),outer_raw_native_exact=True,source_raw_minmax=[int(z.min()),int(z.max())],z_stored_minmax=[float(v[:,2].min()),float(v[:,2].max())],negative_stored=int((v[:,2]<0).sum()),elapsed_s=time.monotonic()-t))
 print('RAW RECEIPT',time.monotonic()-t,flush=True)
 hz=horizon(v,f,b2,B,out);jsonwrite(out/'horizon.json',hz);print('HORIZON',hz,time.monotonic()-t,flush=True)
 om=omits(z,lon,lat,v,f,c,proj,B);om['precision_gate']=bool(om['precision_gate']);jsonwrite(out/'omits.json',om);print('OMITS',om,time.monotonic()-t,flush=True)
 jsonwrite(out/'evidence.json',dict(status='PLANAR_GEOMETRY_AND_LOD_PASS' if hz['planar_boundary_occluded'] and om['precision_gate'] else 'HOLD',topology=top,horizon=hz,lod=om,prior_curvature_HOLD_not_retested=True,elapsed_s=time.monotonic()-t,no_render=True))
if __name__=='__main__':
 require(len(sys.argv)==2 and sys.argv[1] in ('preflight','actual'),'fixed mode')
 (selftest if sys.argv[1]=='preflight' else actual)(D/sys.argv[1])
