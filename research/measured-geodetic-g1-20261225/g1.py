#!/usr/bin/env python3
"""Separate geodetic display; preserve exact signed orthometric source in private data."""
import pathlib as P,sys,time,math,struct,hashlib,os
os.environ['PROJ_NETWORK']='OFF'
import numpy as np
import pyproj
from pyproj import Transformer,network
from pyproj.transformer import TransformerGroup
from osgeo import gdal
D=P.Path(__file__).resolve().parent;ROOT=D.parent
L2=ROOT/'terramesh-measured-horizon-l2-private-20261225'
L1=ROOT/'terramesh-measured-horizon-lod-private-20261225'
sys.path[:0]=[str(L2),str(L1)]
import lod as L
from lod import require,hashfile,jsonwrite,digest,topology,interp,horizon,percent,write_glb,read_glb
from l2 import ring
L1_SHA='20dd6f354fee7853b2f7fa7e8ec5022401379d1a947b8a79be5b1311544a906f'
L2_SHA='e3bb6bbde725809dd7152a3e9dc0b9ce6392d3849e6d8aa41c204668e1585dbf'
OLD='4131cffe5ac5e7f056d9b7e27ae67eec076140d625284ea2f462e0c3905692bd'
GLB='9d5a8a4e23784b2895decef5b334ceaa24a7ccdf2333511e2c2cd5da63196c80'
GRID=P.Path('/usr/share/proj/egm96_15.gtx')
GRID_SHA='c02a6eb70a7a78efebe5adf3ade626eb75390e170bb8b3f36136a2c28f5326a0'
A=6378137.;FLAT=1/298.257223563;E2=FLAT*(2-FLAT)
EYE=np.array([0.,0.,120.])
CAM_B=np.array([[0.,-1.,0.],[-math.sin(L.PITCH),0.,math.cos(L.PITCH)],[math.cos(L.PITCH),0.,math.sin(L.PITCH)]])
FAR_CLIP=100000.
def maxabs(a):return float(np.max(np.abs(a)))
def model():
 network.set_network_enabled(False);require(not network.is_network_enabled(),'offline geoid')
 require(hashfile(GRID)==GRID_SHA,'pinned local geoid')
 raw=GRID.read_bytes();lat0,lon0,dy,dx,H,W=struct.unpack('>4d2i',raw[:40]);require((lat0,lon0,dy,dx,H,W)==(-90.,-180.,.25,.25,721,1440) and len(raw)==4153000,'GTX schema')
 grid=np.frombuffer(raw[40:],'>f4').reshape(H,W)
 group=TransformerGroup('EPSG:4326+5773','EPSG:4979',always_xy=True,allow_ballpark=False)
 require(group.best_available and len(group.transformers)==1 and not group.unavailable_operations,'unique local geoid best no fallback')
 vert=group.transformers[0];require(vert.accuracy==1 and 'Inverse of WGS 84 to EGM96 height (1)' in vert.description,'specified official vertical operation')
 grids=[g for op in vert.operations for g in op.grids]
 require(len(grids)==1 and grids[0].available and grids[0].short_name=='us_nga_egm96_15.tif' and P.Path(grids[0].full_name).resolve()==GRID,'actual pinned GTX alias')
 inv=Transformer.from_crs(4979,'EPSG:4326+5773',always_xy=True,allow_ballpark=False,only_best=True)
 ecef=Transformer.from_crs(4979,4978,always_xy=True,allow_ballpark=False,only_best=True)
 invxyz=Transformer.from_crs(4978,4979,always_xy=True,allow_ballpark=False,only_best=True)
 return grid,vert,inv,ecef,invxyz,dict(grid_sha=GRID_SHA,grid_bytes=len(raw),grid_header=[lat0,lon0,dy,dx,H,W],operation=vert.description,pipeline=vert.definition,operation_accuracy_m=vert.accuracy,grid_alias=grids[0].short_name,grid_url=grids[0].url,PROJ=pyproj.proj_version_str,pyproj=pyproj.__version__,network=False)
def interpgrid(grid,lon,lat):
 # GTX stored geoid undulations on node grid. Current source only interior of world grid.
 lon=np.asarray(lon);lat=np.asarray(lat);r=(lat+90.)*4;c=(lon+180.)*4
 i=np.floor(r).astype(int);j=np.floor(c).astype(int);u=r-i;v=c-j
 require(np.all((i>=0)&(i<720)&(j>=0)&(j<1439)),'GTX fixture/local region only')
 return (1-u)*((1-v)*grid[i,j].astype(float)+v*grid[i,j+1].astype(float))+u*((1-v)*grid[i+1,j].astype(float)+v*grid[i+1,j+1].astype(float))
def xyz_analytic(lon,lat,h):
 lo=np.deg2rad(lon);la=np.deg2rad(lat);N=A/np.sqrt(1-E2*np.sin(la)**2)
 return np.stack(((N+h)*np.cos(la)*np.cos(lo),(N+h)*np.cos(la)*np.sin(lo),(N*(1-E2)+h)*np.sin(la)),axis=-1)
def renu(lon,lat):
 lo=math.radians(lon);la=math.radians(lat);s,c=math.sin(lo),math.cos(lo);p,q=math.sin(la),math.cos(la)
 return np.array([[-s,c,0.],[-p*c,-p*s,q],[q*c,q*s,p]])
def forward(lon,lat,H,m,check=False):
 grid,vert,iv,toxyz,ix,meta=m
 x,y,h=vert.transform(lon,lat,H,errcheck=True);h=np.asarray(h)
 angle_drift=max(maxabs(np.asarray(x)-lon),maxabs(np.asarray(y)-lat))
 require(np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(h).all() and angle_drift<=1e-12,'vertical only, represented angle roundtrip')
 # Preserve native horizontal coordinates exactly; PROJ intermediate angular roundtrip is not a horizontal datum shift.
 xyz=np.stack(toxyz.transform(lon,lat,h,errcheck=True),axis=-1)
 require(np.isfinite(xyz).all(),'finite ECEF')
 if not check:return xyz,h
 N=interpgrid(grid,lon,lat);eg=maxabs(h-np.asarray(H)-N);ec=maxabs(xyz-xyz_analytic(lon,lat,h))
 require(eg<=1e-8 and ec<=1e-8,'independent geoid/ECEF parity')
 lo,la,h2=ix.transform(xyz[...,0],xyz[...,1],xyz[...,2],errcheck=True)
 lo2,la2,H2=iv.transform(lo,la,h2,errcheck=True)
 ang=max(maxabs(np.asarray(lo2)-lon),maxabs(np.asarray(la2)-lat));hh=maxabs(np.asarray(H2)-H)
 require(ang<=1e-10 and hh<=1e-6,'ECEF and vertical inverse roundtrip')
 return xyz,h,dict(vertical_output_angle_drift_max_deg=angle_drift,geoid_independent_max_abs_m=eg,ecef_analytic_max_abs_m=ec,inverse_lonlat_max_abs_deg=ang,inverse_H_max_abs_m=hh)
def frame(m,lon,lat,H):
 xyz,h,ev=forward(np.array([lon,lon]),np.array([lat,lat]),np.array([H,H+120.]),m,check=True)
 R=renu(lon,lat);require(maxabs(R@R.T-np.eye(3))<1e-14 and abs(np.linalg.det(R)-1)<1e-14,'orthonormal ENU')
 eye=(xyz[1]-xyz[0])@R.T;require(maxabs(eye-EYE)<=1e-8,'geodetic native ground+120 actual eye')
 return xyz[0],R,dict(origin_lonlat=[lon,lat],origin_H_m=H,origin_ellipsoidal_h_m=float(h[0]),eye_ellipsoidal_h_m=float(h[1]),actual_eye_ENU=eye.tolist(),represented_eye=EYE.tolist(),max_eye_error_m=maxabs(eye-EYE),**ev)
def rowcol(old):
 nr,nc=old['coarse_ids'].shape;V=old['V_world'];rc=np.full((len(V),2),-1,np.int32)
 rr,cc=np.meshgrid(np.arange(L.RA,L.RB+1),np.arange(L.CA,L.CB+1),indexing='ij')
 rc[:rr.size]=np.column_stack((rr.ravel(),cc.ravel()))
 def assign(ids,r,c):
  ids=np.asarray(ids).ravel();p=np.column_stack((np.asarray(r).ravel(),np.asarray(c).ravel()))
  present=rc[ids,0]>=0;require(np.array_equal(rc[ids[present]],p[present]),'source ID assignments consistent')
  rc[ids]=p
 ri,ci=np.meshgrid(np.arange(L.R0,L.R1+1,L.STEP),np.arange(L.C0,L.C1+1,L.STEP),indexing='ij')
 require(ri.shape==(nr,nc),'coarse source grid')
 assign(old['coarse_ids'],ri,ci)
 bord=old['outer_rowcol']+np.array([L.R0,L.C0]);assign(old['outer'],bord[:,0],bord[:,1])
 require((rc[:,0]>=L.R0).all() and (rc[:,0]<=L.R1).all() and (rc[:,1]>=L.C0).all() and (rc[:,1]<=L.C1).all() and len(np.unique(rc,axis=0))==len(V),'every unique native source ID')
 require(np.array_equal(rc[old['outer']],ring(L.R1-L.R0+1,L.C1-L.C0+1)+np.array([L.R0,L.C0])),'native outer order exact')
 return rc
def check_f32(enu64,enu,origin,R,H,m):
 er=maxabs(enu.astype(float)-enu64);require(er<=.01,'display f32 quantization')
 p=enu.astype(float)@R+origin
 _,_,iv,_,ix,_=m
 lon,lat,h=ix.transform(p[:,0],p[:,1],p[:,2],errcheck=True)
 _,_,z=iv.transform(lon,lat,h,errcheck=True)
 herr=maxabs(np.asarray(z)-H);require(herr<=.01,'f32 native H reconstruction numerical only')
 return dict(f32_coordinate_max_abs_m=er,roundtrip_orthometric_H_from_f32_max_abs_m=herr)
def omits(z,lon,lat,V,F,cells,m,origin,R):
 R0,R1,C0,C1,k=L.R0,L.R1,L.C0,L.C1,L.STEP;RA,RB,CA,CB=L.RA,L.RB,L.CA,L.CB
 delta=[];screen=[];unmatched=0;unmatched_view=0;n=0;visible=0;C=np.arange(C0,C1+1)
 for start in range(0,len(lat),48):
  rr,cc=np.meshgrid(np.arange(R0+start,min(R1+1,R0+start+48)),C,indexing='ij')
  stored=((rr>=RA)&(rr<=RB)&(cc>=CA)&(cc<=CB))|(((rr-R0)%k==0)&((cc-C0)%k==0))|(rr==R0)|(rr==R1)|(cc==C0)|(cc==C1)
  r=rr[~stored];c=cc[~stored]
  if len(r)==0:continue
  H=z[r-R0,c-C0].astype(float);xyz,_=forward(lon[c-C0],lat[r-R0],H,m)
  pos=((xyz-origin)@R.T).astype(np.float32).astype(float);xy=pos[:,:2];zs=pos[:,2]
  ri=np.minimum((r-R0)//k,cells.shape[0]-1);ci=np.minimum((c-C0)//k,cells.shape[1]-1)
  val=interp(xy,V,F,cells,ri,ci);ok=np.isfinite(val);n+=len(ok);unmatched+=int(np.count_nonzero(~ok))
  a=(pos-EYE)@CAM_B.T;b=(np.column_stack((xy,np.where(ok,val,zs)))-EYE)@CAM_B.T
  def vis(p):return (p[:,2]>=1.)&(np.abs(p[:,0])<=L.T*p[:,2])&(np.abs(p[:,1])<=L.TY*p[:,2])
  va=vis(a);vb=vis(b);unmatched_view+=int(np.count_nonzero(~ok&va));v=ok&(va|vb);visible+=int(np.count_nonzero(v));delta.append((val[ok]-zs[ok]).astype(np.float32))
  if v.any():
   sa=a[v,:2]/a[v,2,None];sb=b[v,:2]/b[v,2,None];screen.append(np.linalg.norm(sa-sb,axis=1)*(320/(2*L.T)))
 h=np.concatenate(delta);s=np.concatenate(screen);require(n==6822991 and len(h)+unmatched==n,'same omitted raw identities')
 return dict(omitted_native_count=n,matched_count=len(h),unmatched_count=unmatched,unmatched_raw_view=unmatched_view,interpolation_signed_ENU_U_m=percent(h),view_screen_error_px=percent(s),screen_count=visible,precision_gate=bool(len(s)>0 and np.quantile(s,.95)<=1 and s.max()<=5 and unmatched==0),no_extrapolation=True)
def ray_skyline(V,F,eye,h):
 # 401 actual ray/PL intersections, true azimuth relative to same east horizontal camera.
 E=np.concatenate((F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]));a=np.minimum(E[:,0],E[:,1]).astype(np.uint64);b=np.maximum(E[:,0],E[:,1]).astype(np.uint64)
 key=np.unique((a<<np.uint64(32))|b);i=(key>>np.uint64(32)).astype(np.int64);j=(key&np.uint64(0xffffffff)).astype(np.int64)
 p=V[i].astype(float)-np.r_[eye[:2],0.];q=V[j].astype(float)-np.r_[eye[:2],0.]
 lateral=np.array([h[1],-h[0]]);long=h[:2];u=np.column_stack((p[:,:2]@long,p[:,:2]@lateral));v=np.column_stack((q[:,:2]@long,q[:,:2]@lateral))
 sel=np.maximum(u[:,0],v[:,0])>0;u=u[sel];v=v[sel];pz=p[sel,2];qz=q[sel,2]
 aa=np.arctan2(u[:,1],u[:,0]);bb=np.arctan2(v[:,1],v[:,0]);lo=np.minimum(aa,bb);hi=np.maximum(aa,bb);wrap=hi-lo>math.pi
 out=[];distance=[];witness=[];collinear_count=0
 for theta in np.linspace(-math.radians(25),math.radians(25),401):
  ix=np.flatnonzero(((lo<=theta)&(hi>=theta)&~wrap)|wrap)
  ray=np.array([math.cos(theta),math.sin(theta)]);a0=u[ix];dv=v[ix]-a0;den=dv[:,0]*ray[1]-dv[:,1]*ray[0];num=-(a0[:,0]*ray[1]-a0[:,1]*ray[0])
  t=np.divide(num,den,out=np.full(len(ix),np.nan),where=den!=0)
  hit=(t>=0)&(t<=1);jj=ix[hit];t=t[hit];d=(u[jj]+t[:,None]*(v[jj]-u[jj]))@ray;z=pz[jj]+t*(qz[jj]-pz[jj])
  # Collinear actual edge: both endpoint elevations eligible; no omission of line interval maxima.
  col=ix[(den==0)&(num==0)]
  if len(col):
   collinear_count+=len(col);d=np.r_[d,u[col]@ray,v[col]@ray];z=np.r_[z,pz[col],qz[col]]
  ok=d>1e-6;d=d[ok];z=z[ok];require(len(d)>0,'ray hits')
  slope=(z-eye[2])/d;best=int(np.argmax(slope));alpha=math.atan(float(slope[best]))
  yy=(-math.sin(L.PITCH)*math.cos(theta)+math.cos(L.PITCH)*math.tan(alpha))/(math.cos(L.PITCH)*math.cos(theta)+math.sin(L.PITCH)*math.tan(alpha))
  out.append(yy*320/(2*L.T));distance.append(float(d.max()));witness.append(float(d[best]))
 return np.array(out),np.array(distance),np.array(witness),int(collinear_count)
def selftest(out):
 out.mkdir();require(hashfile(L1/'lod.py')==L1_SHA and hashfile(L2/'l2.py')==L2_SHA,'exact helper sources')
 m=model()
 # Known WGS84 axes and inverse roundoff independent of chosen camera.
 a=xyz_analytic(np.array([0.,90.,0.]),np.array([0.,0.,90.]),np.zeros(3))
 require(maxabs(a-np.array([[A,0.,0.],[0.,A,0.],[0.,0.,A*(1-FLAT)]]))<1e-8,'analytic ellipsoid axes')
 lon=np.array([35.300555555634666,35.2,35.9]);lat=np.array([31.666388888886825,31.5,31.9]);H=np.array([463.,-400.,1000.])
 x,h,ev=forward(lon,lat,H,m,True);require(h[1]<0 and maxabs(h-(H+np.array([19.733548418987773,18.940703201293942,20.679113311767594])))<1e-9,'EGM independent fixed reference, negative H')
 origin,R,fr=frame(m,float(lon[0]),float(lat[0]),float(H[0]))
 # Actual curved small geographic grid around camera. Separate native H, ENU projected disk.
 lon2,lat2=np.meshgrid(np.linspace(lon[0]-.002,lon[0]+.002,5),np.linspace(lat[0]+.002,lat[0]-.002,5))
 h0=np.arange(25,dtype=np.int16)-12;xyz,_,parity=forward(lon2.ravel(),lat2.ravel(),h0.astype(float),m,True);u=(xyz-origin)@R.T;v=u.astype('<f4')
 a=(np.arange(4)[:,None]*5+np.arange(4)[None,:]).ravel();f=np.empty((32,3),np.uint32);f[0::2]=np.column_stack((a,a+5,a+6));f[1::2]=np.column_stack((a,a+6,a+1));rc=ring(5,5);b=rc[:,0]*5+rc[:,1];_,top=topology(v,f,b)
 require(top['vertices']==25 and top['faces']==32 and top['boundary_edges']==16,'curved actual fixture topology')
 q=check_f32(u,v,origin,R,h0,m)
 cells=np.arange(32,dtype=np.int32).reshape(4,4,2);xy=np.array([v[f[0],:2].astype(float).mean(axis=0),[1e6,1e6]])
 z=interp(xy,v,f,cells,np.array([0,0]),np.array([0,0]));require(np.isfinite(z[0]) and np.isnan(z[1]),'curved in-PL sample / outside rejected')
 L.selftest(out/'l1-inherited')
 jsonwrite(out/'selftest.json',dict(status='PASS',datum=m[-1],three_point_sign=h.tolist(),axis_test=True,ground_eye=fr,datum_parity=ev,curved_mesh=top,curved_parity=parity,**q,inherited_exact_frustum=True,interpolation_inside_outside=True))
def actual(out):
 # Parent explicit continue required before invoking actual.
 t=time.monotonic();out.mkdir()
 require(hashfile(L1/'lod.py')==L1_SHA and hashfile(L2/'l2.py')==L2_SHA and hashfile(L2/'actual/geometry.npz')==OLD and hashfile(L2/'actual/halo.glb')==GLB and hashfile(L.SRC)==L.SRC_SHA,'pinned L2/input source')
 old=np.load(L2/'actual/geometry.npz');Vflat=old['V_world'];F=old['F'];bd=old['outer'];cells=old['cell_faces'];Bflat=old['B'];hflat=old['h'];eyeflat=old['eye']
 require(len(Vflat)==430794 and len(F)==850786 and len(bd)==10800 and np.array_equal(eyeflat,L.EYE),'L2 actual topology/camera')
 rc=rowcol(old)
 ds=gdal.OpenEx(str(L.SRC),gdal.OF_RASTER|gdal.OF_READONLY);g=ds.GetGeoTransform();band=ds.GetRasterBand(1)
 require(ds.GetSpatialRef().GetAuthorityCode(None)=='4326' and ds.GetMetadataItem('AREA_OR_POINT')=='Point' and band.DataType==gdal.GDT_Int16 and band.GetNoDataValue()==-32768 and band.GetUnitType()=='m' and g[2]==g[4]==0,'raw source schema')
 z=band.ReadAsArray(L.C0,L.R0,L.C1-L.C0+1,L.R1-L.R0+1);mask=band.GetMaskBand().ReadAsArray(L.C0,L.R0,L.C1-L.C0+1,L.R1-L.R0+1)
 require(z.dtype==np.int16 and np.all(mask!=0) and not np.any(z==-32768),'valid source, no fill/mask edit')
 lon=g[0]+(np.arange(L.C0,L.C1+1)+.5)*g[1];lat=g[3]+(np.arange(L.R0,L.R1+1)+.5)*g[5]
 lo=lon[rc[:,1]-L.C0];la=lat[rc[:,0]-L.R0];H=z[rc[:,0]-L.R0,rc[:,1]-L.C0]
 require(np.array_equal(H.astype(np.float32),Vflat[:,2]),'signed every native source H exact')
 pr=Transformer.from_crs(4326,32636,always_xy=True,allow_ballpark=False);X,Y=pr.transform(lo,la)
 require(np.array_equal(np.column_stack((X-L.E0,Y-L.N0)).astype('<f4'),Vflat[:,:2]),'old planar native coordinates exact')
 camH=int(z[1201-L.R0,1082-L.C0]);require(camH==463,'camera ground signed native exact')
 m=model();xyz,h,parity=forward(lo,la,H.astype(float),m,True)
 origin,R,fr=frame(m,float(lon[1082-L.C0]),float(lat[1201-L.R0]),float(camH))
 U=(xyz-origin)@R.T;V=U.astype('<f4');quant=check_f32(U,V,origin,R,H,m)
 ground=np.flatnonzero((rc[:,0]==1201)&(rc[:,1]==1082));require(len(ground)==1 and maxabs(U[ground])<=1e-8,'source camera ground vertex maps ENU origin')
 cross,top=topology(V,F,bd);require(top['edges']==1281579 and top['vertex_link_components']==430794,'same actual F/topology')
 N=np.zeros(V.shape,float)
 for j in range(3):np.add.at(N,F[:,j],cross)
 N/=np.linalg.norm(N,axis=1)[:,None];require(np.isfinite(N).all() and np.all(N[:,2]>0),'actual upward normals')
 Nglb=np.column_stack((N[:,0],N[:,2],-N[:,1])).astype('<f4');Pglb=np.column_stack((V[:,0],V[:,2],-V[:,1])).astype('<f4')
 cam=(V.astype(float)-EYE)@CAM_B.T;maxdepth=float(cam[:,2].max());require(maxdepth<FAR_CLIP,'far clipping includes all positive geometry depth')
 provenance=dict(source_doi='10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001',distribution_doi='10.5069/G93T9FD9',license='NASA CC0',raw_source_sha=L.SRC_SHA,flat_L2_glb=GLB,flat_L2_geometry=OLD,raw_H_preserved_separate=True,datum=m[-1],display='WGS84 ECEF to local east/up/-north (GLB), derived separate',origin_frame=fr,same_F_source=True,source_mask_unknown='NUM/SWB unaudited, no fills/road reconstruction',historical=False,earth='ellipsoid + existing EGM96 only; no atmosphere or beyond tile',camera_far_clip_m=FAR_CLIP)
 write_glb(out/'enu-display.glb',Pglb,F,Nglb,provenance);verify=read_glb(out/'enu-display.glb',Pglb,F,Nglb)
 with (out/'geometry.npz').open('xb') as f:np.savez(f,V_world=V,V_ENU64=U,V_glb=Pglb,N_glb=Nglb,F=F,outer=bd,source_rowcol=rc,raw_H=H,lon=lo,lat=la,geoid_N=h-H,ellipsoid_h=h,origin_ECEF=origin,R_ENU=R,B=CAM_B,eye=EYE,cell_faces=cells)
 jsonwrite(out/'RAW-RECEIPT.json',dict(geometry_sha=hashfile(out/'geometry.npz'),**verify,source_sha=L.SRC_SHA,plan_sha=hashfile(D/'PLAN.md'),source_file_sha=hashfile(P.Path(__file__)),old_geometry=OLD,old_glb=GLB,datum=m[-1],frame=fr,topology=top,source_H_native_exact=True,F_exact=True,raw_H_dtype=str(H.dtype),raw_H_minmax=[int(H.min()),int(H.max())],raw_H_negative=int((H<0).sum()),geoid_N_minmax=[float((h-H).min()),float((h-H).max())],parity=parity,quantization=quant,max_positive_camera_depth_m=maxdepth,far_clip_m=FAR_CLIP,elapsed_s=time.monotonic()-t))
 print('RAW RECEIPT',time.monotonic()-t,flush=True)
 # Reuse exact represented finite frustum/interval proof in isolated new coordinate frame ONLY.
 oldeye=L.EYE
 try:
  L.EYE=EYE.copy();hz=horizon(V,F,bd,CAM_B,out)
 finally:L.EYE=oldeye
 jsonwrite(out/'horizon.json',hz);print('HORIZON',hz,time.monotonic()-t,flush=True)
 om=omits(z,lon,lat,V,F,cells,m,origin,R);jsonwrite(out/'omits.json',om);print('OMITS',om,time.monotonic()-t,flush=True)
 p,pd,pw,pc=ray_skyline(Vflat,F,eyeflat,hflat);q,qd,qw,qc=ray_skyline(V,F,EYE,np.array([1.,0.,0.]))
 diag=dict(rays=401,planar_vs_enu_signed_skyline_pixel_delta=percent(q-p),abs_delta_px_max=maxabs(q-p),planar_outer_range_m=[float(pd.min()),float(pd.max())],enu_outer_range_m=[float(qd.min()),float(qd.max())],planar_sky_witness_range_m=[float(pw.min()),float(pw.max())],enu_sky_witness_range_m=[float(qw.min()),float(qw.max())],collinear_edge_ray_counts=[pc,qc],model_difference_only=True)
 with (out/'ray-diagnostic.npz').open('xb') as f:np.savez(f,planar_px=p,enu_px=q,planar_outer_m=pd,enu_outer_m=qd,planar_witness_m=pw,enu_witness_m=qw)
 jsonwrite(out/'skyline-diagnostic.json',diag);print('SKYLINE',diag,time.monotonic()-t,flush=True)
 jsonwrite(out/'evidence.json',dict(status='MODELED_GEODETIC_DISPLAY_LIMITED_PASS' if hz['planar_boundary_occluded'] and om['precision_gate'] else 'HOLD',raw_H_immutable=True,F_exact=True,datum=m[-1],frame=fr,topology=top,datum_parity=parity,numerical_quantization=quant,horizon=hz,lod=om,skyline=diag,max_positive_camera_depth_m=maxdepth,far_clip_m=FAR_CLIP,geodetic_true_skyline_unverified=True,elapsed_s=time.monotonic()-t,no_render=True))
if __name__=='__main__':
 require(len(sys.argv)==2 and sys.argv[1] in ('preflight','actual'),'fixed mode')
 (selftest if sys.argv[1]=='preflight' else actual)(D/sys.argv[1])
