import pathlib as P,os,hashlib,json,math
os.environ['PROJ_NETWORK']='OFF'
import numpy as np
from osgeo import gdal
from pyproj import Transformer,network
D=P.Path(__file__).resolve().parent;ROOT=D.parent.parent.parent
OLD=ROOT/'terramesh-measured-eingedi-west-extension-private-20261225'
G=ROOT/'terramesh-measured-geodetic-g1-private-20261225'
SRC=ROOT/'terramesh-judea-dem-reference-private-20261225/source.tif'
SCREEN=ROOT/'terramesh-measured-silhouette-lod-private-20261225/old-screen.npz'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(OLD/'actual/geometry.npz')=='e08eb6ce37fee6168e53de9aacc16df5a8602cee7a0ddcce03c2c67f5a2627b3'
assert sha(OLD/'actual/west-display.glb')=='88816ef11c703f2aad5c6a78c7647f9476c8aa42abccc70ae5f1f7482bf39c70'
assert sha(SRC)=='5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21'
assert sha(SCREEN)=='7d11ac58eeacea657fd643e60da772e2a5a8f26b03a975ce888e74b542c2ce5f'
assert sha(D.parent/'crop/actual-crop.npz')=='e3590840a80351a4e9175d38b0b3ddda0d3f2f63d84fa48de801c43fd7749f05'
z=np.load(OLD/'actual/geometry.npz');V=z['V_world'];F=z['F'];rc=z['source_rowcol'];H=z['raw_H']
s=gdal.OpenEx(str(SRC),gdal.OF_RASTER|gdal.OF_READONLY);gt=s.GetGeoTransform();b=s.GetRasterBand(1);assert s.GetSpatialRef().GetAuthorityCode(None)=='4326' and s.GetMetadataItem('AREA_OR_POINT')=='Point' and gt[2]==gt[4]==0
raw=b.ReadAsArray();assert np.array_equal(raw[rc[:,0],rc[:,1]],H)
lon=gt[0]+(rc[:,1]+.5)*gt[1];lat=gt[3]+(rc[:,0]+.5)*gt[5]
network.set_network_enabled(False);tr=Transformer.from_crs(4326,32636,always_xy=True,allow_ballpark=False,only_best=True)
E,N=tr.transform(lon,lat,errcheck=True);assert np.isfinite(E).all() and np.isfinite(N).all()
uv64=np.column_stack(((E-716520)/11680,(N-3475620)/12460));uv=uv64.astype(np.float32)
e=np.asarray(uv,float)-uv64;maxm=float(np.max(np.abs(e)*np.array([11680,12460])))
# Actual saved 57,600 old first-hit rays; sampler coordinate convention identical.
s0=np.load(SCREEN);dep=s0['depth'];fi=s0['face'];eye=s0['eye'];B=s0['basis']
assert dep.shape==fi.shape==(180,320)
yy,xx=np.where(dep>0);d=dep[yy,xx];ids=F[fi[yy,xx]]
hor=math.tan(math.radians(42)/2);ver=hor*9/16
dir=B[2]+(((xx+.5)/160-1)*hor)[:,None]*B[0]+(((yy+.5)/90-1)*ver)[:,None]*B[1]
dir/=np.linalg.norm(dir,axis=1)[:,None];P3=eye+d[:,None]*dir
a,b,c=V[ids].astype(float).transpose(1,0,2)
v0=b-a;v1=c-a;v2=P3-a;dot=lambda a,b:np.einsum('ij,ij->i',a,b)
q00=dot(v0,v0);q01=dot(v0,v1);q11=dot(v1,v1);q20=dot(v2,v0);q21=dot(v2,v1);den=q00*q11-q01*q01
w1=(q11*q20-q01*q21)/den;w2=(q00*q21-q01*q20)/den;w0=1-w1-w2
W=np.column_stack((w0,w1,w2));Q=np.einsum('ij,ijk->ik',W,uv[ids].astype(float))
err=np.linalg.norm(P3-np.einsum('ij,ijk->ik',W,V[ids].astype(float)),axis=1)
# Blender saved depth/camera are float32 approximations, report only stable hits.
stable=(W.min(1)>=-1e-4)&(W.max(1)<=1.0001)&(err<=.02)
inside=stable&np.all((Q>=0)&(Q<1),axis=1)
crop=np.load(D.parent/'crop/actual-crop.npz');m=crop['valid_linear_support'];h,w=m.shape
idx=np.flatnonzero(inside);x=np.floor(Q[idx,0]*w).astype(int);y=np.floor((1-Q[idx,1])*h).astype(int)
ok=(x>=0)&(x<w)&(y>=0)&(y<h);ix=idx[ok];x=x[ok];y=y[ok];valid=m[y,x]
# Same authored 200m inward support ramp, nearest sampled mask.
m0=np.minimum.reduce([(x+.5)*10,(w-x-.5)*10,(y+.5)*10,(h-y-.5)*10]);q=np.clip(m0/200,0,1);weight=q*q*(3-2*q)*valid
np.savez(D/'uv.npz',uv=uv)
r={'source_geometry_exact':True,'signed_raw_source_H_exact':True,'source_raster_gt':list(gt),'source_crs':'EPSG4326→EPSG32636, offline always_xy','geometry_vertices':len(V),'source_UV_f32_max_coordinate_error_m':maxm,'uv_minmax':np.stack((uv.min(0),uv.max(0))).tolist(),'all_node_utm_inside_count':int(np.all((uv64>=0)&(uv64<1),axis=1).sum()),'uv_npz_sha':sha(D/'uv.npz'),'raw_crop_sha':sha(D.parent/'crop/actual-crop.npz'),'screen_ground_pixels':len(yy),'stable_screen_ground_pixels':int(stable.sum()),'screen_max_hit_plane_distance_m':float(err.max()),'screen_stable_crop_inside_pixels':len(ix),'screen_stable_valid_texture_pixels':int(valid.sum()),'screen_stable_positive_mask_pixels':int((weight>0).sum()),'screen_stable_full_mask_pixels':int((weight>=1).sum()),'screen_stable_integrated_mask_mean':float(weight.sum()/stable.sum()),'mask_formula':'SCL-safe nearest * smoothstep inward200m from crop box; UV outside CLIP'}
(D/'uv-receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
