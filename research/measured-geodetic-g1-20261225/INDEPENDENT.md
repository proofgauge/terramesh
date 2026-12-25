# Independent G1 serialized readback + separate fixed high-camera test, 2026-12-25 JST
Read-only scripts, no generator rerun/import, no mesh generation or modification, no source/data acquisition, no rendering/no actual Blender camera initialization. Existing frozen source/L2/G1 inputs used; local PROJ_NETWORK=OFF. All source scripts below executed via stdin under /usr/bin/python3 -B, OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1. G1 geometry SHA adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426 and GLB a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0. All original G1/flat L2/near/DEM/GTX files read only.

## Actual G1 independent source/geometry/low framing
Part1 15.307929s: all expected hashes including source and source PLAN agree; actual GLB accessor P/N/F, same immutable L2 topology/source rowcol all exact, all430794 stored raw signed Int16 EGM96 H verified at exact raw raster source indices, source H=463m and ellipsoid h=482.7335484189634 at low origin. Direct raw big-endian GTX bilinear vs saved geoid max abs2.0961011e−13m; strict local GDAL OSR all points h equality diff0.0, WGS84 formula versus independent OSR ECEF max diff0, estimated ENU64 versus saved diff0; inverse f64 max ang8.5265128e−14deg, H6.0485945e−9m, display f32 max per-axis0.0039061732m and norm0.0043208973m; f32 recovered orthometric H max6.913289996646199e−5m. These are numerical consistency errors, not geospatial field accuracy; official transformation accuracy metadata1m, raster/data/weather historic limitations persist. All actual curved normals independently area-weighted accumulator exact diff0. Topology 430794 vertices, 850786 triangles, 1281579 edges, 430794 single links, 10800 simple perimeter edges, Euler1, total projected area 5882860511.662273m², minimum projected area403.74185276031494m². All actual low camera 10800 boundary segments rational clipping, 2006 in-frame, 2102 original exact witness rational intervals independently matched and closed union [0,1] without tolerance; strict whole triangle camera-depth min separation207.22477900566577m, every witness has depth within near1 far100000. Extra actual low clip-plane check: max positive depth66506.85034373058m, far margin33493.14965626942m; near-plane rectangular frustum AABB intersects zero triangle AABBs, so neither near nor far introduces a new cut. Low boundary hidden in fixed mathematical G1 finite surface. Actual renderer camera/intrinsics still must be checked.

Part2 14.829735s: direct local GTX interpolation and independent ECEF formula for all actual omitted source points, same ENU f32 quantization as original methodology; existing actual F and independent barycentric search by coarse cell+neighbor. 6,822,991 omitted raw positions all matched 0 unmatched all counts; signed common ENU-U difference min−150.87486267089844 max+193.59677124023438m RMSE8.696045676341235m p95 abs19.125423431396484m mean−.0007986968848854303m. Low raw-or-interp in-frustum projection sample errors n2,427,142 min2.4548396775724353e−8 px max3.0406542959945746px RMSE0.0773390500848483px p95 0.1484013350944351px mean.03760742296576394px, original aggregate match. This metric is common ENU-axis-up displacement at identical common ENU XY, NOT same-geodetic-lonlat local up orthometric/ellipsoidal height discrepancy. No dense reference or per-native local geodetic-up check performed. 401-ray actual G1 vs L2 serialized PL skyline diagnostic by independent oriented ray-edge intersections matched all six stored arrays: pixels max5.329e−15, distance max1.4552e−11m, collinear counts0/0; signed difference−1.688587943938126..−0.9229449118078339px, RMSE1.1916824061723148px, p95abs1.5755024976065588px, mean−1.175530479469546px; actual G1 outer ray distance66284.21927627063..73356.62763601352m vs flat66303.14541787705..73374.60686277194m. This is difference between two finite display models, not quantitative match to full dense native or physical skyline, L1 flat curvature HOLD remains historical. No high omission claim; no art score.

## Independent new high-camera geometry proof
Design locked beforehand in the separately frozen geodetic-display independent design: old UTM high eye(E0−5000,N0,H3339), old target(E0,N0,H166.5), transform physical points via inverse UTM geoid-to-ellipsoid and ECEF into the SAME G1 ENU, camera local up at high eye. hFOV35, 320×180, near1/far100000. Source input/scenes immutable; proof is mathematical actual saved f32 geometry and fixed f64 specified camera ONLY, not Blender's final actual matrix. Initial script ran all assertions including high edge exclusion and all-rays graph proof successfully and then failed serializing summary because 'q' tuple shadowed geo_input array in loop. Original exact failed source below preserved. Parent authorized summary-variable-name correction only; new execution exact same proof gates and geometry (copy 'geo_input=q.copy()' immediately before loop and use 'geo_input.tolist()' in summary), output succeeded 2.696247s. Raw result JSON saved FIRST at the separately saved high-camera raw receipt SHA256 661ea39b31d005b1202420cc089c7864478e37a307e38f20f8705892d4f95615. All actual 10800 outer edges included in six-plane exact rational clipping; all excluded, 0 clipped, all single-plane exclusions with conservative min 6783.59099154141m-equivalent, far margin38997.11444509981m and near clip plane AABB candidate0. The actual mesh disk is a continuous graph over interior of tested simple boundary. Native outer row/column order proves nonintersecting conservative inner rectangle [−10184.6259765625,−39768.80078125]..[66045.9453125,36901.9375]m, all edges individually strictly separated on matching cardinal side, native origin internal. Eye/near rectangle above all terrain (near plane minimum up minus max terrain =2409.9090114784503m), all actual four corner rays point down, intersections with below-global-min horizontal plane z=−1041.06591796875m are strictly inside same inner rectangle, min corner margin11427.718218741124m, ray parameter depth5713.819..10149.0147m within near/far. All interior ray intersections with the plane lie in that convex quadrilateral; each ray segment lies in same rectangle and crosses continuous terrain from above to below. Hence all high camera rays hit terrain, no visible finite edge or sky for this exact specified matrix. This proof is stronger than just sampled rays. Actual Blender imported camera/projection values and mesh readback are not yet verified, so do not state renderer passed. Do not use S1 fog/color to hide finite edge; exact or conservative actual camera matrix check still required. No new trial render permitted by this evidence alone. G1 low dense-native horizon and geographic same-lonlat omission/field accuracy scope remain untested.
High precise raw values preserved in separate JSON note. G1 plan, earlier candidate/failed source and user-delivered measured data unchanged. Source scripts below omit no actual code involved.
## Actual G1 Part 1 source
```python
import pathlib, hashlib, json, math, struct, time
from fractions import Fraction as R
from collections import defaultdict
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from osgeo import gdal, osr
gdal.UseExceptions(); osr.UseExceptions()
t0=time.monotonic()
D=pathlib.Path('terramesh-measured-geodetic-g1-private-20261225')
L=D.parent/'terramesh-measured-horizon-l2-private-20261225'/'actual'
A=D/'actual'; N=D.parent/'terramesh-measured-nasadem-private-20261225'/'actual'
S=D.parent/'terramesh-judea-dem-reference-private-20261225'/'source.tif'
rec=json.loads((A/'RAW-RECEIPT.json').read_text())
ev=json.loads((A/'evidence.json').read_text())
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
assert sha(A/'geometry.npz')==rec['geometry_sha']=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'
assert sha(A/'enu-display.glb')==rec['glb_sha256']=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
assert sha(S)==rec['source_sha']=='5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21'
assert sha(L/'geometry.npz')==rec['old_geometry']=='4131cffe5ac5e7f056d9b7e27ae67eec076140d625284ea2f462e0c3905692bd'
assert sha(L/'halo.glb')==rec['old_glb']=='9d5a8a4e23784b2895decef5b334ceaa24a7ccdf2333511e2c2cd5da63196c80'
assert sha(N/'geometry.npz')=='01f4b37d9615b2b65d782d092cb92df354b5d56d9a27155eb5fafb3c9a8c4481'
assert sha(N/'measured.glb')=='68d9e4f5f39360295e067f3807fde33bd97c6e459d954b055e29d308cccdff2d'
assert sha(D/'PLAN.md')==rec['plan_sha'] and sha(D/'g1.py')==rec['source_file_sha']
with np.load(A/'geometry.npz',allow_pickle=False) as a:
    V=a['V_world']; V64=a['V_ENU64']; G=a['V_glb']; T=a['N_glb']; F=a['F']; O=a['outer']; cf=a['cell_faces']; B=a['B']; eye=a['eye']
    rc=a['source_rowcol']; rawH=a['raw_H']; lon=a['lon']; lat=a['lat']; geoid=a['geoid_N']; hh=a['ellipsoid_h']; origin=a['origin_ECEF']; rot=a['R_ENU']
with np.load(L/'geometry.npz',allow_pickle=False) as old:
    OV=old['V_world']; OF=old['F']; OC=old['coarse_ids']; Ocf=old['cell_faces']; OO=old['outer']; border=old['outer_rowcol']
    assert np.array_equal(F,OF) and np.array_equal(O,OO) and np.array_equal(cf,Ocf)
with np.load(N/'geometry.npz',allow_pickle=False) as n:
    nv=len(n['V_world']); nf=len(n['F']); nz=n['raw_z']
    assert np.array_equal(F[:nf],n['F'])
assert V.shape==(430794,3) and F.shape==(850786,3) and O.shape==(10800,)
assert np.array_equal(V,V64.astype(np.float32))
assert (np.isfinite(V).all() and np.isfinite(T).all() and np.min(F)>=0 and np.max(F)<len(V))
assert np.array_equal(G,V[:,[0,2,1]]*np.array([1,1,-1],np.float32))
def unpackglb(p,G,T,F):
    x=p.read_bytes()
    assert struct.unpack_from('<4sII',x)==(b'glTF',2,len(x))
    jl,jt=struct.unpack_from('<II',x,12); assert jt==0x4e4f534a
    doc=json.loads(x[20:20+jl])
    bl,bt=struct.unpack_from('<II',x,20+jl); assert bt==0x004e4942 and 28+jl+bl==len(x)
    prim=doc['meshes'][0]['primitives'][0]; assert prim['mode']==4
    for k,arr,typ,dt in [(prim['attributes']['POSITION'],G,5126,'<f4'),(prim['attributes']['NORMAL'],T,5126,'<f4'),(prim['indices'],F,5125,'<u4')]:
        a=doc['accessors'][k]; q=doc['bufferViews'][a['bufferView']]
        assert a['componentType']==typ and (a['count']*(3 if a['type']=='VEC3' else 1))==arr.size
        assert q['buffer']==0 and q['byteLength']==arr.nbytes and q.get('byteStride',12 if a['type']=='VEC3' else 4)==(12 if a['type']=='VEC3' else 4)
        offset=28+jl+q.get('byteOffset',0)+a.get('byteOffset',0)
        assert np.array_equal(np.frombuffer(x,dtype=dt,count=arr.size,offset=offset).reshape(arr.shape),arr)
unpackglb(A/'enu-display.glb',G,T,F)
assert np.max(np.abs(B@B.T-np.eye(3)))<1e-14 and np.array_equal(eye,[0,0,120])
pitch=math.radians(-2)
assert np.array_equal(B,np.array([[0,-1,0],[-math.sin(pitch),0,math.cos(pitch)],[math.cos(pitch),0,math.sin(pitch)]]))
# Source-native ID reconstruction independently from L2 raw index ledger.
ds=gdal.OpenEx(str(S),gdal.OF_RASTER|gdal.OF_READONLY); bnd=ds.GetRasterBand(1); gt=ds.GetGeoTransform()
assert ds.GetMetadataItem('AREA_OR_POINT')=='Point' and bnd.GetNoDataValue()==-32768
R0,R1,C0,C1=3,2499,694,3598
ra,rb,ca,cb=947,1459,854,1462
raw=bnd.ReadAsArray(C0,R0,C1-C0+1,R1-R0+1)
assert raw.dtype==np.int16 and np.all(bnd.GetMaskBand().ReadAsArray(C0,R0,C1-C0+1,R1-R0+1)) and not np.any(raw==-32768)
assert np.array_equal(raw[ra-R0:rb-R0+1,ca-C0:cb-C0+1],nz)
assert rc.shape==(len(V),2) and len(np.unique(rc,axis=0))==len(V)
nrr,ncc=np.indices(nz.shape)
assert np.array_equal(rc[:nv],np.column_stack(((nrr+ra).ravel(),(ncc+ca).ravel())))
rr,cc=np.indices(OC.shape)
assert np.array_equal(rc[OC],np.stack((rr*8+R0,cc*8+C0),axis=-1))
assert np.array_equal(rc[O],border+[R0,C0])
assert np.array_equal(rawH,raw[rc[:,0]-R0,rc[:,1]-C0]) and np.array_equal(rawH,OV[:,2])
assert rawH.dtype==np.int16 and (int(rawH.min()),int(rawH.max()))==tuple(rec['raw_H_minmax']) and int((rawH<0).sum())==rec['raw_H_negative']
assert np.array_equal(lon,gt[0]+(rc[:,1]+.5)*gt[1]) and np.array_equal(lat,gt[3]+(rc[:,0]+.5)*gt[5])
# Direct local GTX parser + alternate direct mathematical geoid interpolation.
gp=pathlib.Path('/usr/share/proj/egm96_15.gtx'); assert sha(gp)==rec['datum']['grid_sha']=='c02a6eb70a7a78efebe5adf3ade626eb75390e170bb8b3f36136a2c28f5326a0'
with gp.open('rb') as x:
    y0,x0,dy,dx,nr,nc=struct.unpack('>ddddii',x.read(40));grid=np.frombuffer(x.read(),dtype='>f4').reshape(nr,nc)
assert [y0,x0,dy,dx,nr,nc]==rec['datum']['grid_header'] and nr==721 and nc==1440
def N_direct(lo,la):
    i=(la-y0)/dy;j=(lo-x0)/dx
    ii=np.floor(i).astype(int);jj=np.floor(j).astype(int); f=i-ii;g=j-jj
    assert np.min(ii)>=0 and np.max(ii)<nr-1 and np.min(jj)>=0 and np.max(jj)<nc-1
    aa=grid[ii,jj].astype(np.float64); bb=grid[ii,jj+1].astype(np.float64);cc=grid[ii+1,jj].astype(np.float64);dd=grid[ii+1,jj+1].astype(np.float64)
    return aa+(bb-aa)*g+(cc-aa)*f+(dd-bb-cc+aa)*f*g
N=N_direct(lon,lat); eg=float(np.max(np.abs(N-geoid))); assert eg<1e-8 and np.array_equal(hh,rawH+geoid)
# Independent strict GDAL OSR conversion for all actual stored source rows (not original pyproj generator).
from osgeo import osr
osr.UseExceptions()
s4326=osr.SpatialReference();s4326.SetFromUserInput('EPSG:4326+5773')
s4979=osr.SpatialReference();s4979.ImportFromEPSG(4979)
s4978=osr.SpatialReference();s4978.ImportFromEPSG(4978)
for zz in (s4326,s4979,s4978):zz.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
opts=osr.CoordinateTransformationOptions();opts.SetBallparkAllowed(False);opts.SetDesiredAccuracy(1)
fwd=osr.CoordinateTransformation(s4326,s4979,opts);rev=osr.CoordinateTransformation(s4979,s4326,opts)
toecef=osr.CoordinateTransformation(s4979,s4978);fromecef=osr.CoordinateTransformation(s4978,s4979)
def transform(op,ar):
    return np.concatenate([np.asarray(op.TransformPoints(ar[i:i+32000])) for i in range(0,len(ar),32000)],axis=0)
Sxyz=transform(fwd,np.column_stack((lon,lat,rawH)))
assert np.max(np.abs(Sxyz[:,:2]-np.column_stack((lon,lat))))<1e-10
geoid_osr=float(np.max(np.abs(Sxyz[:,2]-hh)));assert geoid_osr<=1e-8
# WGS84 direct formula vs saved ENU64 (independent math and OSR geocentric).
aa=6378137.;ff=1/298.257223563; e2=2*ff-ff*ff
def xyz(lo,la,ht):
    l=np.radians(lo);p=np.radians(la)
    v=aa/np.sqrt(1-e2*np.sin(p)**2)
    return np.column_stack(((v+ht)*np.cos(p)*np.cos(l),(v+ht)*np.cos(p)*np.sin(l),(v*(1-e2)+ht)*np.sin(p)))
e0,n0=720109.7122289033,3505754.061643758
idx=np.flatnonzero((rc[:,0]==1201)&(rc[:,1]==1082));assert len(idx)==1;idx=int(idx[0])
lo0,la0=lon[idx],lat[idx];h0=hh[idx]
l=math.radians(lo0);p=math.radians(la0)
Rref=np.array([[-math.sin(l),math.cos(l),0],[-math.sin(p)*math.cos(l),-math.sin(p)*math.sin(l),math.cos(p)],[math.cos(p)*math.cos(l),math.cos(p)*math.sin(l),math.sin(p)]])
assert np.max(np.abs(Rref-rot))<1e-14 and np.max(np.abs(rot@rot.T-np.eye(3)))<1e-14 and abs(np.linalg.det(rot)-1)<1e-14
q0=xyz(np.array([lo0]),np.array([la0]),np.array([h0]))[0]
assert np.max(np.abs(q0-origin))<1e-8 and np.max(np.abs(V64[idx]))<1e-8
xyzref=xyz(lon,lat,hh); osr_xyz=transform(toecef,np.column_stack((lon,lat,hh))); xyz_err=np.max(np.abs(xyzref-osr_xyz));assert xyz_err<1e-8
u64=(xyzref-q0)@Rref.T;enu_err=float(np.max(np.abs(u64-V64)));assert enu_err<1e-8
eq=xyz(np.array([lo0]),np.array([la0]),np.array([h0+120]))[0]
assert np.max(np.abs((eq-q0)@Rref.T-eye))<1e-8
assert np.max(np.abs(V.astype(float)-V64))<.01
reconstructed=V.astype(float)@rot+origin
back=transform(rev,transform(fromecef,reconstructed))
recovered_H_error=float(np.max(np.abs(back[:,2]-rawH)));assert recovered_H_error<.01
back64=transform(rev,transform(fromecef,V64@rot+origin))
inv_ang=float(np.max(np.abs(back64[:,:2]-np.column_stack((lon,lat)))));inv_H=float(np.max(np.abs(back64[:,2]-rawH)))
assert inv_ang<1e-10 and inv_H<1e-6
print('GEODETIC',{'source_H_exact':True,'source_rowcol_l2_exact':True,'raw_dtype':str(rawH.dtype),'grid_big_endian_geoid_diff':eg,'strict_OSR_local_diff':geoid_osr,'WGS84_ECEF_OSR_analytic_diff':float(xyz_err),'ENU64_saved_diff':enu_err,'ENU_f32_max_abs_coordinate':float(np.max(np.abs(V.astype(float)-V64))),'ENU_f32_max_norm_error':float(np.max(np.linalg.norm(V.astype(float)-V64,axis=1))),'ENU64_inverse_angle_deg':inv_ang,'ENU64_inverse_H_m':inv_H,'ENU_f32_inverse_H_m':recovered_H_error,'origin_H':int(rawH[idx]),'origin_h':float(h0),'source_accuracy_m_metadata':rec['datum']['operation_accuracy_m'],'elapsed_s':time.monotonic()-t0},flush=True)
# Face/edge/link graph: use links of directed physical edges at v, not corner connected-components implementation.
p=V.astype(np.float64)
q=p[F]
areas=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]); assert np.min(areas[:,2])>0
# Independent f32 area-weighted normal check for every transformed vertex.
nn=np.column_stack([np.bincount(F.ravel(),weights=np.repeat(areas[:,k],3),minlength=len(V)) for k in range(3)])
nn/=np.linalg.norm(nn,axis=1)[:,None]
nexpect=np.column_stack((nn[:,0],nn[:,2],-nn[:,1])).astype(np.float32)
ndiff=float(np.max(np.abs(nexpect-T)));assert ndiff<=1e-7 and np.all(nn[:,2]>0)
print('NORMALS',{'maximum_component_diff':ndiff},flush=True)
assert np.unique(V[:,:2],axis=0).shape[0]==len(V)
# Each directed (v,next) and (v,prev) represents a link node at v.
s=F.ravel().astype(np.uint64)
a=F[:,[1,2,0]].ravel().astype(np.uint64);c=F[:,[2,0,1]].ravel().astype(np.uint64)
ek=(np.minimum(s,a)<<np.uint64(32))|np.maximum(s,a)
unique,inv,cnt=np.unique(ek,return_inverse=True,return_counts=True)
assert np.array_equal(np.unique(cnt),[1,2])
assert np.all(np.bincount(inv,weights=np.where(s<a,1.,-1.))[cnt==2]==0)
boundary=((np.minimum(O,np.roll(O,-1)).astype(np.uint64)<<np.uint64(32))|np.maximum(O,np.roll(O,-1)).astype(np.uint64))
assert len(np.unique(O))==len(O) and np.array_equal(np.sort(boundary),unique[cnt==1])
assert len(V)-len(unique)+len(F)==1
u=np.concatenate((s<<np.uint64(32)|a,s<<np.uint64(32)|c))
ordered,ii=np.unique(u,return_inverse=True); m=len(s)
degrees=np.bincount(ii,minlength=len(ordered))
assert len(ordered)==2*len(unique) and np.all((degrees==1)|(degrees==2))
# Nodes of wedge graph are ordered (v,neighbor) keys; exactly one graph component for every v.
g=coo_matrix((np.ones(m,np.int8),(ii[:m],ii[m:])),shape=(len(ordered),len(ordered))).tocsr()
count,labels=connected_components(g,directed=False,return_labels=True)
assert count==len(V) and len(np.unique(s))==len(V)
starts=np.r_[True,(ordered[1:]>>np.uint64(32))!=(ordered[:-1]>>np.uint64(32))]
assert np.count_nonzero(starts)==len(V)
# As ordered first components all equal labels throughout each v's wedge nodes, ensure links actually connected.
assert np.all((labels[1:]==labels[:-1])|starts[1:])
# Independent check simple outer; exact dyadic orientation for candidate AABB overlaps.
P=p[O,:2];Q=np.roll(P,-1,axis=0); mi=np.minimum(P,Q);ma=np.maximum(P,Q)
def ori(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
frac=lambda a:tuple(R(float(z)) for z in a)
candidates=0
for k in range(len(O)):
    js=np.flatnonzero((np.arange(len(O))>k+1)&np.all(mi<=ma[k],axis=1)&np.all(ma>=mi[k],axis=1))
    if k==0:js=js[js!=len(O)-1]
    for j in js:
        w,x,y,z=map(frac,(P[k],Q[k],P[j],Q[j]))
        assert ori(w,x,y)*ori(w,x,z)>0 or ori(y,z,w)*ori(y,z,x)>0
        candidates+=1
boundary_area=abs(np.sum(P[:,0]*Q[:,1]-P[:,1]*Q[:,0]))/2
tri_area=areas[:,2].sum()/2
assert abs(boundary_area-tri_area)<1e-12*tri_area
assert len(np.unique(cf[cf>=0]))==len(F)-nf and np.array_equal(np.sort(cf[cf>=0]),np.arange(nf,len(F)))
# Face slot ownership verified using native r,c indices, not layout regeneration.
vr,vc=rc[:,0],rc[:,1]
gr,gc,gs=np.nonzero(cf>=0); ft=F[cf[gr,gc,gs]]
assert np.all((vr[ft]>=R0+8*gr[:,None])&(vr[ft]<=R0+8*(gr[:,None]+1))&(vc[ft]>=C0+8*gc[:,None])&(vc[ft]<=C0+8*(gc[:,None]+1)))
print('GEOMETRY',{'vertices':len(V),'faces':len(F),'edges':len(unique),'link_components':count,'boundary':len(O),'boundary_candidates':candidates,'area_m2':tri_area,'raw_exact':True,'same_l2_F':True,'normal_GLb_exact':True,'min_area':float(np.min(areas[:,2])/2),'time':time.monotonic()-t0},flush=True)
# Clip planes, actual low frame: additional check no terrain near-plane cut inside camera rectangular frustum.
near=1.;far=100000.;tr=math.tan(math.radians(25));tv=tr*180/320
corners=np.array([eye+near*(B[2]+sx*tr*B[0]+sy*tv*B[1]) for sx in [-1,1] for sy in [-1,1]])
triLo=p[F].min(axis=1);triHi=p[F].max(axis=1)
nearCandidates=int(np.count_nonzero(np.all(triLo<=corners.max(axis=0),axis=1)&np.all(triHi>=corners.min(axis=0),axis=1)))
assert nearCandidates==0
# Independent exact algebra for every serialized edge and witness.
scale=R(math.tan(math.radians(25))); vscale=R(float(math.tan(math.radians(25))*180/320))
bmat=[frac(a) for a in B]; e=frac(eye); memo={}
def cam(i):
    i=int(i)
    if i not in memo:
        v=tuple(x-y for x,y in zip(frac(V[i]),e))
        memo[i]=tuple(sum(x*y for x,y in zip(row,v)) for row in bmat)
    return memo[i]
def intersect(bounds):
    lo,hi=R(0),R(1)
    for s,d in bounds:
        if d==0:
            if s<0:return None
        elif d>0:lo=max(lo,-s/d)
        else:hi=min(hi,-s/d)
        if hi<lo:return None
    return lo,hi
def frustum(v):
    x,y,z=v
    return (z-R(1),scale*z-x,scale*z+x,vscale*z-y,vscale*z+y)
def clip(p,q):
    a,b=frustum(p),frustum(q)
    hit=intersect([(s,t-s) for s,t in zip(a,b)])
    if hit is None:return None
    pp=tuple(a+hit[0]*(b-a) for a,b in zip(p,q))
    qq=tuple(a+hit[1]*(b-a) for a,b in zip(p,q))
    return hit,tuple(s/pp[2] for s in pp[:2]),tuple(s/qq[2] for s in qq[:2]),min(pp[2],qq[2])
def bary(x,y,z,t):
    # Independent barycentric halfspaces via affine coordinates, not edge-distance tolerance.
    den=ori(x,y,z)
    return ori(y,z,t)/den,ori(z,x,t)/den,ori(x,y,t)/den
w=json.loads((A/'horizon-witnesses.json').read_text())
edges={e['edge_index']:e for e in w['edges']}
assert len(edges)==len(w['edges'])==2006
by=defaultdict(list)
for ww in w['witnesses']:by[ww['edge_index']].append(ww)
assert len(w['witnesses'])==2102 and by.keys()==edges.keys()
depth_margin=math.inf; nw=0; clipped=0
for j in range(len(O)):
    i,k=O[j],O[(j+1)%len(O)]
    r=clip(cam(i),cam(k))
    if r is None:
        assert j not in edges
        continue
    clipped+=1
    record=edges[j]; inter,p0,p1,d=r
    assert record['ids']==[int(i),int(k)] and tuple(R(*z) for z in record['clip'])==inter
    assert record['point']==(p0==p1)
    ints=[]
    for ww in by[j]:
        fid=ww['face']; assert 0<=fid<len(F)
        tv=[cam(a) for a in F[fid]]
        assert all(a[2]>=1 and a[2]<=100000 for a in tv)
        margin=d-max(a[2] for a in tv);assert margin>1
        depth_margin=min(depth_margin,float(margin))
        uv=[tuple(a[i]/a[2] for i in (0,1)) for a in tv]
        assert ori(*uv)!=0
        q0,q1=bary(*uv,p0),bary(*uv,p1)
        qi=intersect([(x,y-x) for x,y in zip(q0,q1)])
        assert qi==tuple(R(*z) for z in ww['interval'])
        ints.append(qi);nw+=1
    assert record['accepted_count']==len(ints)
    u=R(0)
    for s,t in sorted(ints):
        assert s<=u
        u=max(u,t)
    assert u==1 and record['covered'] and R(*record['covered_to'])==1
assert clipped==2006 and nw==2102
depth=((V.astype(np.float64)-eye)@B.T)[:,2]
assert depth.max()<far
print('HORIZON',{'outer_edges':len(O),'clipped':clipped,'witnesses_exact':nw,'min_depth_margin_m':depth_margin,'all_closed_unions_cover':True,'low_mesh_positive_depth_max_m':float(depth.max()),'near_plane_AABB_candidate_count':nearCandidates,'far_margin_m':far-float(depth.max()),'high_view_not_certified':True,'time':time.monotonic()-t0},flush=True)
```
## Actual G1 Part 2 source
```python
import pathlib, time, json, math, numpy as np
from osgeo import gdal, osr
gdal.UseExceptions();osr.UseExceptions()
t0=time.monotonic()
d=pathlib.Path('terramesh-measured-geodetic-g1-private-20261225/actual')
ev=json.loads((d/'evidence.json').read_text())
with np.load(d/'geometry.npz',allow_pickle=False) as a:
    V=a['V_world'].astype(np.float64);F=a['F'];cf=a['cell_faces'];B=a['B'];h=np.array([1.,0.,0.]);eye=a['eye'];outer=a['outer'];rot=a['R_ENU'];origin=a['origin_ECEF']
S=d.parent.parent/'terramesh-judea-dem-reference-private-20261225/source.tif'
ds=gdal.OpenEx(str(S),gdal.OF_RASTER|gdal.OF_READONLY);gt=ds.GetGeoTransform()
r0,r1,c0,c1=3,2499,694,3598
raw=ds.GetRasterBand(1).ReadAsArray(c0,r0,c1-c0+1,r1-r0+1)
import struct
with open('/usr/share/proj/egm96_15.gtx','rb') as x:
    y0,x0,dy,dx,nr,nc=struct.unpack('>ddddii',x.read(40));grid=np.frombuffer(x.read(),dtype='>f4').reshape(nr,nc)
def geoid(lo,la):
    i=(la-y0)/dy;j=(lo-x0)/dx;ii=np.floor(i).astype(int);jj=np.floor(j).astype(int);f=i-ii;g=j-jj
    aa=grid[ii,jj].astype(np.float64);bb=grid[ii,jj+1].astype(np.float64);cc=grid[ii+1,jj].astype(np.float64);dd=grid[ii+1,jj+1].astype(np.float64)
    return aa+(bb-aa)*g+(cc-aa)*f+(dd-bb-cc+aa)*f*g
def convert(lo,la,H):
    a=6378137.; f=1/298.257223563;e2=f*(2-f)
    ht=H+geoid(lo,la); l=np.radians(lo);p=np.radians(la)
    n=a/np.sqrt(1-e2*np.sin(p)**2)
    xyz=np.column_stack(((n+ht)*np.cos(p)*np.cos(l),(n+ht)*np.cos(p)*np.sin(l),((1-e2)*n+ht)*np.sin(p)))
    return ((xyz-origin)@rot.T).astype(np.float32).astype(float)
tan=math.tan(math.radians(25));vert=tan*180/320
# Read actual triangles by cell receipt; precompute inverse affine coefficients independently.
P=V[F]
a=P[:,0,:2]; u=P[:,1,:2]-a;v=P[:,2,:2]-a
det=u[:,0]*v[:,1]-u[:,1]*v[:,0]
assert np.all(det>0)
def locate(points,rows,cols):
    # Search actual owner cell, then its eight adjacent cells. Use three oriented triangles
    # with each vertex independently as origin (not source implementation's edge-line formula).
    ans=np.full(len(rows),np.nan,dtype=np.float64)
    for dr,dc in [(0,0),(-1,-1),(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1)]:
        ix=np.flatnonzero(~np.isfinite(ans))
        rr=rows[ix]+dr;cc=cols[ix]+dc
        keep=(rr>=0)&(cc>=0)&(rr<cf.shape[0])&(cc<cf.shape[1])
        ix=ix[keep];rr=rr[keep];cc=cc[keep]
        if not len(ix):continue
        # Evaluate all triangle slots associated with the actual serialized cells.
        for slot in range(cf.shape[2]):
            f=cf[rr,cc,slot]
            j=np.flatnonzero((f>=0)&~np.isfinite(ans[ix]))
            if not len(j):continue
            f=f[j]; k=ix[j]; t=P[f]; xy=points[k]
            def cross(q,r):return q[:,0]*r[:,1]-q[:,1]*r[:,0]
            # Each numerator is geometric subtriangle area for the point, direct signs;
            # ratios only after inside test. This is distinct ordering and implementation.
            A0=cross(t[:,1,:2]-xy,t[:,2,:2]-xy)
            A1=cross(t[:,2,:2]-xy,t[:,0,:2]-xy)
            A2=cross(t[:,0,:2]-xy,t[:,1,:2]-xy)
            good=(A0>=0)&(A1>=0)&(A2>=0)
            if np.any(good):
                gg=np.flatnonzero(good);gk=k[gg]
                w=np.column_stack((A0[gg],A1[gg],A2[gg]))/det[f[gg],None]
                assert np.max(np.abs(w.sum(axis=1)-1.))<1e-9
                ans[gk]=np.einsum('ij,ij->i',w,t[gg,:,2])
        if np.isfinite(ans).all():break
    return ans
def projYZ(points,z):
    return (np.column_stack((points,z))-eye)@B.T
def in_frustum(cam):
    return ((cam[:,2]>=1)&(cam[:,2]*tan>=np.abs(cam[:,0]))&(cam[:,2]*vert>=np.abs(cam[:,1])))
def stats(x):
    return dict(n=len(x),min=float(np.min(x)),max=float(np.max(x)),rmse=float(np.sqrt(np.mean(x.astype(float)**2))),p95_abs=float(np.quantile(np.abs(x),.95)),mean=float(np.mean(x)))
height=[]; screen=[]; misses=[]; counts=np.zeros(4,np.int64); mismatch_sides=np.zeros(4,np.int64); miss_in_view_sides=np.zeros(4,np.int64)
allc=np.arange(c0,c1+1)
# All native omitted values re-read from original authorized raster, no generator call.
for start in range(r0,r1+1,40):
    ar,ac=np.meshgrid(np.arange(start,min(start+40,r1+1)),allc,indexing='ij')
    allnear=(ar>=947)&(ar<=1459)&(ac>=854)&(ac<=1462)
    allcoarse=((ar-r0)%8==0)&((ac-c0)%8==0)
    allborder=(ar==r0)|(ar==r1)|(ac==c0)|(ac==c1)
    take=~(allnear|allcoarse|allborder)
    rr,cc=ar[take],ac[take]
    if not len(rr):continue
    ll=gt[0]+(cc+.5)*gt[1];lt=gt[3]+(rr+.5)*gt[5]
    actual_raw=convert(ll,lt,raw[rr-r0,cc-c0].astype(np.float64));xy=actual_raw[:,:2];z=actual_raw[:,2]
    val=locate(xy,np.minimum((rr-r0)//8,cf.shape[0]-1),np.minimum((cc-c0)//8,cf.shape[1]-1))
    ok=np.isfinite(val)
    border=np.array([rr==r0,rr==r1,cc==c0,cc==c1]).T
    u=projYZ(xy,z)
    v=projYZ(xy,np.where(ok,val,z))
    av=in_frustum(u);bv=in_frustum(v)
    miss=(~ok)
    counts+=np.array([len(val),int(miss.sum()),int((miss&~np.any(border,axis=1)).sum()),int((miss&av).sum())])
    mismatch_sides+=np.sum(border&miss[:,None],axis=0)
    miss_in_view_sides+=np.sum(border&(miss&av)[:,None],axis=0)
    height.append((val[ok]-z[ok]).astype(np.float32))
    sel=ok&(av|bv)
    if np.any(sel):
        pu=u[sel,:2]/u[sel,2,None]*(320/(2*tan))
        pv=v[sel,:2]/v[sel,2,None]*(320/(2*tan))
        screen.append(np.sqrt(np.sum((pv-pu)**2,axis=1)))
harr=np.concatenate(height);sarr=np.concatenate(screen)
out=dict(omitted_native_count=int(counts[0]),matched_count=len(harr),unmatched_count=int(counts[1]),unmatched_interior=int(counts[2]),unmatched_raw_view=int(counts[3]),border_N_S_W_E=mismatch_sides.tolist(),infrustum_border_N_S_W_E=miss_in_view_sides.tolist(),signed=stats(harr),screen=stats(sarr),seconds=time.monotonic()-t0)
print('OMITS_INDEPENDENT',json.dumps(out),flush=True)
o=ev['lod']
for k in ['omitted_native_count','matched_count','unmatched_count','unmatched_raw_view']:assert out[k]==o[k], (k,out[k],o[k])
for k,new in [('interpolation_signed_ENU_U_m',out['signed']),('view_screen_error_px',out['screen'])]:
    for m in ('n','min','max','rmse','p95_abs','mean'):
        assert abs(o[k][m]-new[m]) <= max(2e-6,2e-7*abs(o[k][m])), (k,m,o[k][m],new[m])
assert out['unmatched_raw_view']==out['unmatched_interior']==out['unmatched_count']==0 and o['precision_gate']==True and out['screen']['max']<=5 and out['screen']['p95_abs']<=1

# Independently trace skyline of each serialized triangle graph for actual same horizontal azimuth samples.
# Source reference is G1 vs L2 planar only: this is NOT a dense-native geodetic horizon comparison.
old=d.parent.parent/'terramesh-measured-horizon-l2-private-20261225'/'actual'/'geometry.npz'
with np.load(old,allow_pickle=False) as z:
    vflat=z['V_world'].astype(np.float64);fflat=z['F'];cflat=z['eye'];hflat=z['h']
assert np.array_equal(F,fflat)
E=np.vstack((F[:,[0,1]],F[:,[1,2]],F[:,[0,2]]));E.sort(axis=1);E=np.unique(E,axis=0)
def skyline(V,eye,h):
    L=V[E[:,0]]; R=V[E[:,1]]
    a=(L[:,:2]-eye[:2])@np.column_stack((h[:2],np.array([h[1],-h[0]])))
    b=(R[:,:2]-eye[:2])@np.column_stack((h[:2],np.array([h[1],-h[0]])))
    q=(np.maximum(a[:,0],b[:,0])>=0)&(np.maximum(tan*a[:,0]-a[:,1],tan*b[:,0]-b[:,1])>=0)&(np.maximum(tan*a[:,0]+a[:,1],tan*b[:,0]+b[:,1])>=0)
    a=a[q];b=b[q];za=L[q,2];zb=R[q,2];dxy=b-a
    PITCH=math.radians(-2);px=[];outer=[];witness=[];cols=0
    for angle in np.linspace(-math.radians(25),math.radians(25),401):
        c,si=math.cos(angle),math.sin(angle)
        ca=a[:,0]*si-a[:,1]*c; cb=b[:,0]*si-b[:,1]*c
        ii=np.flatnonzero(((ca<=0)&(cb>=0)|(ca>=0)&(cb<=0))&(ca!=cb))
        t=-ca[ii]/(cb[ii]-ca[ii]); pos=a[ii]+t[:,None]*dxy[ii]
        dist=pos[:,0]*c+pos[:,1]*si; z=za[ii]+t*(zb[ii]-za[ii])
        col=np.flatnonzero((ca==0)&(cb==0));cols+=len(col)
        if len(col):
            dist=np.r_[dist,a[col,0]*c+a[col,1]*si,b[col,0]*c+b[col,1]*si];z=np.r_[z,za[col],zb[col]]
        live=dist>1e-6
        dist=dist[live];z=z[live]
        mm=(z-eye[2])/dist
        i=np.argmax(mm);s=mm[i]
        py=(-math.sin(PITCH)*c+math.cos(PITCH)*s)/(math.cos(PITCH)*c+math.sin(PITCH)*s)*320/(2*tan)
        px.append(py);outer.append(np.max(dist));witness.append(dist[i])
    return np.asarray(px),np.asarray(outer),np.asarray(witness),cols
p,pd,pw,pc=skyline(vflat,cflat,hflat);q,qd,qw,qc=skyline(V,eye,h)
with np.load(d/'ray-diagnostic.npz',allow_pickle=False) as o:
    old_arrays=[o[x] for x in ('planar_px','enu_px','planar_outer_m','enu_outer_m','planar_witness_m','enu_witness_m')]
    # Distinct triangle intersection evaluator may choose a different equally elevated witness on ties;
    # require numerical sky elevation/outer distance agreement and report witness distances.
    errs=[float(np.max(np.abs(x-y))) for x,y in zip((p,q,pd,qd,pw,qw),old_arrays)]
assert max(errs[:2])<1e-8 and max(errs[2:4])<1e-5
print('SKYLINE_INDEPENDENT',json.dumps(dict(rays=len(p),delta=stats(q-p),enu_outer=[float(qd.min()),float(qd.max())],planar_outer=[float(pd.min()),float(pd.max())],saved_each_array_error=errs,collinear_counts=[pc,qc],seconds=time.monotonic()-t0)),flush=True)
```
## Initial high test, summary-name failure source (all prior assertions passed)
```python
import pathlib, math, json, struct, hashlib, time
import numpy as np
from fractions import Fraction as R
from osgeo import osr
osr.UseExceptions()
t0=time.monotonic()
d=pathlib.Path('terramesh-measured-geodetic-g1-private-20261225/actual')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(d/'geometry.npz')=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'
assert sha(d/'enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
with np.load(d/'geometry.npz',allow_pickle=False) as a:
    V=a['V_world'];F=a['F'];O=a['outer'];rc=a['source_rowcol'];origin=a['origin_ECEF'];rot=a['R_ENU']
# Fixed prior S1 high frame's physical coordinates; no fitting to the new geometry.
E0,N0=720109.7122289033,3505754.061643758
points=np.array([[E0-5000,N0,3339.],[E0,N0,166.5]])
utm=osr.SpatialReference();utm.ImportFromEPSG(32636)
geo=osr.SpatialReference();geo.ImportFromEPSG(4326)
hs=osr.SpatialReference();hs.SetFromUserInput('EPSG:4326+5773')
he=osr.SpatialReference();he.ImportFromEPSG(4979)
for a in (utm,geo,hs,he):a.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
inv=osr.CoordinateTransformation(utm,geo)
vopts=osr.CoordinateTransformationOptions();vopts.SetBallparkAllowed(False);vopts.SetDesiredAccuracy(1)
vtx=osr.CoordinateTransformation(hs,he,vopts)
q=np.asarray(inv.TransformPoints(points));q[:,2]=points[:,2]
lon=q[:,0];lat=q[:,1];H=q[:,2]
geo_pts=np.asarray(vtx.TransformPoints(q))
# Independent direct GTX h and WGS84 ECEF.
gp=pathlib.Path('/usr/share/proj/egm96_15.gtx');assert sha(gp)=='c02a6eb70a7a78efebe5adf3ade626eb75390e170bb8b3f36136a2c28f5326a0'
with gp.open('rb') as f:
    sy,sx,dy,dx,nr,nc=struct.unpack('>ddddii',f.read(40));grid=np.frombuffer(f.read(),'>f4').reshape(nr,nc)
r=(lat-sy)/dy;c=(lon-sx)/dx;i=np.floor(r).astype(int);j=np.floor(c).astype(int);u=r-i;v=c-j
N=(1-u)*(1-v)*grid[i,j]+(1-u)*v*grid[i,j+1]+u*(1-v)*grid[i+1,j]+u*v*grid[i+1,j+1]
h=H+N
assert np.max(np.abs(h-geo_pts[:,2]))<1e-8
l=np.radians(lon);p=np.radians(lat);a=6378137.;f=1/298.257223563;e2=f*(2-f)
n=a/np.sqrt(1-e2*np.sin(p)**2)
xyz=np.column_stack(((n+h)*np.cos(p)*np.cos(l),(n+h)*np.cos(p)*np.sin(l),((1-e2)*n+h)*np.sin(p)))
eye,target=(xyz-origin)@rot.T
up_ecef=np.array([math.cos(p[0])*math.cos(l[0]),math.cos(p[0])*math.sin(l[0]),math.sin(p[0])])
up_enu=rot@up_ecef
# Camera is right/up/forward orthonormal, physical up from high eye geodetic normal.
def unit(x):return x/np.linalg.norm(x)
forward=unit(target-eye);right=unit(np.cross(forward,up_enu));up=unit(np.cross(right,forward))
B=np.array([right,up,forward]);assert np.max(np.abs(B@B.T-np.eye(3)))<1e-14
# Frozen high frame: resolution320x180, hFOV35, near1/far100000, explicit no shift.
t=math.tan(math.radians(17.5));ty=t*180/320
near=1.;far=100000.
pos=V.astype(np.float64);tri=pos[F];cam=(pos-eye)@B.T
far_margin=far-float(cam[:,2].max());assert far_margin>0
corners=np.array([eye+near*(B[2]+sx*t*B[0]+sy*ty*B[1]) for sx in (-1,1) for sy in (-1,1)])
a0=tri.min(axis=1);a1=tri.max(axis=1)
nearCandidates=int(np.count_nonzero(np.all(a0<=corners.max(axis=0),axis=1)&np.all(a1>=corners.min(axis=0),axis=1)));assert nearCandidates==0
# Exact rational clipping of every outer edge, including both near and far planes.
frac=lambda x:tuple(R(float(a)) for a in x)
eb=frac(eye);bb=[frac(a) for a in B];tx=R(t);vy=R(ty);zn=R(near);zf=R(far)
def camR(v):
    x=tuple(y-z for y,z in zip(frac(v),eb))
    return tuple(sum(a*b for a,b in zip(row,x)) for row in bb)
def sides(x):
    a,b,z=x
    return z-zn,zf-z,tx*z+a,tx*z-a,vy*z+b,vy*z-b
def clipped(p,q):
    lo=R(0);hi=R(1)
    for a,b in zip(sides(p),sides(q)):
        s=b-a
        if s==0:
            if a<0:return None
        elif s>0:lo=max(lo,-a/s)
        else:hi=min(hi,-a/s)
        if lo>hi:return None
    return lo,hi
vv=[camR(v) for v in V[O]]
clip=[];single_sep=[];complex_sep=0
for i in range(len(O)):
    p=vv[i];q=vv[(i+1)%len(O)]
    hit=clipped(p,q)
    if hit is not None:clip.append((i,hit))
    else:
        margins=[-max(a,b) for a,b in zip(sides(p),sides(q))]
        m=max(margins)
        if m>0:single_sep.append(float(m))
        else:complex_sep+=1
# Do not select a new view or use haze if boundary intersects this frustum.
assert not clip,('high outer clip HOLD',len(clip))
# Stronger continuous high frame all-terrain proof. The entire underlying graph covers interior of simple outer.
# Derive inset rectangle from all actual source boundary sides.
bc=rc[O]; oo=pos[O]
xmin=float(oo[bc[:,1]==694,0].max())+1
xmax=float(oo[bc[:,1]==3598,0].min())-1
ymin=float(oo[bc[:,0]==2499,1].max())+1
ymax=float(oo[bc[:,0]==3,1].min())-1
assert xmin<0<xmax and ymin<0<ymax
# All perimeter edges lie entirely in one separating halfspace. Origin known interior native near point.
# Check per edge, not only vertices (adjacent boundary corners share a native side).
for i in range(len(O)):
    j=(i+1)%len(O);s=bc[i];tt=bc[j]
    assert ((s[1]==tt[1]==694 and max(oo[i,0],oo[j,0])<xmin) or
            (s[1]==tt[1]==3598 and min(oo[i,0],oo[j,0])>xmax) or
            (s[0]==tt[0]==2499 and max(oo[i,1],oo[j,1])<ymin) or
            (s[0]==tt[0]==3 and min(oo[i,1],oo[j,1])>ymax))
assert np.count_nonzero((rc[:,0]==1201)&(rc[:,1]==1082))==1 and not np.any((rc[O,0]==1201)&(rc[O,1]==1082))
zlow=float(pos[:,2].min())-1; zmax=float(pos[:,2].max())
assert eye[2]>zmax and corners[:,2].min()>zmax
def margin(w):return min(w[0]-xmin,xmax-w[0],w[1]-ymin,ymax-w[1])
assert margin(eye)>0
bottom=[];mind=np.inf;maxd=-np.inf
for sx in (-1,1):
    for sy in (-1,1):
        ray=B[2]+sx*t*B[0]+sy*ty*B[1];assert ray[2]<0
        distparam=(zlow-eye[2])/ray[2]
        assert near<distparam<far
        pnt=eye+distparam*ray
        assert margin(pnt)>0
        bottom.append([*map(float,pnt),float(distparam),float(margin(pnt))])
        mind=min(mind,distparam);maxd=max(maxd,distparam)
assert mind>near and maxd<far
# High-frustum corner-plane quadrilateral and every positive interior ray endpoint lies in convex inset rectangle.
# Continuous PL graph on rectangle, eye/near above all terrain and endpoints below all terrain => every ray first hits terrain.
rec=dict(geometry_sha=sha(d/'geometry.npz'),glb_sha=sha(d/'enu-display.glb'),design='old high E0-5000,N0,H3339 and target E0,N0,H166.5 transformed to same G1 ENU, high native up at eye',old_utm=points.tolist(),geo_lonlatH=q.tolist(),geo_h=h.tolist(),eye_ENU=eye.tolist(),target_ENU=target.tolist(),local_up=up_enu.tolist(),B_right_up_forward=B.tolist(),hFOV_deg=35,resolution=[320,180],near_m=near,far_m=far,max_camera_depth=float(cam[:,2].max()),far_margin_m=far_margin,near_candidate_count=nearCandidates,all_outer_count=len(O),clipped_edges=len(clip),all_6_planes_exact=True,single_plane_exclusions=len(single_sep),complex_exclusions=complex_sep,minimum_single_plane_exclusion_margin=float(min(single_sep)),inner_rect=[xmin,ymin,xmax,ymax],terrain_z_minmax=[float(pos[:,2].min()),zmax],lower_probe_plane=zlow,corner_endpoints=bottom,eye_margin=float(margin(eye)),near_world_z_above_terrain_min=float(corners[:,2].min()-zmax),all_camera_rays_covered_mathematical=True,scope='represented f64 planned geodetic camera and saved f32 finite mesh; no Blender camera import/render or weather',elapsed_s=time.monotonic()-t0)
print(json.dumps(rec,indent=2),flush=True)
```
## Successful high test, summary-only code correction
```python
import pathlib, math, json, struct, hashlib, time
import numpy as np
from fractions import Fraction as R
from osgeo import osr
osr.UseExceptions()
t0=time.monotonic()
d=pathlib.Path('terramesh-measured-geodetic-g1-private-20261225/actual')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(d/'geometry.npz')=='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426'
assert sha(d/'enu-display.glb')=='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
with np.load(d/'geometry.npz',allow_pickle=False) as a:
    V=a['V_world'];F=a['F'];O=a['outer'];rc=a['source_rowcol'];origin=a['origin_ECEF'];rot=a['R_ENU']
# Fixed prior S1 high frame's physical coordinates; no fitting to the new geometry.
E0,N0=720109.7122289033,3505754.061643758
points=np.array([[E0-5000,N0,3339.],[E0,N0,166.5]])
utm=osr.SpatialReference();utm.ImportFromEPSG(32636)
geo=osr.SpatialReference();geo.ImportFromEPSG(4326)
hs=osr.SpatialReference();hs.SetFromUserInput('EPSG:4326+5773')
he=osr.SpatialReference();he.ImportFromEPSG(4979)
for a in (utm,geo,hs,he):a.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
inv=osr.CoordinateTransformation(utm,geo)
vopts=osr.CoordinateTransformationOptions();vopts.SetBallparkAllowed(False);vopts.SetDesiredAccuracy(1)
vtx=osr.CoordinateTransformation(hs,he,vopts)
q=np.asarray(inv.TransformPoints(points));q[:,2]=points[:,2]
lon=q[:,0];lat=q[:,1];H=q[:,2]
geo_pts=np.asarray(vtx.TransformPoints(q)); geo_input=q.copy()
# Independent direct GTX h and WGS84 ECEF.
gp=pathlib.Path('/usr/share/proj/egm96_15.gtx');assert sha(gp)=='c02a6eb70a7a78efebe5adf3ade626eb75390e170bb8b3f36136a2c28f5326a0'
with gp.open('rb') as f:
    sy,sx,dy,dx,nr,nc=struct.unpack('>ddddii',f.read(40));grid=np.frombuffer(f.read(),'>f4').reshape(nr,nc)
r=(lat-sy)/dy;c=(lon-sx)/dx;i=np.floor(r).astype(int);j=np.floor(c).astype(int);u=r-i;v=c-j
N=(1-u)*(1-v)*grid[i,j]+(1-u)*v*grid[i,j+1]+u*(1-v)*grid[i+1,j]+u*v*grid[i+1,j+1]
h=H+N
assert np.max(np.abs(h-geo_pts[:,2]))<1e-8
l=np.radians(lon);p=np.radians(lat);a=6378137.;f=1/298.257223563;e2=f*(2-f)
n=a/np.sqrt(1-e2*np.sin(p)**2)
xyz=np.column_stack(((n+h)*np.cos(p)*np.cos(l),(n+h)*np.cos(p)*np.sin(l),((1-e2)*n+h)*np.sin(p)))
eye,target=(xyz-origin)@rot.T
up_ecef=np.array([math.cos(p[0])*math.cos(l[0]),math.cos(p[0])*math.sin(l[0]),math.sin(p[0])])
up_enu=rot@up_ecef
# Camera is right/up/forward orthonormal, physical up from high eye geodetic normal.
def unit(x):return x/np.linalg.norm(x)
forward=unit(target-eye);right=unit(np.cross(forward,up_enu));up=unit(np.cross(right,forward))
B=np.array([right,up,forward]);assert np.max(np.abs(B@B.T-np.eye(3)))<1e-14
# Frozen high frame: resolution320x180, hFOV35, near1/far100000, explicit no shift.
t=math.tan(math.radians(17.5));ty=t*180/320
near=1.;far=100000.
pos=V.astype(np.float64);tri=pos[F];cam=(pos-eye)@B.T
far_margin=far-float(cam[:,2].max());assert far_margin>0
corners=np.array([eye+near*(B[2]+sx*t*B[0]+sy*ty*B[1]) for sx in (-1,1) for sy in (-1,1)])
a0=tri.min(axis=1);a1=tri.max(axis=1)
nearCandidates=int(np.count_nonzero(np.all(a0<=corners.max(axis=0),axis=1)&np.all(a1>=corners.min(axis=0),axis=1)));assert nearCandidates==0
# Exact rational clipping of every outer edge, including both near and far planes.
frac=lambda x:tuple(R(float(a)) for a in x)
eb=frac(eye);bb=[frac(a) for a in B];tx=R(t);vy=R(ty);zn=R(near);zf=R(far)
def camR(v):
    x=tuple(y-z for y,z in zip(frac(v),eb))
    return tuple(sum(a*b for a,b in zip(row,x)) for row in bb)
def sides(x):
    a,b,z=x
    return z-zn,zf-z,tx*z+a,tx*z-a,vy*z+b,vy*z-b
def clipped(p,q):
    lo=R(0);hi=R(1)
    for a,b in zip(sides(p),sides(q)):
        s=b-a
        if s==0:
            if a<0:return None
        elif s>0:lo=max(lo,-a/s)
        else:hi=min(hi,-a/s)
        if lo>hi:return None
    return lo,hi
vv=[camR(v) for v in V[O]]
clip=[];single_sep=[];complex_sep=0
for i in range(len(O)):
    p=vv[i];q=vv[(i+1)%len(O)]
    hit=clipped(p,q)
    if hit is not None:clip.append((i,hit))
    else:
        margins=[-max(a,b) for a,b in zip(sides(p),sides(q))]
        m=max(margins)
        if m>0:single_sep.append(float(m))
        else:complex_sep+=1
# Do not select a new view or use haze if boundary intersects this frustum.
assert not clip,('high outer clip HOLD',len(clip))
# Stronger continuous high frame all-terrain proof. The entire underlying graph covers interior of simple outer.
# Derive inset rectangle from all actual source boundary sides.
bc=rc[O]; oo=pos[O]
xmin=float(oo[bc[:,1]==694,0].max())+1
xmax=float(oo[bc[:,1]==3598,0].min())-1
ymin=float(oo[bc[:,0]==2499,1].max())+1
ymax=float(oo[bc[:,0]==3,1].min())-1
assert xmin<0<xmax and ymin<0<ymax
# All perimeter edges lie entirely in one separating halfspace. Origin known interior native near point.
# Check per edge, not only vertices (adjacent boundary corners share a native side).
for i in range(len(O)):
    j=(i+1)%len(O);s=bc[i];tt=bc[j]
    assert ((s[1]==tt[1]==694 and max(oo[i,0],oo[j,0])<xmin) or
            (s[1]==tt[1]==3598 and min(oo[i,0],oo[j,0])>xmax) or
            (s[0]==tt[0]==2499 and max(oo[i,1],oo[j,1])<ymin) or
            (s[0]==tt[0]==3 and min(oo[i,1],oo[j,1])>ymax))
assert np.count_nonzero((rc[:,0]==1201)&(rc[:,1]==1082))==1 and not np.any((rc[O,0]==1201)&(rc[O,1]==1082))
zlow=float(pos[:,2].min())-1; zmax=float(pos[:,2].max())
assert eye[2]>zmax and corners[:,2].min()>zmax
def margin(w):return min(w[0]-xmin,xmax-w[0],w[1]-ymin,ymax-w[1])
assert margin(eye)>0
bottom=[];mind=np.inf;maxd=-np.inf
for sx in (-1,1):
    for sy in (-1,1):
        ray=B[2]+sx*t*B[0]+sy*ty*B[1];assert ray[2]<0
        distparam=(zlow-eye[2])/ray[2]
        assert near<distparam<far
        pnt=eye+distparam*ray
        assert margin(pnt)>0
        bottom.append([*map(float,pnt),float(distparam),float(margin(pnt))])
        mind=min(mind,distparam);maxd=max(maxd,distparam)
assert mind>near and maxd<far
# High-frustum corner-plane quadrilateral and every positive interior ray endpoint lies in convex inset rectangle.
# Continuous PL graph on rectangle, eye/near above all terrain and endpoints below all terrain => every ray first hits terrain.
rec=dict(geometry_sha=sha(d/'geometry.npz'),glb_sha=sha(d/'enu-display.glb'),design='old high E0-5000,N0,H3339 and target E0,N0,H166.5 transformed to same G1 ENU, high native up at eye',old_utm=points.tolist(),geo_lonlatH=geo_input.tolist(),geo_h=h.tolist(),eye_ENU=eye.tolist(),target_ENU=target.tolist(),local_up=up_enu.tolist(),B_right_up_forward=B.tolist(),hFOV_deg=35,resolution=[320,180],near_m=near,far_m=far,max_camera_depth=float(cam[:,2].max()),far_margin_m=far_margin,near_candidate_count=nearCandidates,all_outer_count=len(O),clipped_edges=len(clip),all_6_planes_exact=True,single_plane_exclusions=len(single_sep),complex_exclusions=complex_sep,minimum_single_plane_exclusion_margin=float(min(single_sep)),inner_rect=[xmin,ymin,xmax,ymax],terrain_z_minmax=[float(pos[:,2].min()),zmax],lower_probe_plane=zlow,corner_endpoints=bottom,eye_margin=float(margin(eye)),near_world_z_above_terrain_min=float(corners[:,2].min()-zmax),all_camera_rays_covered_mathematical=True,scope='represented f64 planned geodetic camera and saved f32 finite mesh; no Blender camera import/render or weather',elapsed_s=time.monotonic()-t0)
print(json.dumps(rec,indent=2),flush=True)
```
