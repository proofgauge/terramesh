# Independent L1 serialized readback, 2026-12-25 JST
Read-only independent Python3/NumPy/GDAL/Scipy in attached cloud. Only existing serialized geometry, original authorized raw GeoTIFF, near readback files, plan/source/receipt hashes; no import/run of generator, no render, no writing to asset tree or other data acquisition. All actual checks ran successfully. Exact source scripts follow (executed via stdin under OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1, /usr/bin/python3 -B). Both raw saves remain unmodified.
Part 1 result (4.8178s): source/plan/geometry/GLB hashes agree. Full actual GLB accessor arrays P/N/F match NPZ; signed native z from GeoTIFF and original near V/F/N prefixes exact. 421344 total stored native coordinates independently OSR transform to projected UTM local XY and f32 byte equality, including 312417 near and stored coarse samples; native source mask valid, negative 43351 retained. Specific camera eye 120m above verified native point, independent true-east direction difference 1.09887e-10. V=421344, F=841336, undirected E=1262679, one link per vertex (independent directed-neighbor wedge graph 421344 components), edge incidence1/2 and paired opposite winding; boundary1350 edges exactly, no nonadjacent outer AABB overlap; Euler1 and projected total triangle area5886049422.774891 m² matches absolute polygon area. min projected triangle area405.5036096572876m². All far triangle slots exactly once in serialized source cell ownership. Rational proof uses explicit camera-coordinate fractions from represented floats, signed frustum linear bounds and independent barycentric intervals; 1350/1350 actual edges considered, 252 in low view, 466 witness intervals byte-exact fractions against original receipts; all closed unions cover [0,1] with strict min witness whole-triangle closer margin206.25379734637818m. Therefore finite low-view planar boundary exclusion GO. No high-camera certificate; current low camera maximum positive mesh depth66504.15668034683m; any camera far clip <= that may introduce a new boundary. Must use adequate far clip / certify clip plane and actual S1 high/low cameras separately. Flat finite boundary proof is not geography outside tile, real skyline or physical sky proof.
Part 2 result independent all omitted samples (13.3791s including raw data read, OSR reprojection and full actual cell-triangle interpolation): omission count6832441, matched6827979, unmatched4462, unmatched interior0; unmatched along edges N994/S1445/W975/E1048; unmatched raw frustum840 all east. "In raw frustum" is not proof individual point is unoccluded. Signed height n6827979 min−150.7490997314453 max+193.49887084960938m, RMSE8.701017126849186m, p95 abs19.125080108642578m, mean0.0005871888133697212m. Screen discrepancy among matched raw/interp visible n2427280 min0, max3.0382788353899493px, RMSE.07732531601178201px, p95 .14840907579128193px, mean .03760669441677056px. All counts and aggregate numbers match original receipts within predefined numerical independent-recompute tolerance. LOD precision HOLD remains because unmatched raw-view points; no claim full PL error bound.
Curvature separate diagnostic (part2 combined20.1264s): independent actual-edge ray intersection via oriented cross signs, actual PL segment internal extrema for spherical sag and actual pitched-camera projection. 401 ray flat skyline range0.1939337734052762..0.39847531716688783°, sag range0.007344506024238278..0.23088941690313097°, far outer hit distances66303.14541551181..73374.60592352414m; sag−flat screen discrepancy min.9269685615790046, max1.6983627440194586px, RMSE1.1966993330000824px, p95 1.5852934763554498px, mean1.1802357156313703px. Independent original receipt comparison within 1e−6; strict max<1 condition FAIL, geodetic precision HOLD. Ray sample only, spherical sag (R6371000m) model separately, no true ellipsoidal/geoid/refraction/terrain exterior information. Raw orthometric height and geometry unchanged. No S1 render authority/approval; this confirms original limited outcome, not art pass.
## Part 1 source (executed)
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
D=pathlib.Path('terramesh-measured-horizon-lod-private-20261225')
A=D/'actual'; N=D.parent/'terramesh-measured-nasadem-private-20261225'/'actual'
S=D.parent/'terramesh-judea-dem-reference-private-20261225'/'source.tif'
rec=json.loads((A/'RAW-RECEIPT.json').read_text())
ev=json.loads((A/'evidence.json').read_text())
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
assert sha(A/'geometry.npz')==rec['geometry_sha']=='0945e58b6cd5cacfb77dac8c485ac263eab2fb71bfedae800cc658fd201fca00'
assert sha(A/'halo.glb')==rec['glb_sha256']=='ec4794d4080e7ca071ebbb42e925985c377d7f49c66ae051883a5c908dbac000'
assert sha(S)==rec['source_sha']=='5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21'
assert sha(N/'geometry.npz')==rec['near_sha']=='01f4b37d9615b2b65d782d092cb92df354b5d56d9a27155eb5fafb3c9a8c4481'
assert sha(N/'measured.glb')==rec['near_glb_sha']=='68d9e4f5f39360295e067f3807fde33bd97c6e459d954b055e29d308cccdff2d'
assert sha(D/'PLAN.md')==rec['plan_sha'] and sha(D/'lod.py')==rec['source_file_sha']
with np.load(A/'geometry.npz',allow_pickle=False) as a:
    V=a['V_world']; G=a['V_glb']; T=a['N_glb']; F=a['F']; O=a['outer']; C=a['coarse_ids']; cf=a['cell_faces']; B=a['B']; h=a['h']; eye=a['eye']
with np.load(N/'geometry.npz',allow_pickle=False) as n:
    nv=len(n['V_world']); nf=len(n['F'])
    for key,arr,num in [('V_world',V,nv),('V_glb',G,nv),('N_glb',T,nv),('F',F,nf)]:
        assert np.array_equal(arr[:num],n[key])
    nz=n['raw_z']
assert V.shape==(421344,3) and F.shape==(841336,3) and O.shape==(1350,)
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
unpackglb(A/'halo.glb',G,T,F)
assert np.max(np.abs(B@B.T-np.eye(3)))<1e-14
assert np.allclose(h,B[2]/math.cos(math.radians(-2))+np.array([0.,0.,math.tan(math.radians(2))]),atol=1e-15)
assert np.array_equal(V[254*609+228],eye-np.array([0,0,120.]))
# Independent source ledger and horizontal OSR check.
ds=gdal.OpenEx(str(S),gdal.OF_RASTER|gdal.OF_READONLY); bnd=ds.GetRasterBand(1); gt=ds.GetGeoTransform()
assert ds.GetMetadataItem('AREA_OR_POINT')=='Point' and bnd.GetNoDataValue()==-32768
R0,R1,C0,C1=3,2499,694,3598
ra,rb,ca,cb=947,1459,854,1462
raw=bnd.ReadAsArray(C0,R0,C1-C0+1,R1-R0+1)
assert raw.dtype==np.int16 and np.all(bnd.GetMaskBand().ReadAsArray(C0,R0,C1-C0+1,R1-R0+1)) and not np.any(raw==-32768)
assert np.array_equal(raw[ra-R0:rb-R0+1,ca-C0:cb-C0+1],nz)
assert np.array_equal(V[:nv,2].reshape(nz.shape),nz)
assert np.array_equal(V[C,2],raw[::8,::8])
assert len(np.unique(C))==C.size and np.min(C)>=0 and np.max(C)<len(V)
nr,nc=C.shape
rr,cc=np.indices(C.shape)
rabs=rr*8+R0;cabs=cc*8+C0
inside=(rabs>=ra)&(rabs<=rb)&(cabs>=ca)&(cabs<=cb)
assert np.array_equal(C[inside],((rabs[inside]-ra)*609+cabs[inside]-ca))
assert np.array_equal(np.sort(C[~inside]),np.arange(nv,len(V)))
assert (int(raw.min()),int(raw.max()))==tuple(rec['source_minmax'])
assert int(np.count_nonzero(V[:,2]<0))==rec['negative_stored']
p0=osr.SpatialReference();p0.ImportFromEPSG(4326)
p1=osr.SpatialReference();p1.ImportFromEPSG(32636)
for p in (p0,p1):p.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
proj=osr.CoordinateTransformation(p0,p1)
e0,n0=720109.7122289033,3505754.061643758
def xy(r,c):
    lo=gt[0]+(c+.5)*gt[1];la=gt[3]+(r+.5)*gt[5]
    o=np.asarray(proj.TransformPoints(np.column_stack((lo,la))))[:,:2]-[e0,n0]
    return o.astype(np.float32)
xys=xy(rabs.ravel(),cabs.ravel()).reshape(nr,nc,2)
assert np.array_equal(V[C,:2],xys)
# Near old exact projection is independently established by same sample point ledger.
nrr,ncc=np.indices(nz.shape)
assert np.array_equal(V[:nv,:2],xy((nrr+ra).ravel(),(ncc+ca).ravel()))
clon=gt[0]+(ca+228+.5)*gt[1]; clat=gt[3]+(ra+254+.5)*gt[5]
l=proj.TransformPoint(clon-1e-5,clat);r=proj.TransformPoint(clon+1e-5,clat)
east=np.asarray(r[:2])-l[:2];east/=np.linalg.norm(east)
assert np.linalg.norm(h[:2]-east)<1e-8
# Face/edge/link graph: use links of directed physical edges at v, not corner connected-components implementation.
p=V.astype(np.float64)
q=p[F]
areas=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]); assert np.min(areas[:,2])>0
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
vr=np.zeros(len(V),np.int32);vc=np.zeros(len(V),np.int32)
vr[:nv]=(nrr+ra).ravel();vc[:nv]=(ncc+ca).ravel();vr[C]=rabs;vc[C]=cabs
gr,gc,gs=np.nonzero(cf>=0); ft=F[cf[gr,gc,gs]]
assert np.all((vr[ft]>=R0+8*gr[:,None])&(vr[ft]<=R0+8*(gr[:,None]+1))&(vc[ft]>=C0+8*gc[:,None])&(vc[ft]<=C0+8*(gc[:,None]+1)))
print('GEOMETRY',{'vertices':len(V),'faces':len(F),'edges':len(unique),'link_components':count,'boundary':len(O),'boundary_candidates':candidates,'area_m2':tri_area,'raw_exact':True,'old_near_exact':True,'normal_GLb_exact':True,'projection_exact':True,'min_area':float(np.min(areas[:,2])/2),'true_east_delta':float(np.linalg.norm(h[:2]-east)),'time':time.monotonic()-t0},flush=True)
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
assert len(edges)==len(w['edges'])==252
by=defaultdict(list)
for ww in w['witnesses']:by[ww['edge_index']].append(ww)
assert len(w['witnesses'])==466 and by.keys()==edges.keys()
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
        assert all(a[2]>0 for a in tv)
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
assert clipped==252 and nw==466
depth=((V.astype(np.float64)-eye)@B.T)[:,2]
print('HORIZON',{'outer_edges':len(O),'clipped':clipped,'witnesses_exact':nw,'min_depth_margin_m':depth_margin,'all_closed_unions_cover':True,'low_mesh_positive_depth_max_m':float(depth.max()),'no_farclip_certificate':True,'high_view_not_certified':True,'time':time.monotonic()-t0},flush=True)
```
## Part 2 source (executed)
```python
import pathlib, time, json, math, numpy as np
from osgeo import gdal, osr
gdal.UseExceptions();osr.UseExceptions()
t0=time.monotonic()
d=pathlib.Path('terramesh-measured-horizon-lod-private-20261225/actual')
ev=json.loads((d/'evidence.json').read_text())
with np.load(d/'geometry.npz',allow_pickle=False) as a:
    V=a['V_world'].astype(np.float64);F=a['F'];cf=a['cell_faces'];B=a['B'];h=a['h'];eye=a['eye'];outer=a['outer']
S=d.parent.parent/'terramesh-judea-dem-reference-private-20261225/source.tif'
ds=gdal.OpenEx(str(S),gdal.OF_RASTER|gdal.OF_READONLY);gt=ds.GetGeoTransform()
r0,r1,c0,c1=3,2499,694,3598
raw=ds.GetRasterBand(1).ReadAsArray(c0,r0,c1-c0+1,r1-r0+1)
g=osr.SpatialReference();g.ImportFromEPSG(4326);p=osr.SpatialReference();p.ImportFromEPSG(32636)
for u in (g,p):u.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
project=osr.CoordinateTransformation(g,p)
e0,n0=720109.7122289033,3505754.061643758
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
    take=~(allnear|allcoarse)
    rr,cc=ar[take],ac[take]
    if not len(rr):continue
    ll=gt[0]+(cc+.5)*gt[1];lt=gt[3]+(rr+.5)*gt[5]
    xy=(np.asarray(project.TransformPoints(np.column_stack((ll,lt))))[:,:2]-[e0,n0]).astype(np.float32).astype(np.float64)
    val=locate(xy,np.minimum((rr-r0)//8,cf.shape[0]-1),np.minimum((cc-c0)//8,cf.shape[1]-1))
    z=raw[rr-r0,cc-c0].astype(np.float64)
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
for k in ['omitted_native_count','matched_count','unmatched_count','unmatched_interior','unmatched_raw_view']:assert out[k]==o[k], (k,out[k],o[k])
for k,new in [('raw_interpolation_signed_m',out['signed']),('view_screen_error_px',out['screen'])]:
    for m in ('n','min','max','rmse','p95_abs','mean'):
        assert abs(o[k][m]-new[m]) <= max(2e-6,2e-7*abs(o[k][m])), (k,m,o[k][m],new[m])
assert out['unmatched_raw_view']>0 and o['precision_gate']==False
# Independent curvature: intersect actual unique projected PL edges with 401 horizontal rays.
E=np.vstack((F[:,[0,1]],F[:,[1,2]],F[:,[0,2]])); E.sort(axis=1);E=np.unique(E,axis=0)
L=V[E[:,0]]; R=V[E[:,1]]
# Project UTM XY offsets onto h and lateral. Keep only edges intersecting broad sector of a positive ray.
lon=h[:2];lat=np.array([h[1],-h[0]])
a=(L[:,:2]-eye[:2])@np.column_stack((lon,lat));b=(R[:,:2]-eye[:2])@np.column_stack((lon,lat))
# Conservative positive-half-sector / bounding wedge filter for performance. For an edge to cross any ray in [-25,25],
# at least one endpoint is nonnegative in each linear halfspace (otherwise entire segment excluded).
q=(np.maximum(a[:,0],b[:,0])>=0)&(np.maximum(tan*a[:,0]-a[:,1],tan*b[:,0]-b[:,1])>=0)&(np.maximum(tan*a[:,0]+a[:,1],tan*b[:,0]+b[:,1])>=0)
a=a[q];b=b[q];za=L[q,2];zb=R[q,2];dxy=b-a
PITCH=math.radians(-2); radius=6371000.
flat=[];curv=[];delta=[];reach=[]
for angle in np.linspace(-math.radians(25),math.radians(25),401):
    c,si=math.cos(angle),math.sin(angle)
    # test oriented cross against actual ray, not arctan angular broadphase.
    ca=a[:,0]*si-a[:,1]*c
    cb=b[:,0]*si-b[:,1]*c
    ii=np.flatnonzero(((ca<=0)&(cb>=0)|(ca>=0)&(cb<=0))&(ca!=cb))
    q=-ca[ii]/(cb[ii]-ca[ii])
    pos=a[ii]+q[:,None]*dxy[ii]
    dist=pos[:,0]*c+pos[:,1]*si
    z=za[ii]+q*(zb[ii]-za[ii])
    live=dist>1e-6
    dist=dist[live];z=z[live];ix=np.argsort(dist)
    dist=dist[ix];z=z[ix]
    # At the camera's native point source z463, all independent ray segments begin at that true entry.
    rr=np.r_[0.,dist];zz=np.r_[463.,z]
    mm=(zz[1:]-eye[2])/rr[1:]
    f=max(mm)
    sc=max(mm-rr[1:]/(2*radius))
    for i in np.flatnonzero(np.diff(rr)>1e-8):
        slope=(zz[i+1]-zz[i])/(rr[i+1]-rr[i]);a0=zz[i]-slope*rr[i]-eye[2]
        if a0<0:
            u=math.sqrt(-2*radius*a0)
            if rr[i]<u<rr[i+1]:
                sc=max(sc,slope+a0/u-u/(2*radius))
    flat.append(math.degrees(math.atan(f)));curv.append(math.degrees(math.atan(sc)));reach.append(dist[-1])
    # independent projection of equal-az virtual unit-horizontal rays in actual frame.
    w0=np.array([c,si,f]);w1=np.array([c,si,sc])
    rot=np.array([[math.cos(PITCH),0,math.sin(PITCH)],[0,1,0],[-math.sin(PITCH),0,math.cos(PITCH)]])
    a0=rot@w0; a1=rot@w1
    delta.append(abs(a0[2]/a0[0]-a1[2]/a1[0])*320/(2*tan))
out=dict(rays=len(flat),flat_minmax=[min(flat),max(flat)],sag_minmax=[min(curv),max(curv)],outer_distance=[min(reach),max(reach)],pixels=stats(np.array(delta)),time=time.monotonic()-t0)
print('CURVATURE_INDEPENDENT',json.dumps(out),flush=True)
c=ev['curvature']
for n,new in [('flat_skyline_deg',out['flat_minmax']),('sag_skyline_deg',out['sag_minmax']),('outer_intersection_m',out['outer_distance'])]:
    assert np.max(np.abs(np.asarray(c[n])-new))<1e-6,(n,c[n],new)
for m,x in out['pixels'].items():assert abs(x-c['sag_screen_delta_px'][m])<1e-6,(m,x,c['sag_screen_delta_px'][m])
assert max(delta)>1 and c['geodetic_precision_gate']==False
```
