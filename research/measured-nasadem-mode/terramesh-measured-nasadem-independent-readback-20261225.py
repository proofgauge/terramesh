"""Independent saved-only NASADEM geometry/GLB/camera audit. No writes, no producer import."""
import hashlib,json,struct,time,math
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from osgeo import gdal
from pyproj import Proj
beg=time.monotonic()
root=Path("terramesh-measured-nasadem-private-20261225")
source=Path("terramesh-judea-dem-reference-private-20261225/source.tif")
files={"PLAN.md":"f607b630ced2c08d1fa94b7a495d1addff35ce58624ca24a16f6b811b4ac03b5",
"measured_dem.py":"5dcecffc731d0380af255b0a62037401bbfe297d296f63a6125edad036d45c65",
"actual/measured.glb":"68d9e4f5f39360295e067f3807fde33bd97c6e459d954b055e29d308cccdff2d",
"actual/geometry.npz":"01f4b37d9615b2b65d782d092cb92df354b5d56d9a27155eb5fafb3c9a8c4481",
"actual/provenance.json":"b5ac2dc09c6c9004cae322bea76fc8f37f44af13b8ca9a1fc952d325770175dd",
"actual/camera-evidence.json":"5a6288b5dacb4d764849dc5143528ed20f714bd22a21cece3f8945d2854d22e9",
"actual/camera-evidence-continuation.json":"5a6288b5dacb4d764849dc5143528ed20f714bd22a21cece3f8945d2854d22e9"}
def sha(p):
 with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
for f,h in files.items():assert sha(root/f)==h,f
assert sha(source)=="5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21"
p=json.loads((root/"actual/provenance.json").read_text())
cam=json.loads((root/"actual/camera-evidence.json").read_text())
with np.load(root/"actual/geometry.npz",allow_pickle=False) as d:z={k:d[k] for k in d.files}
H,W=513,609; V=H*W;T=2*(H-1)*(W-1)
world=z["V_world"];world64=z["V_world64"];F=z["F"];positions=z["V_glb"];normals=z["N_glb"]
for a,shape,dtype in ((world,(V,3),"<f4"),(world64,(V,3),"<f8"),(F,(T,3),"<u4"),(positions,(V,3),"<f4"),(normals,(V,3),"<f4"),(z["raw_z"],(H,W),"<i2"),(z["lon"],(W,),"<f8"),(z["lat"],(H,),"<f8")):
 assert a.shape==shape and a.dtype==np.dtype(dtype) and np.isfinite(a).all()
# Independently read exact native samples in GDAL read-only mode; no resampling.
gdal.UseExceptions()
ds=gdal.Open(str(source),gdal.GA_ReadOnly)
assert (ds.RasterXSize,ds.RasterYSize,ds.RasterCount)==(3601,3601,1)
assert ds.GetSpatialRef().GetAuthorityCode(None)=="4326"
assert ds.GetMetadataItem("AREA_OR_POINT")=="Point"
gt=ds.GetGeoTransform();assert list(gt)==p["geo_transform"] and gt[2]==gt[4]==0 and gt[1]==-gt[5]==1/3600
B=ds.GetRasterBand(1);assert B.DataType==gdal.GDT_Int16 and B.GetUnitType()=="m" and B.GetNoDataValue()==-32768
native=B.ReadAsArray(854,947,W,H);valid=B.GetMaskBand().ReadAsArray(854,947,W,H)
assert native.dtype==np.int16 and native.shape==(H,W) and np.all(native!=-32768) and np.all(valid)
assert np.array_equal(native,z["raw_z"]) and np.array_equal(native.reshape(-1),world[:,2]) and np.array_equal(native.reshape(-1),world64[:,2])
# Point-coordinate integer lattice from known native tile; alternate direct projection interface.
lon=35+np.arange(854,854+W)/3600;lat=32-np.arange(947,947+H)/3600
llerr=max(abs(lon-z["lon"]).max(),abs(lat-z["lat"]).max()); assert llerr<1e-13
U=Proj(proj="utm",zone=36,datum="WGS84",units="m")
E0,N0=U(*p["center_lonlat_deg"])
assert np.max(np.abs(np.array([E0,N0])-p["utm_origin_m"]))<1e-8
E,N=U(np.tile(lon,H),np.repeat(lat,W))
projected=np.stack((E-E0,N-N0),axis=1)
projerr=float(abs(projected-world64[:,:2]).max()); assert projerr<1e-7
quant=float(abs(world.astype(float)-world64).max());assert quant<=.0005 and np.array_equal(world,world64.astype("<f4"))
assert np.array_equal(positions,world[:,[0,2,1]]*np.array([1,1,-1],dtype="<f4"))
assert p["vertical_crs_epsg"]==5773 and p["vertical_origin_m"]==0 and p["vertical_error_m"]==0 and not p["resampled"]
assert p["pixel_fill_provenance"].startswith("unknown") and "absent/unaudited" in p["auxiliary_water_and_source_masks"]
# Verify the specified topological strip using all indices and both oriented sides.
a=(np.arange(H-1)[:,None]*W+np.arange(W-1)[None,:]).ravel()
assert np.array_equal(F[::2],np.array([a,a+W,a+W+1]).T) and np.array_equal(F[1::2],np.array([a,a+W+1,a+1]).T)
e=F.ravel();f=F[:,[1,2,0]].ravel()
lo=np.minimum(e,f).astype(np.int64);hi=np.maximum(e,f).astype(np.int64)
key=lo*V+hi;unique,ix,count=np.unique(key,return_inverse=True,return_counts=True)
assert np.all((count==1)|(count==2))
signed=np.bincount(ix,weights=np.where(e<f,1.,-1.))
assert np.all(signed[count==2]==0) and np.all(abs(signed[count==1])==1)
boundary=np.r_[np.arange(W),np.arange(1,H)*W+W-1,(H-1)*W+np.arange(W-2,-1,-1),np.arange(H-2,0,-1)*W]
nxt=np.roll(boundary,-1);assert np.array_equal(unique[count==1],np.sort(np.minimum(boundary,nxt)*V+np.maximum(boundary,nxt)))
assert len(boundary)==len(np.unique(boundary))==2240 and V-len(unique)+T==1
del e,f,lo,hi,key,ix,count,signed
v=world.astype(float); tri=v[F]; c=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
assert (c[:,2]>0).all()
area2min=float(c[:,2].min());area3min=float(np.linalg.norm(c,axis=1).min())
# Cross-check GLB normal orientation and area-weighted normals by independent bincount.
acc=np.stack([np.bincount(F.ravel(),weights=np.repeat(c[:,k],3),minlength=V) for k in range(3)],axis=1)
expected=acc/np.linalg.norm(acc,axis=1)[:,None];expected=expected[:,[0,2,1]]*np.array([1,1,-1])
normdiff=float(np.max(np.abs(normals-expected)));norm_unit=float(np.max(np.abs(np.linalg.norm(normals.astype(float),axis=1)-1)))
assert normdiff<1e-7 and norm_unit<1e-7 and np.all(normals[:,1]>0)
# Exact dyadic boundary predicates only for AABB-admissible non-adjacent pairs.
xy=v[boundary,:2];nextxy=np.roll(xy,-1,axis=0);aabblo=np.minimum(xy,nextxy);aabbhi=np.maximum(xy,nextxy)
def qq(a):return tuple(Q(float(k)) for k in a)
pts=list(map(qq,xy));n=len(pts); testpairs=0
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def on(a,b,p):return orient(a,b,p)==0 and all(min(x,y)<=z<=max(x,y) for x,y,z in zip(a,b,p))
def intersect(a,b,c,d):
 ab1,ab2,cd1,cd2=orient(a,b,c),orient(a,b,d),orient(c,d,a),orient(c,d,b)
 return (ab1*ab2<0 and cd1*cd2<0) or on(a,b,c) or on(a,b,d) or on(c,d,a) or on(c,d,b)
for i in range(n):
 # Adjacent endpoints are allowed, but collinear reversal/overlap is not.
 a0,b0,c0=pts[i-1],pts[i],pts[(i+1)%n]
 assert a0!=b0 and b0!=c0 and not on(a0,b0,c0) and not on(b0,c0,a0)
 js=np.flatnonzero(np.all(aabblo<=aabbhi[i],axis=1)&np.all(aabbhi>=aabblo[i],axis=1))
 for j in js:
  if j<=i+1 or (i==0 and j==n-1):continue
  testpairs+=1;assert not intersect(pts[i],pts[(i+1)%n],pts[j],pts[(j+1)%n])
# All rectangle sides strictly avoid boundary interior. A point-in-polygon test certifies rectangle interior.
g=v.reshape(H,W,3)
rect=[g[:,0,0].max(),g[-1,:,1].max(),g[:,-1,0].min(),g[0,:,1].min()]
assert np.array_equal(rect,p["safe_rectangle_m"])
assert rect[0]<0<rect[2] and rect[1]<0<rect[3]
winding=0
for u,w in zip(pts,pts[1:]+pts[:1]):
 det=orient(u,w,(Q(0),Q(0)))
 if u[1]<=0<w[1] and det>0:winding+=1
 if w[1]<=0<u[1] and det<0:winding-=1
assert winding==-1  # stored perimeter traverses clockwise; triangle orientation independently positive
# GLB independent chunk and accessor readback: all offsets, counts, component type, bound declarations.
raw=(root/"actual/measured.glb").read_bytes()
assert struct.unpack_from("<4sII",raw,0)==(b"glTF",2,len(raw))
nj,k=struct.unpack_from("<I4s",raw,12);assert k==b"JSON" and nj%4==0
j=json.loads(raw[20:20+nj]);nb,k=struct.unpack_from("<I4s",raw,20+nj)
assert k==b"BIN\0" and nb%4==0 and 28+nj+nb==len(raw)
blob=memoryview(raw)[28+nj:]
assert j["asset"]["version"]=="2.0" and all(p[k]==val for k,val in j["asset"]["extras"].items())
assert j["scene"]==0 and j["scenes"]==[{"nodes":[0]}] and len(j["nodes"])==1 and set(j["nodes"][0])=={"mesh","name"} and j["nodes"][0]["mesh"]==0
assert j["meshes"]==[{"primitives":[{"attributes":{"POSITION":0,"NORMAL":1},"indices":2,"material":0,"mode":4}]}]
assert j["buffers"]==[{"byteLength":nb}] and not any(k in j for k in ("extensions","extensionsRequired","textures","images","skins","animations"))
mat=j["materials"][0]["pbrMetallicRoughness"]; assert mat=={"baseColorFactor":[.45,.42,.36,1.],"roughnessFactor":.9,"metallicFactor":0.}
assert len(j["accessors"])==len(j["bufferViews"])==3
end=0
for i,(expected_data,dtype,ctype,typ,cnt,target) in enumerate(((positions,"<f4",5126,"VEC3",V,34962),(normals,"<f4",5126,"VEC3",V,34962),(F.reshape(-1),"<u4",5125,"SCALAR",T*3,34963))):
 ac=j["accessors"][i];view=j["bufferViews"][i]
 assert ac["bufferView"]==i and ac["componentType"]==ctype and ac["type"]==typ and ac["count"]==cnt and "sparse" not in ac and not ac.get("normalized",False)
 assert view=={"buffer":0,"byteOffset":end,"byteLength":expected_data.nbytes,"target":target}
 assert ac.get("byteOffset",0)==0 and end%4==0
 actual_data=np.frombuffer(blob[end:end+expected_data.nbytes],dtype=dtype).reshape(expected_data.shape)
 assert actual_data.tobytes()==expected_data.tobytes()
 end+=expected_data.nbytes
 for k,reduce in (("min",np.min),("max",np.max)):
  if i in (0,2):
   expect=np.atleast_1d(reduce(expected_data,axis=0)).tolist();assert ac[k]==expect
assert end==nb
# Analytic rectangular frustum independently reconstructed using camera eye and target.
# At z_min every positive linear combination of corner rays intersects the convex safe rectangle.
assert cam["actual_import_vertices"]==V and cam["actual_import_faces"]==T and cam["world_position_max_abs_error_m"]==0 and cam["actual_F_topology_exact"]
assert cam["safe_rectangle_m"]==rect
cams=[]
def margin(q):return min(q[0]-rect[0],rect[2]-q[0],q[1]-rect[1],rect[3]-q[1])
hmin,hmax=int(native.min()),int(native.max())
for row in cam["cameras"]:
 eye=np.asarray(row["eye"]);target=np.asarray(row["target"]);f=target-eye;f=f/np.linalg.norm(f);r=np.cross(f,[0.,0.,1.]);r/=np.linalg.norm(r);u=np.cross(r,f)
 assert eye[2]==hmax+2600 and np.array_equal(target,[0.,0.,(hmin+hmax)/2])
 h=math.tan(math.radians(35)/2);vv=h*426/640
 corners=np.array([f+i*h*r+j*vv*u for i in (-1,1) for j in (-1,1)])
 assert np.all(corners[:,2]<0)
 t=(hmin-eye[2])/corners[:,2]; assert np.all((t>1)&(t<50000))
 hits=eye+corners*t[:,None]
 saved=np.asarray(row["corner_intersections"])[:,:3]
 nearest=np.argmin(np.linalg.norm(hits[:,None,:]-saved[None,:,:],axis=2),axis=1)
 err=float(np.max(np.abs(hits-saved[nearest])))
 assert len(set(nearest))==4 and err<.02
 minmargin=min(map(margin,hits));assert minmargin>=100 and margin(eye)>=100
 cams.append(dict(name=row["name"],analytic_corner_max_error_m=err,min_corner_margin_m=float(minmargin),eye_margin_m=float(margin(eye)),corner_forward_t_range_m=[float(t.min()),float(t.max())],most_shallow_corner_dz=float(corners[:,2].max())))
out=dict(scope="saved native geometry and camera-frustum proof; no rendering, historic terrain, or new source claim",
 file_hashes=files,source_shape=[3601,3601],native_window=[854,947,W,H],source_mask_flags=B.GetMaskFlags(),invalid=int(np.count_nonzero(~valid.astype(bool)|(native==-32768))),sample_count=V,native_minmax=[hmin,hmax],negative_count=int(np.count_nonzero(native<0)),zero_count=int(np.count_nonzero(native==0)),longitude_latitude_max_deg_error=float(llerr),horizontal_proj_max_m_error=projerr,horizontal_f32_max_m_error=quant,vertical_m_error=0.0,triangles=T,edges=len(unique),boundary=len(boundary),euler=V-len(unique)+T,minimum_projected_area_m2=area2min/2,minimum_surface_area_m2=area3min/2,projected_total_m2=float(c[:,2].sum()/2),surface_total_m2=float(np.linalg.norm(c,axis=1).sum()/2),exact_dyadic_nonadjacent_boundary_aabb_pairs=testpairs,winding=winding,safe_rectangle_m=rect,normal_max_component_error=normdiff,normal_unit_error=norm_unit,core8=int(np.count_nonzero(np.all(abs(world[:,:2])<=4000,axis=1))),core2=int(np.count_nonzero(np.all(abs(world[:,:2])<=1000,axis=1))),glb_accessors_bits_exact=True,cameras=cams,wall_s=time.monotonic()-beg)
print(json.dumps(out,indent=2,allow_nan=False))
