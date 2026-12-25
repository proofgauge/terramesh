#!/usr/bin/env python3
"""Offline native-sample NASADEM to local metric Y-up GLB, no network."""
import argparse, hashlib, json, math, pathlib, struct, time, os
import numpy as np
from osgeo import gdal,osr
from pyproj import Transformer,CRS
gdal.UseExceptions()
SOURCE_DOI="10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001"
DISTRIBUTION_DOI="10.5069/G93T9FD9"
LIC="https://forum.earthdata.nasa.gov/viewtopic.php?t=5421"
META="https://portal.opentopography.org/datasetMetadata?otCollectionID=OT.032021.4326.2"
SOURCE_INFO="Native NASADEM point samples; EGM96 elevations, contemporary radar plus auxiliary fills; not ancient reconstruction."
def require(v,msg):
 if not bool(v):raise ValueError(msg)
def hashfile(p):return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def jsonwrite(p,x):
 with pathlib.Path(p).open('x') as f:json.dump(x,f,indent=2,allow_nan=False);f.write('\n')
def local_input(p):
 p=pathlib.Path(p)
 require(p.is_file() and p.suffix.lower() in ('.tif','.tiff'),'regular local GeoTIFF required; no network/URI')
 return p.resolve()
def read_native(path,window,expected_sha):
 path=local_input(path); actual=hashfile(path)
 require(actual==expected_sha and len(expected_sha)==64,'source SHA256 mismatch')
 ds=gdal.OpenEx(str(path),gdal.OF_RASTER|gdal.OF_READONLY)
 require(ds is not None and ds.RasterCount==1,'one source band')
 sr=ds.GetSpatialRef();require(sr is not None and sr.GetAuthorityCode(None)=='4326','strict WGS84 source CRS EPSG4326')
 gt=ds.GetGeoTransform()
 require(gt[2]==gt[4]==0. and gt[1]>0. and gt[5]<0.,'north-up source geotransform')
 require(ds.GetMetadataItem('AREA_OR_POINT')=='Point','native point raster required')
 x0,y0,W,H=window
 require(type(W) is int and type(H) is int and 2<=W<=1025 and 2<=H<=1025 and 0<=x0 and 0<=y0 and x0+W<=ds.RasterXSize and y0+H<=ds.RasterYSize,'bounded crop')
 b=ds.GetRasterBand(1);require(b.DataType==gdal.GDT_Int16 and b.GetNoDataValue()==-32768 and b.GetUnitType()=='m','NASADEM Int16 metre nodata contract')
 z=b.ReadAsArray(x0,y0,W,H)
 mask=b.GetMaskBand().ReadAsArray(x0,y0,W,H)
 require(z.shape==(H,W) and z.dtype==np.int16 and mask.shape==z.shape,'native window')
 invalid=int(np.count_nonzero((z==-32768)|(mask==0)))
 require(invalid==0,'source nodata in fixed crop; no fill')
 cols=np.arange(x0,x0+W,dtype=np.float64);rows=np.arange(y0,y0+H,dtype=np.float64)
 lon=gt[0]+(cols+.5)*gt[1];lat=gt[3]+(rows+.5)*gt[5]
 metadata=dict(source_sha256=actual,source_dimensions=[ds.RasterXSize,ds.RasterYSize],window_col_row_width_height=list(window),geo_transform=list(gt),
               source_area_or_point='Point',native_dtype='int16',nodata_value=-32768,invalid_count=invalid,mask_flags=int(b.GetMaskFlags()),mask_is_validity_not_fill_origin=True,
               pixel_fill_provenance='unknown; single DEM band, no auxiliary source map',auxiliary_water_and_source_masks='NUM source-index and SWB water-mask absent/unaudited; negative elevations retained, no water classification',native_lonlat_bounds=[float(lon.min()),float(lat.min()),float(lon.max()),float(lat.max())],horizontal_source_epsg=4326)
 ds=None
 return z,lon,lat,metadata
def orient(a,b,c):
 return (b[...,0]-a[...,0])*(c[...,1]-a[...,1])-(b[...,1]-a[...,1])*(c[...,0]-a[...,0])
def boundary_check(xy,H,W):
 ids=np.concatenate((np.arange(W),np.arange(1,H)*W+W-1,(H-1)*W+np.arange(W-2,-1,-1),np.arange(H-2,0,-1)*W))
 p=xy[ids].astype(np.float64); q=np.roll(p,-1,axis=0)
 aabb_min=np.minimum(p,q);aabb_max=np.maximum(p,q)
 for i in range(len(ids)):
  sel=np.flatnonzero((np.arange(len(ids))>i+1)&np.all(aabb_max>=aabb_min[i],axis=1)&np.all(aabb_min<=aabb_max[i],axis=1))
  if i==0:sel=sel[sel!=len(ids)-1]
  if sel.size:
   o1=orient(p[i],q[i],p[sel]);o2=orient(p[i],q[i],q[sel]);o3=orient(p[sel],q[sel],p[i]);o4=orient(p[sel],q[sel],q[i])
   # Conservative closed sign/boundary contact check; ambiguous near-zero signs fail only if opposing segments' AABBs overlap.
   hit=((o1>=-1e-9)&(o2<=1e-9)|(o2>=-1e-9)&(o1<=1e-9))&((o3>=-1e-9)&(o4<=1e-9)|(o4>=-1e-9)&(o3<=1e-9))
   require(not np.any(hit),'projected nonadjacent boundary intersection/touch')
 # Conservative inner rectangle avoiding all four sides, verified later by camera rays.
 g=xy.reshape(H,W,2)
 safe=[float(g[:,0,0].max()),float(g[-1,:,1].max()),float(g[:,-1,0].min()),float(g[0,:,1].min())]
 require(safe[0]<safe[2] and safe[1]<safe[3],'interior safe rectangle')
 centre=g[H//2,W//2]
 require(safe[0]<centre[0]<safe[2] and safe[1]<centre[1]<safe[3],'safe rectangle inside boundary')
 return ids,safe
def mesh(z,lon,lat,centre):
 H,W=z.shape
 proj=Transformer.from_crs(CRS.from_epsg(4326),CRS.from_epsg(32636),always_xy=True,allow_ballpark=False)
 E0,N0=proj.transform(*centre)
 ll,tt=np.meshgrid(lon,lat);E,N=proj.transform(ll,tt)
 xy=np.stack((E-E0,N-N0),axis=-1).reshape(-1,2)
 require(np.isfinite(xy).all(),'projection finite')
 world64=np.column_stack((xy,z.ravel().astype(np.float64)))
 world=world64.astype('<f4')
 require(np.array_equal(world[:,2].astype(np.int16),z.ravel()) and np.array_equal(world[:,2].astype(np.float64),world64[:,2]),'native elevation exact')
 a=(np.arange(H-1)[:,None]*W+np.arange(W-1)[None,:]).ravel()
 d=a+W;e=d+1;b=a+1
 faces=np.empty((2*len(a),3),dtype='<u4');faces[0::2]=np.column_stack((a,d,e));faces[1::2]=np.column_stack((a,e,b))
 w64=world.astype(np.float64)
 cross=np.cross(w64[faces[:,1]]-w64[faces[:,0]],w64[faces[:,2]]-w64[faces[:,0]])
 require(np.isfinite(cross).all() and np.all(cross[:,2]>0.),'actual stored XY strictly upward/nondegenerate')
 # Disk topology exact edge incidence, actual uint32 index buffer.
 edges=np.concatenate((faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]),axis=0)
 key=(np.minimum(edges[:,0],edges[:,1]).astype(np.uint64)<<np.uint64(32))|np.maximum(edges[:,0],edges[:,1]).astype(np.uint64)
 unique,count=np.unique(key,return_counts=True); boundary_expected=2*(H+W-2)
 require(np.all((count==1)|(count==2)) and int(np.count_nonzero(count==1))==boundary_expected and len(world)-len(unique)+len(faces)==1,'open disk manifold edge incidence/Euler')
 ids,safe=boundary_check(world[:,:2],H,W)
 bkeys=(np.minimum(ids,np.roll(ids,-1)).astype(np.uint64)<<np.uint64(32))|np.maximum(ids,np.roll(ids,-1)).astype(np.uint64)
 require(np.array_equal(np.sort(bkeys),unique[count==1]),'exact outer boundary')
 # Positive orientation + simple boundary of triangulated disk verifies PL map is unfolded.
 normals=np.zeros_like(w64)
 for i in range(3):np.add.at(normals,faces[:,i],cross)
 norms=np.linalg.norm(normals,axis=1)
 require(np.all(norms>0.) and np.isfinite(norms).all(),'vertex normals')
 normals=(normals/norms[:,None]).astype('<f4')
 require(np.all(normals[:,2]>0.),'upward normals')
 positions=np.column_stack((world[:,0],world[:,2],-world[:,1])).astype('<f4')
 normal_glb=np.column_stack((normals[:,0],normals[:,2],-normals[:,1])).astype('<f4')
 info=dict(utm_origin_m=[float(E0),float(N0)],center_lonlat_deg=list(centre),horizontal_crs_epsg=32636,
           local_glb_axis="X=easting-E0, Y=EGM96_height, Z=-(northing-N0); metres; no exaggeration",
           vertical_crs_epsg=5773,vertical_origin_m=0.,resampled=False,vertical_error_m=0.,max_xy_float32_error_m=float(np.max(np.abs(world[:,:2].astype(float)-xy))),
           vertices=len(world),triangles=len(faces),open_boundary_edges=boundary_expected,euler_disk=1,min_projected_face_area_m2=float(cross[:,2].min()/2),
           min_surface_face_area_m2=float(np.linalg.norm(cross,axis=1).min()/2),vertical_minmax_m=[int(z.min()),int(z.max())],
           local_xy_bbox_m=[float(world[:,0].min()),float(world[:,1].min()),float(world[:,0].max()),float(world[:,1].max())],
           safe_rectangle_m=safe,xy_projection_transform="EPSG4326 to EPSG32636 (always_xy; horizontal only)",
           core_8km_native_sample_count=int(np.count_nonzero((np.abs(world[:,0])<=4000)&(np.abs(world[:,1])<=4000))),
           core_2km_native_sample_count=int(np.count_nonzero((np.abs(world[:,0])<=1000)&(np.abs(world[:,1])<=1000))),
           no_vertical_exaggeration=True)
 return world,world64,positions,faces,normal_glb,info
def write_glb(path,positions,indices,normals,provenance):
 # glTF 2.0 one mesh, 32-bit indices, no external resources or textures.
 arrays=(positions,normals,indices.ravel())
 parts=[];views=[];off=0
 for a,target in zip(arrays,(34962,34962,34963)):
  buf=np.ascontiguousarray(a).tobytes()
  views.append(dict(buffer=0,byteOffset=off,byteLength=len(buf),target=target));parts.append(buf);off+=len(buf)
  padding=(-off)%4;parts.append(bytes(padding));off+=padding
 blob=b''.join(parts)
 obj={"asset":{"version":"2.0","generator":"Terramesh measured NASADEM native-sample research","extras":provenance},
      "scene":0,"scenes":[{"nodes":[0]}],"nodes":[{"mesh":0,"name":"NASADEM native measured surface"}],
      "meshes":[{"primitives":[{"attributes":{"POSITION":0,"NORMAL":1},"indices":2,"material":0,"mode":4}]}],
      "materials":[{"name":"Neutral heightfield preview (not measured color)","pbrMetallicRoughness":{"baseColorFactor":[.45,.42,.36,1.],"roughnessFactor":.9,"metallicFactor":0.}}],
      "buffers":[{"byteLength":len(blob)}],"bufferViews":views,
      "accessors":[{"bufferView":0,"componentType":5126,"count":len(positions),"type":"VEC3","min":positions.min(axis=0).tolist(),"max":positions.max(axis=0).tolist()},
                   {"bufferView":1,"componentType":5126,"count":len(normals),"type":"VEC3"},
                   {"bufferView":2,"componentType":5125,"count":indices.size,"type":"SCALAR","min":[int(indices.min())],"max":[int(indices.max())]}]}
 js=json.dumps(obj,separators=(',',':'),ensure_ascii=True,allow_nan=False).encode();js+=b' '*((-len(js))%4)
 with path.open('xb') as f:f.write(struct.pack('<4sII',b'glTF',2,12+8+len(js)+8+len(blob)));f.write(struct.pack('<I4s',len(js),b'JSON'));f.write(js);f.write(struct.pack('<I4s',len(blob),b'BIN\x00'));f.write(blob)
def read_glb(path,positions,indices,normals):
 raw=path.read_bytes();magic,version,length=struct.unpack_from('<4sII',raw)
 require(magic==b'glTF' and version==2 and length==len(raw),'GLB header')
 n,kind=struct.unpack_from('<I4s',raw,12);require(kind==b'JSON','JSON chunk');j=json.loads(raw[20:20+n]); bn,bkind=struct.unpack_from('<I4s',raw,20+n)
 require(bkind==b'BIN\x00' and 28+n+bn==len(raw),'BIN chunk')
 blob=memoryview(raw)[28+n:]
 for info,expected in zip(j['bufferViews'],(positions,normals,indices.ravel())):
  data=blob[info['byteOffset']:info['byteOffset']+info['byteLength']]
  got=np.frombuffer(data,dtype=expected.dtype).reshape(expected.shape)
  require(np.array_equal(got,expected),'GLB raw accessor exact')
 return dict(glb_sha256=hashfile(path),glb_bytes=len(raw),positions_indices_normals_exact=True)
def build(path,window,centre,expected_sha,out):
 t=time.monotonic();out=pathlib.Path(out);out.mkdir(exist_ok=False)
 z,lon,lat,src=read_native(path,window,expected_sha)
 w,w64,positions,F,normals,info=mesh(z,lon,lat,centre)
 provenance=dict(source=SOURCE_INFO,nasa_original_doi=SOURCE_DOI,distribution_doi=DISTRIBUTION_DOI,original_license="CC0 per NASA LP DAAC",license_confirmation=LIC,distribution_metadata=META,
  accessed="2026-12-25",collection="NASADEM_HGT.001",survey="SRTM 2000-02-11 to 2000-02-21, subsequent auxiliary fills/reprocessing, unknown per-pixel vintage",
  archaeology_caution="Modern road/drainage modifications documented near fixed Bir el-Umdan center (DOI 10.3390/land13101679); no actual pixel identification or editing; not historical reconstruction.",
  source_data_private=True,**src,**info)
 glb=out/'measured.glb';write_glb(glb,positions,F,normals,provenance);verify=read_glb(glb,positions,F,normals)
 with (out/'geometry.npz').open('xb') as f:np.savez(f,V_world=w,V_world64=w64,V_glb=positions,F=F,N_glb=normals,raw_z=z,lon=lon,lat=lat)
 metadata=dict(**provenance,**verify,geometry_npz_sha256=hashfile(out/'geometry.npz'),elapsed_s=time.monotonic()-t)
 jsonwrite(out/'provenance.json',metadata)
 return metadata
def selftest(out):
 out=pathlib.Path(out);out.mkdir(exist_ok=False)
 path=out/'synthetic.tif';drv=gdal.GetDriverByName('GTiff')
 def raster(p,z,point=True,rotation=0):
  H,W=z.shape;ds=drv.Create(str(p),W,H,1,gdal.GDT_Int16);sr=osr.SpatialReference();sr.ImportFromEPSG(4326);ds.SetSpatialRef(sr)
  ds.SetGeoTransform((35-1/7200,1/3600,rotation,32+1/7200,0.,-1/3600));ds.SetMetadataItem('AREA_OR_POINT','Point' if point else 'Area')
  band=ds.GetRasterBand(1);band.SetNoDataValue(-32768);band.SetUnitType('m');band.WriteArray(z);band.FlushCache();ds.FlushCache();ds=None
 z=np.arange(20,dtype=np.int16).reshape(4,5)-10;raster(path,z)
 r=build(path,(0,0,5,4),(35.0005,31.9995),hashfile(path),out/'tiny')
 require(r['vertices']==20 and r['triangles']==24 and r['vertical_error_m']==0. and r['vertical_minmax_m']==[-10,9],'synthetic native exact')
 tests=[]
 for kind in ('nodata','nonpoint','rotation'):
  bad=out/(kind+'.tif'); zz=z.copy()
  if kind=='nodata':zz[1,2]=-32768
  raster(bad,zz,point=kind!='nonpoint',rotation=.001 if kind=='rotation' else 0.)
  try:read_native(bad,(0,0,5,4),hashfile(bad))
  except ValueError:tests.append(kind)
 require(len(tests)==3,'invalid fixture accepted')
 jsonwrite(out/'selftest.json',dict(status='PASS',native_negative=True,vertex_count=20,triangle_count=24,rejected=tests))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--input');p.add_argument('--output',required=True);p.add_argument('--window',nargs=4,type=int,metavar=('COL','ROW','WIDTH','HEIGHT'))
 p.add_argument('--center',nargs=2,type=float,metavar=('LON','LAT'));p.add_argument('--expected-sha256');p.add_argument('--selftest',action='store_true')
 a=p.parse_args()
 if a.selftest:selftest(a.output);print('PREFLIGHT PASS')
 else:
  require(a.input is not None and a.window is not None and a.center is not None and a.expected_sha256 is not None,'required actual inputs')
  print(json.dumps(build(a.input,tuple(a.window),tuple(a.center),a.expected_sha256,a.output),allow_nan=False))
