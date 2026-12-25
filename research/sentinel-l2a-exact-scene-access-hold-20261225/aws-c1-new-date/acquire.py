"""One independently authorized alternate-date AWS C1 public native crop. No auth, no full objects."""
import pathlib as P,urllib.parse,re,json,hashlib,threading,os,time, traceback
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
import requests,numpy as np
from osgeo import gdal
D=P.Path(__file__).resolve().parent
t0=time.monotonic()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
meta=D/'corrected/metadata.json';assert sha(meta)=='5e29a755b9bccdfe2319ca82b79f8153852b94ad50712a55e5eff8c011abf87a'
data=json.loads(meta.read_bytes());fs=data['features'];assert len(fs)==10
roi=np.array([[35.28,31.395],[35.28,31.505],[35.4,31.505],[35.4,31.395]])
ks=['B02','B03','B04','SCL'];alias=['blue','green','red','scl'];host='e84-earth-search-sentinel-data.s3.us-west-2.amazonaws.com'
def coverage(f):
 p=np.array(f['geometry']['coordinates'][0]);v=np.diff(p,axis=0);w=roi[:,None,:]-p[:-1][None,:,:]
 x=v[None,:,0]*w[:,:,1]-v[None,:,1]*w[:,:,0]
 return bool(np.all(x>=0) or np.all(x<=0))
def valid(f):
 p=f['properties']
 if f['collection']!='sentinel-2-c1-l2a' or p['s2:nodata_pixel_percentage']!=0 or p['eo:cloud_cover']>5 or p['proj:epsg']!=32636 or p.get('storage:requester_pays') is not False or p['grid:code']!='MGRS-36RYV' or not coverage(f):return False
 for k,a in zip(ks,alias):
  x=f['assets'][a];u=urllib.parse.urlsplit(x['href']);res=20 if k=='SCL' else 10
  if u.scheme!='https' or u.hostname!=host or u.query or u.fragment or u.username or u.password or not u.path.startswith('/sentinel-2-c1-l2a/36/R/YV/') or not u.path.endswith('/'+k+'.tif'):return False
  if x['gsd']!=res or x['proj:shape']!=[109800//res]*2 or x['proj:transform']!=[res,0,699960,0,-res,3500040] or 'profile=cloud-optimized' not in x['type']:return False
  band=x['raster:bands'][0]
  if band['nodata']!=0 or band['data_type']!=('uint8' if k=='SCL' else 'uint16'):return False
  if k!='SCL' and not (band['scale']==.0001 and band['offset']==-.1):return False
 return True
# Only metadata-valid zero-nodata tiles; the 0%-cloud item is 100% nodata.
elig=[f for f in fs if valid(f)]
assert [x['id'] for x in elig] and elig[0]['id']=='S2B_T36RYV_20200828T082254_L2A'
assert elig[0]==min(elig,key=lambda x:x['properties']['eo:cloud_cover'])
F=elig[0];p=F['properties'];assert p['s2:product_uri']=='S2B_MSIL2A_20200828T081609_N0500_R121_T36RYV_20230413T182437.SAFE'
assets={k:F['assets'][a] for k,a in zip(ks,alias)}
out=D/'crop';out.mkdir()
session=requests.Session();session.headers.update({'User-Agent':'Terramesh-OpenData-Reflectance/0.1','Accept-Encoding':'identity'})
used={k:0 for k in ks};ranges={k:[] for k in ks};cache={k:[] for k in ks};errors=[]
sizes={k:int(assets[k]['file:size']) for k in ks}
MAX_TOTAL=40*1024*1024;MAX_ASSET=12*1024*1024;MAX_REQ=4*1024*1024
lock=threading.RLock();details={}
base={'scene':F['id'],'original_product':p['s2:product_uri'],'datetime':p['datetime'],'processing_baseline':p['s2:processing_baseline'],'tile':p['grid:code'],'tile_cloud_pct':p['eo:cloud_cover'],'tile_nodata_pct':p['s2:nodata_pixel_percentage'],'metadata_sha256':sha(meta),'scene_sun_az_alt':[p['view:sun_azimuth'],p['view:sun_elevation']],'source_notice':'Contains modified Copernicus Sentinel data 2020','official_registry':'https://registry.opendata.aws/sentinel-2-l2a-cogs/','legal_notice':'https://sentinels.copernicus.eu/documents/247904/690755/Sentinel_Data_Legal_Notice','requester_pays':False,'auth':None,'asset_metadata':assets,'eligible_ids':[x['id'] for x in elig],'rejected_100pct_nodata':fs[0]['id'],'rejected_nonzero_nodata_ids':[x['id'] for x in fs if x['properties']['s2:nodata_pixel_percentage']>0],'roi_UTM32636':[716520,3475620,728200,3488080],'source_crop_raw_bytes':9095800,'max_total_bytes':MAX_TOTAL,'max_asset_bytes':MAX_ASSET,'modern_only':True,'geometry_untouched':True,'no_full_objects':True}
def receipt(status,**kw):
 q={**base,'status':status,'verified_upstream_bytes':used,'total_verified_upstream_bytes':sum(used.values()),'ranges':ranges,'errors':errors,'actual_bands':details,'elapsed_s':time.monotonic()-t0,**kw}
 (out/'receipt.json').write_text(json.dumps(q,indent=2))
def union_count(a):
 n=0;end=-1
 for x,y in sorted(a):
  if y>end:n+=y-max(x,end+1)+1;end=y
 return n
def safe_read(k,a,b):
 with lock:
  for x,y,d in cache[k]:
   if x<=a and y>=b:return d[a-x:b-x+1]
  n=b-a+1
  if errors:raise RuntimeError('already failed; no retries')
  try:
   assert 0<=a<=b<sizes[k] and 0<n<=MAX_REQ and used[k]+n<=MAX_ASSET and sum(used.values())+n<=MAX_TOTAL
   assert union_count(ranges[k]+[[a,b]])<sizes[k],'full object download forbidden'
   with session.get(assets[k]['href'],headers={'Range':f'bytes={a}-{b}'},stream=True,allow_redirects=False,timeout=(12,25)) as r:
    assert r.status_code==206,'non206 status '+str(r.status_code)
    assert r.url==assets[k]['href'] and r.headers.get('Content-Encoding','identity')=='identity'
    m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range',''));assert m and tuple(map(int,m.groups()))==(a,b,sizes[k]),'invalid Content-Range or total'
    assert int(r.headers.get('Content-Length','-1'))==n
    d=r.raw.read(n+1);assert len(d)==n
   used[k]+=n;ranges[k].append([a,b]);cache[k].append((a,b,d));receipt('IN_PROGRESS')
   return d
  except Exception as e:
   errors.append({'asset':k,'range':[a,b],'error':type(e).__name__+': '+str(e)[:180]});receipt('HOLD_RANGE_FAILED')
   raise RuntimeError(str(errors[-1])) from None
class Relay(BaseHTTPRequestHandler):
 protocol_version='HTTP/1.0'
 def log_message(self,*args):pass
 def key(self):return self.path[1:-4] if self.path in ['/'+k+'.tif' for k in ks] else None
 def do_HEAD(self):
  k=self.key()
  if not k:self.send_error(404);return
  self.send_response(200);self.send_header('Content-Length',str(sizes[k]));self.send_header('Accept-Ranges','bytes');self.send_header('Content-Type','image/tiff');self.end_headers()
 def do_GET(self):
  k=self.key()
  if not k:self.send_error(404);return
  m=re.fullmatch(r'bytes=(\d+)-(\d+)',self.headers.get('Range',''))
  if not m:
   errors.append({'asset':k,'error':'bare or multirange rejected'});receipt('HOLD_RANGE_FAILED');self.send_error(416);return
  a,b=map(int,m.groups());b=min(b,sizes[k]-1)
  try:d=safe_read(k,a,b)
  except Exception:self.send_error(416);return
  self.send_response(206);self.send_header('Content-Length',str(len(d)));self.send_header('Content-Range',f'bytes {a}-{b}/{sizes[k]}');self.send_header('Accept-Ranges','bytes');self.send_header('Content-Type','image/tiff');self.end_headers();self.wfile.write(d)
def run():
 receipt('PROVENANCE_VALID_BEFORE_RANGE')
 # B02 first exact disclosed no-credential tiny Range. Any failure ends all.
 for k in ks:
  d=safe_read(k,0,16383)
  assert d[:4] in (b'II*\x00',b'MM\x00*',b'II+\x00',b'MM\x00+')
  print('header verified',k,len(d),sizes[k],flush=True)
 os.environ['NO_PROXY']='127.0.0.1,localhost'
 gdal.UseExceptions()
 for n,v in {'GDAL_DISABLE_READDIR_ON_OPEN':'EMPTY_DIR','CPL_VSIL_CURL_ALLOWED_EXTENSIONS':'.tif','CPL_VSIL_CURL_USE_HEAD':'YES','GDAL_HTTP_MULTIRANGE':'SERIAL','GDAL_HTTP_MAX_RETRY':'0','GDAL_HTTP_TIMEOUT':'35','CPL_VSIL_CURL_CHUNK_SIZE':'16384','CPL_VSIL_CURL_CACHE_SIZE':'16777216','VSI_CACHE':'FALSE','GDAL_NUM_THREADS':'1'}.items():gdal.SetConfigOption(n,v)
 server=ThreadingHTTPServer(('127.0.0.1',0),Relay);server.daemon_threads=True;th=threading.Thread(target=server.serve_forever,daemon=True);th.start();a={}
 try:
  for k in ks:
   d=gdal.OpenEx(f'/vsicurl/http://127.0.0.1:{server.server_port}/{k}.tif',gdal.OF_RASTER|gdal.OF_READONLY);assert d and d.RasterCount==1
   z=assets[k];b=d.GetRasterBand(1);gt=d.GetGeoTransform();q=z['proj:transform'];shape=z['proj:shape']
   assert d.GetSpatialRef().GetAuthorityCode(None)=='32636' and (d.RasterYSize,d.RasterXSize)==tuple(shape) and tuple(gt)==(q[2],q[0],0.,q[5],0.,q[4])
   assert b.DataType==(gdal.GDT_Byte if k=='SCL' else gdal.GDT_UInt16) and d.GetMetadataItem('LAYOUT','IMAGE_STRUCTURE')=='COG'
   assert b.GetNoDataValue() in (0,None)
   if k!='SCL':
    sc,of=b.GetScale(),b.GetOffset();assert (sc in (None,1.) and of in (None,0.)) or (sc==.0001 and of==-.1)
   x,y,w,h=(828,598,584,623) if k=='SCL' else (1656,1196,1168,1246)
   ar=b.ReadAsArray(x,y,w,h);assert ar.shape==(h,w) and ar.dtype==(np.uint8 if k=='SCL' else np.uint16) and not errors
   a[k]=ar;details[k]={'window_col_row_width_height':[x,y,w,h],'source_dtype':str(ar.dtype),'shape':shape,'transform':list(gt),'EPSG':32636,'COG_layout':True,'block_size':b.GetBlockSize(),'nodata_tag':b.GetNoDataValue(),'scale_tag':b.GetScale(),'offset_tag':b.GetOffset(),'minmax_DN':[int(ar.min()),int(ar.max())],'array_sha256':hashlib.sha256(ar.tobytes()).hexdigest(),'range_payload_bytes':used[k],'range_count':len(ranges[k]),'unique_range_bytes':union_count(ranges[k])}
   receipt('IN_PROGRESS');print('crop complete',k,details[k],flush=True);d=None
 finally:
  server.shutdown();server.server_close()
 assert not errors
 RGB=np.stack((a['B04'],a['B03'],a['B02']),axis=-1);SCL=a['SCL'];assert np.all(SCL<=11)
 SCL10=SCL.repeat(2,0).repeat(2,1);refl=RGB.astype(np.float32)*np.float32(.0001)-np.float32(.1)
 valid=np.isin(SCL10,[4,5])&(RGB!=0).all(2)&np.isfinite(refl).all(2)&(refl>=0).all(2)&(refl<=1).all(2)
 good=np.zeros_like(valid);good[1:-1,1:-1]=True
 for dy in [-1,0,1]:
  for dx in [-1,0,1]:good[1:-1,1:-1]&=valid[1+dy:valid.shape[0]-1+dy,1+dx:valid.shape[1]-1+dx]
 assert np.any(good)
 np.savez(out/'actual-crop.npz',raw_RGB=RGB,SCL20=SCL,SCL10=SCL10,linear_BOA=refl,valid_land=valid,valid_linear_support=good,geotransform10=np.array([716520.,10.,0.,3488080.,0.,-10.]),geotransform20=np.array([716520.,20.,0.,3488080.,0.,-20.]))
 receipt('CROP_READ_COMPLETE',crop_npz_sha=sha(out/'actual-crop.npz'),RGB10_shape=list(RGB.shape),SCL20_shape=list(SCL.shape),SCL20_counts={str(i):int((SCL==i).sum()) for i in range(12)},valid_land_pixels=int(valid.sum()),valid_interpolation_support_pixels=int(good.sum()),total_RGB_pixels=int(valid.size),invalid_DN0_pixels=int((RGB==0).any(2).sum()),outside_0_1_BOA_pixels=int(((refl<0)|(refl>1)).any(2).sum()),source_raw_DN_scale=.0001,source_raw_DN_offset=-.1,output_reflectance_percentiles_valid_RGB=np.percentile(refl[valid],[1,10,50,90,99],axis=0).tolist(),source_color_not_albedo=True)
 print('CROP_READ_COMPLETE',sum(used.values()),int(valid.sum()),flush=True)
try:run()
except Exception as e:
 if not errors:errors.append({'error':type(e).__name__+': '+str(e)[:200]})
 receipt('HOLD',raster_complete=False);print('HOLD',errors[-1],flush=True)
 raise SystemExit(2)
