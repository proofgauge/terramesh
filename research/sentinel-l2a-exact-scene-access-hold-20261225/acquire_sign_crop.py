"""Authorized exact public Planetary Computer scene, bounded COG range-only crop.
No account, no signed URL/token saved, no full downloads, no other scenes."""
from pathlib import Path
import urllib.parse,re,threading,json,hashlib,os,time
from http.server import ThreadingHTTPServer,BaseHTTPRequestHandler
import requests,numpy as np
from osgeo import gdal
D=Path(__file__).resolve().parent
assert hashlib.sha256((D/'planetarycomputer-metadata.json').read_bytes()).hexdigest()=='bb01f79fadb5a0299adc308d3daa170305553bb4d2dca512a9c396d2d009e667'
assert hashlib.sha256((D/'item-metadata.json').read_bytes()).hexdigest()=='6965d365c2314c47b11c4b51d707f125eb177d5a73c60b5512727b95411280ff'
PC=json.loads((D/'planetarycomputer-metadata.json').read_text())['features'];assert len(PC)==1;PC=PC[0]
ORIG=json.loads((D/'item-metadata.json').read_text())
assert PC['properties']['s2:product_uri']==ORIG['id']+'.SAFE' and PC['properties']['s2:processing_baseline']=='05.11' and PC['properties']['s2:mgrs_tile']=='36RYV'
from datetime import datetime
assert datetime.fromisoformat(PC['properties']['datetime'].replace('Z','+00:00'))==datetime.fromisoformat(ORIG['properties']['datetime'].replace('Z','+00:00'))
keys=['B02','B03','B04','SCL'];aliases=['B02_10m','B03_10m','B04_10m','SCL_20m']
base='sentinel2l2a01.blob.core.windows.net';container='sentinel2-l2';paths={}
for k,a in zip(keys,aliases):
 p=PC['assets'][k];q=ORIG['assets'][a];u=urllib.parse.urlsplit(p['href'])
 assert u.scheme=='https' and u.hostname==base and not u.query and not u.fragment and not u.username and not u.password and u.path.startswith('/'+container+'/36/R/YV/2025/08/07/'+ORIG['id']+'.SAFE/')
 assert u.path.endswith('.tif') and 'profile=cloud-optimized' in p['type']
 for field in ('gsd','proj:shape','proj:transform','proj:bbox'):assert p[field]==q[field]
 paths[k]=p['href']
out=D/'crop-sign';out.mkdir()
s=requests.Session()
ua='Terramesh-OpenData-Reflectance/0.1 (exact range crop research)'
s.headers.update({'User-Agent':ua,'Accept-Encoding':'identity'})
# Official documented publicly available SAS endpoint; no credentials or sign-in.
# One alternate official public sign endpoint (the documented token API
# timed out with zero raster bytes). Only the exact first asset is signed.
# Official container-scoped read signature may then cover the same four
# authorized assets. No further retry/account/substitute.
sign_url='https://planetarycomputer.microsoft.com/api/sas/v1/sign'
try:
 with s.get(sign_url,params={'href':paths[keys[0]]},stream=True,allow_redirects=False,timeout=(10,35)) as z:
  assert z.status_code==200,'public sign unavailable'
  b=z.raw.read(65537);assert len(b)<=65536
  href=json.loads(b)['href'];u=urllib.parse.urlsplit(href);orig=urllib.parse.urlsplit(paths[keys[0]])
  assert u.scheme=='https' and u.hostname==orig.hostname and u.path==orig.path and not u.fragment
  token=u.query
except Exception as e:
 raise RuntimeError('Public sign acquisition failed: '+type(e).__name__) from None
q=urllib.parse.parse_qs(token);assert q.get('sig') and q.get('sp') and q.get('se') and q.get('sr')==['c'] and set(q['sp'][0])<=set('rl')
signed={k:paths[k]+'?'+token for k in keys}
MAX_TOTAL=40*1024*1024;MAX_ASSET=12*1024*1024;MAX_REQUEST=4*1024*1024
lengths={};used={k:0 for k in keys};ranges={k:[] for k in keys};cache={k:[] for k in keys};errors=[];lock=threading.RLock()
def safe_read(k,a,b):
 # Only a single explicit byte range. No bare file request, automatic retry,
 # redirect, body download on non-206 or full-asset fallback.
 with lock:
  for aa,bb,data in cache[k]:
   if aa<=a and bb>=b:return data[a-aa:b-aa+1]
  n=b-a+1
  assert 0<n<=MAX_REQUEST and used[k]+n<=MAX_ASSET and sum(used.values())+n<=MAX_TOTAL,'range budget exceeded'
  if k in lengths:assert b<lengths[k] and not (a==0 and n==lengths[k]),'full asset forbidden'
  try:
   with s.get(signed[k],headers={'Range':f'bytes={a}-{b}'},stream=True,allow_redirects=False,timeout=(12,25)) as res:
    assert res.status_code==206,'non206 status '+str(res.status_code)
    assert urllib.parse.urlsplit(res.url).hostname==base and urllib.parse.urlsplit(res.url).path==urllib.parse.urlsplit(paths[k]).path
    m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',res.headers.get('Content-Range',''))
    assert m,'invalid Content-Range';aa,bb,tot=map(int,m.groups())
    assert (aa,bb)==(a,b) and tot>n and tot>b and int(res.headers.get('Content-Length','-1'))==n
    assert res.headers.get('Content-Encoding','identity')=='identity'
    if k in lengths:assert lengths[k]==tot
    else:lengths[k]=tot
    data=res.raw.read(n+1)
    assert len(data)==n
  except Exception as e:
   # Never print exception with signed URI/token.
   raise RuntimeError('COG range '+k+' '+str(a)+'-'+str(b)+' failed '+type(e).__name__) from None
  used[k]+=n;ranges[k].append([a,b]);cache[k].append((a,b,data));return data
# Probe only 16KiB for each required COG: TIFF magic + exact HTTP 206 + size.
for k in keys:
 d=safe_read(k,0,16383);assert d[:4] in (b'II*\x00',b'MM\x00*',b'II+\x00',b'MM\x00+')
 print('Range preflight',k,lengths[k],'bytes object; only first16KiB read',flush=True)
# Local loopback relay is an explicit bound, not an alternate source or auth bypass.
# GDAL can only request ranges through this relay; bare/full GETs reject.
class Relay(BaseHTTPRequestHandler):
 protocol_version='HTTP/1.0'
 def log_message(self,*args):pass
 def key(self):
  p=self.path
  if p not in ['/'+x+'.tif' for x in keys]:return None
  return p[1:-4]
 def do_HEAD(self):
  k=self.key()
  if not k:self.send_error(404);return
  self.send_response(200);self.send_header('Content-Length',str(lengths[k]));self.send_header('Accept-Ranges','bytes');self.send_header('Content-Type','image/tiff');self.end_headers()
 def do_GET(self):
  k=self.key()
  if not k:self.send_error(404);return
  m=re.fullmatch(r'bytes=(\d+)-(\d+)',self.headers.get('Range',''))
  if not m:errors.append({'asset':k,'error':'bare/multi-range rejected'});self.send_error(416);return
  a,b=map(int,m.groups());b=min(b,lengths[k]-1)
  try:data=safe_read(k,a,b)
  except Exception as e:errors.append({'asset':k,'error':str(e)[:120]});self.send_error(416);return
  self.send_response(206);self.send_header('Content-Length',str(len(data)));self.send_header('Content-Range',f'bytes {a}-{b}/{lengths[k]}');self.send_header('Accept-Ranges','bytes');self.send_header('Content-Type','image/tiff');self.end_headers()
  self.wfile.write(data)
os.environ['NO_PROXY']='127.0.0.1,localhost'
gdal.UseExceptions()
for name,val in {'GDAL_DISABLE_READDIR_ON_OPEN':'EMPTY_DIR','CPL_VSIL_CURL_ALLOWED_EXTENSIONS':'.tif','CPL_VSIL_CURL_USE_HEAD':'YES','GDAL_HTTP_MULTIRANGE':'SERIAL','GDAL_HTTP_MAX_RETRY':'0','GDAL_HTTP_TIMEOUT':'35','CPL_VSIL_CURL_CHUNK_SIZE':'16384','CPL_VSIL_CURL_CACHE_SIZE':'16777216','VSI_CACHE':'FALSE','GDAL_NUM_THREADS':'1'}.items():gdal.SetConfigOption(name,val)
server=ThreadingHTTPServer(('127.0.0.1',0),Relay);server.daemon_threads=True;worker=threading.Thread(target=server.serve_forever,daemon=True);worker.start()
t=time.monotonic();arr={};details={}
try:
 for k,alias in zip(keys,aliases):
  ds=gdal.OpenEx(f'/vsicurl/http://127.0.0.1:{server.server_port}/{k}.tif',gdal.OF_RASTER|gdal.OF_READONLY)
  assert ds and ds.RasterCount==1
  band=ds.GetRasterBand(1);gt=ds.GetGeoTransform();code=ds.GetSpatialRef().GetAuthorityCode(None)
  expect=ORIG['assets'][alias];z=expect['gsd'];shape=expect['proj:shape'];tft=expect['proj:transform']
  assert code=='32636' and tuple(gt)==(tft[2],tft[0],0.,tft[5],0.,tft[4]) and (ds.RasterYSize,ds.RasterXSize)==tuple(shape)
  assert band.DataType==(gdal.GDT_Byte if k=='SCL' else gdal.GDT_UInt16)
  assert ds.GetMetadataItem('LAYOUT','IMAGE_STRUCTURE')=='COG','not actual COG'
  assert band.GetNoDataValue() in (0,None)
  if k!='SCL':
   assert band.GetScale() in (None,1.,.0001) and band.GetOffset() in (None,0.,-.1)
   sc,of=band.GetScale(),band.GetOffset();assert (sc in (None,1.) and of in (None,0.)) or (sc==.0001 and of==-.1)
  xoff,yoff,w,h=(828,598,584,623) if k=='SCL' else (1656,1196,1168,1246)
  data=band.ReadAsArray(xoff,yoff,w,h)
  assert data.shape==(h,w) and data.dtype==(np.uint8 if k=='SCL' else np.uint16)
  assert not errors
  arr[k]=data
  details[k]={'window_col_row_width_height':[xoff,yoff,w,h],'source_dtype':str(data.dtype),'source_shape':shape,'transform':list(gt),'EPSG':int(code),'COG_layout':True,'block_size':band.GetBlockSize(),'nodata_tag':band.GetNoDataValue(),'scale_tag':band.GetScale(),'offset_tag':band.GetOffset(),'minmax_DN':[int(data.min()),int(data.max())],'array_sha256':hashlib.sha256(data.tobytes()).hexdigest(),'range_payload_bytes':used[k],'range_count':len(ranges[k])}
  print('crop',k,details[k],flush=True);ds=None
finally:
 server.shutdown();server.server_close()
if errors:raise RuntimeError('local range relay rejected requests')
RGB=np.stack((arr['B04'],arr['B03'],arr['B02']),axis=-1);SCL=arr['SCL']
assert np.all(SCL<=11)
SCL10=SCL.repeat(2,axis=0).repeat(2,axis=1);refl=RGB.astype(np.float32)*np.float32(.0001)-np.float32(.1)
# Explicit original scene scale/offset once on raw uint16. DN0 invalid.
finite=np.all(np.isfinite(refl),axis=2);valid_land=np.isin(SCL10,[4,5])&(RGB!=0).all(axis=2)&finite&(refl>=0).all(axis=2)&(refl<=1).all(axis=2)
# Nearest categorical SCL 4/5, no invented masks, no water. Erode one RGB pixel
# for future linear color interpolation, not for claiming extra validity.
good=np.zeros_like(valid_land);good[1:-1,1:-1]=True
for dy in [-1,0,1]:
 for dx in [-1,0,1]:good[1:-1,1:-1]&=valid_land[1+dy:valid_land.shape[0]-1+dy,1+dx:valid_land.shape[1]-1+dx]
with(out/'actual-crop.npz').open('xb') as f:np.savez(f,raw_RGB=RGB,SCL20=SCL,SCL10=SCL10,linear_BOA=refl,valid_land=valid_land,valid_linear_support=good,geotransform10=np.array([716520.,10.,0.,3488080.,0.,-10.]),geotransform20=np.array([716520.,20.,0.,3488080.,0.,-20.]))
rc={'status':'CROP_READ_COMPLETE','original':ORIG['id'],'mirror_item':PC['id'],'original_metadata_sha':hashlib.sha256((D/'item-metadata.json').read_bytes()).hexdigest(),'mirror_metadata_sha':hashlib.sha256((D/'planetarycomputer-metadata.json').read_bytes()).hexdigest(),'license_notice':'Contains modified Copernicus Sentinel data 2025','source_legal':'https://sentinels.copernicus.eu/documents/247904/690755/Sentinel_Data_Legal_Notice','mirror_documentation':'https://planetarycomputer.microsoft.com/docs/concepts/sas/','access_method':'official anonymous SAS; local single-exact-206 range-only bounded relay, no credentials saved, no full objects','assets':details,'upstream_full_sizes':lengths,'exact_upstream_ranges':ranges,'upstream_bytes':used,'total_upstream_bytes':sum(used.values()),'request_budget_bytes':MAX_TOTAL,'range_errors':errors,'crop_npz_sha':hashlib.sha256((out/'actual-crop.npz').read_bytes()).hexdigest(),'RGB10_shape':list(RGB.shape),'SCL20_shape':list(SCL.shape),'SCL20_counts':{str(i):int((SCL==i).sum()) for i in range(12)},'valid_land_pixels':int(valid_land.sum()),'valid_interpolation_support_pixels':int(good.sum()),'total_RGB_pixels':int(valid_land.size),'invalid_DN0_pixels':int((RGB==0).any(axis=2).sum()),'outside_0_1_BOA_pixels':int(((refl<0)|(refl>1)).any(axis=2).sum()),'source_raw_DN_scale':.0001,'source_raw_DN_offset':-.1,'output_reflectance_percentiles_valid_RGB':np.percentile(refl[valid_land],[1,10,50,90,99],axis=0).tolist(),'source_color_not_albedo':True,'historical':False,'elapsed_s':time.monotonic()-t}
with (out/'crop-receipt.json').open('x') as f:json.dump(rc,f,indent=2)
print('COMPLETE',rc['total_upstream_bytes'],rc['valid_land_pixels'],rc['SCL20_counts'],rc['elapsed_s'],flush=True)
