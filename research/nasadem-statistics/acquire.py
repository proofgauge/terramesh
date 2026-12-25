from pathlib import Path
import urllib.request,hashlib,time,json,ssl,os
from urllib.parse import urlsplit
p=Path(__file__).resolve().parent
url='https://opentopography.s3.sdsc.edu/raster/NASADEM/NASADEM_be/NASADEM_HGT_n31e035.tif'
expected=15009726
assert not (p/'source.tif').exists()
start=time.monotonic()
req=urllib.request.Request(url,headers={'User-Agent':'Terrain research read-only raster acquisition'})
with urllib.request.urlopen(req,timeout=20) as r:
 assert r.status==200 and urlsplit(r.geturl()).scheme=='https' and urlsplit(r.geturl()).hostname==urlsplit(url).hostname
 assert int(r.headers['Content-Length'])==expected and r.headers.get('Content-Type','').startswith('image/tiff')
 h=hashlib.sha256();count=0
 with open(p/'source.tif.part','xb') as f:
  while True:
   assert time.monotonic()-start<45
   b=r.read(128*1024)
   if not b:break
   count+=len(b);assert count<=expected and count<20*1024*1024
   h.update(b);f.write(b)
 assert count==expected
 with open(p/'source.tif.part','rb') as f:assert f.read(4) in (b'II*\x00',b'MM\x00*',b'II+\x00',b'MM\x00+')
 os.replace(p/'source.tif.part',p/'source.tif')
 evidence=dict(url=url,doi_original='10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001',doi_distribution='10.5069/G93T9FD9',bytes=count,sha256=h.hexdigest(),headers={k:r.headers.get(k) for k in ['Content-Type','Content-Length','ETag','Last-Modified','Accept-Ranges']},elapsed_s=time.monotonic()-start)
(p/'acquisition.json').write_text(json.dumps(evidence,indent=2));print(json.dumps(evidence,indent=2))
