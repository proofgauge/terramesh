"""Acquire only the user-approved three official 1K CC0 PBR images, no executable/archives."""
from pathlib import Path
from urllib.request import Request,build_opener,HTTPRedirectHandler
from urllib.parse import urlsplit
import hashlib,json,re
from PIL import Image
D=Path(__file__).resolve().parent
meta=D/'files-metadata.json'
assert hashlib.sha256(meta.read_bytes()).hexdigest()=='4466c98de057842c94bad1ae957c21114c453573f7a1da907905c461ddb08baf'
d=json.loads(meta.read_text())
keys=['Diffuse','Rough','nor_gl']
expected={'Diffuse':('dcadac50d405f4cca8ea020fe9ccc84f',5608489),'Rough':('03253f0b57701f934429cf5b14888bd1',1719311),'nor_gl':('f25f9ba54ba35d00a83367b79e03b7ca',5658685)}
def safe(url):
 u=urlsplit(url);return u.scheme=='https' and u.hostname=='dl.polyhaven.org' and not u.username and not u.password and not u.query and not u.fragment and bool(re.fullmatch(r'/file/ph-assets/Textures/png/1k/cliff_side/cliff_side_(diff|rough|nor_gl)_1k\.png',u.path))
class Redirect(HTTPRedirectHandler):
 def redirect_request(self,req,fp,code,msg,headers,newurl):
  if not safe(newurl):raise ValueError('unapproved redirect')
  return super().redirect_request(req,fp,code,msg,headers,newurl)
opener=build_opener(Redirect)
ua='TerrameshCC0VisualResearch/0.1 (https://github.com/proofgauge/terramesh; one CC0 texture comparison)'
out=D/'assets';out.mkdir();receipt={}
assert sum(expected[k][1] for k in keys)<16*1024*1024
for k in keys:
 f=d[k]['1k']['png'];url=f['url'];assert safe(url) and (f['md5'],f['size'])==expected[k]
 name=urlsplit(url).path.split('/')[-1];p=out/name;md=hashlib.md5();sha=hashlib.sha256();n=0
 with opener.open(Request(url,headers={'User-Agent':ua}),timeout=25) as res:
  assert safe(res.geturl());typ=res.headers.get('Content-Type','')
  assert typ.startswith('image/png') or typ.startswith('application/octet-stream'),typ
  with p.open('xb') as b:
   while True:
    v=res.read(65536)
    if not v:break
    n+=len(v);assert n<=f['size'];b.write(v);md.update(v);sha.update(v)
 assert n==f['size'] and md.hexdigest()==f['md5']
 with Image.open(p) as im:
  assert im.format=='PNG' and im.size==(1024,1024);mode=im.mode;im.verify()
 with Image.open(p) as im:im.load();assert im.size==(1024,1024)
 receipt[k]={'url':url,'filename':name,'bytes':n,'md5':md.hexdigest(),'sha256':sha.hexdigest(),'image_size':[1024,1024],'mode':mode,'color_space':'sRGB' if k=='Diffuse' else 'Non-Color'}
 print(k,n,sha.hexdigest(),mode,flush=True)
data={'asset':'cliff_side','official_page':'https://polyhaven.com/a/cliff_side','license':'CC0-1.0','license_evidence':'https://polyhaven.com/license','authors':{'photography':['Dario Barresi','James Ray Cock'],'processing':'Jenelle van Heerden'},'acquired':'2026-12-25','approval_scope':'Yoshi explicitly authorized separate CC0 rock surface mode; not Bible props, not native source geology','physical_width_m':1.8,'native_map_resolution':'1K','api_metadata':'https://api.polyhaven.com/files/cliff_side','metadata_sha256':hashlib.sha256(meta.read_bytes()).hexdigest(),'powered_by':'Poly Haven','files':receipt,'total_bytes':sum(v['bytes'] for v in receipt.values()),'no_AO_displacement_or_metal':True,'scope':'local cache only, no third-party code or full asset package'}
(out/'receipt.json').write_text(json.dumps(data,indent=2)+'\n')
