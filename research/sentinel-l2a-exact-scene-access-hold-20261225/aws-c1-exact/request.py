import urllib.parse,urllib.request,json,hashlib,pathlib,sys,time
D=pathlib.Path(__file__).resolve().parent
p=[('collections','sentinel-2-c1-l2a'),('bbox','35.28,31.395,35.4,31.505'),('datetime','2025-08-07T08:16:20Z/2025-08-07T08:16:23Z'),('limit','5')]
url='https://earth-search.aws.element84.com/v1/search?'+urllib.parse.urlencode(p,safe=',/:')
t=time.monotonic();receipt={'official_registry':'https://registry.opendata.aws/sentinel-2-l2a-cogs/','collection':'https://earth-search.aws.element84.com/v1/collections/sentinel-2-c1-l2a','url':url,'method':'GET','auth':None,'metadata_only':True,'max_response_bytes':1048576}
try:
 with urllib.request.urlopen(urllib.request.Request(url,headers={'Accept':'application/geo+json,application/json','User-Agent':'TerrameshMetadataCheck/1.0'}),timeout=15) as r:
  if r.geturl()!=url:raise ValueError('unexpected redirect')
  b=r.read(1048577)
  if len(b)>1048576:raise ValueError('too large metadata')
  receipt.update(http_status=r.status,content_type=r.headers.get('Content-Type'),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
  d=json.loads(b)
  assert d['type']=='FeatureCollection'
  (D/'metadata.json').write_bytes(b)
  receipt.update(numberMatched=d.get('numberMatched'),numberReturned=d.get('numberReturned'),features=[{'id':x['id'],'collection':x.get('collection'),'properties':x['properties']} for x in d['features']],status='METADATA_RECEIVED')
except Exception as e:
 receipt.update(status='HOLD_METADATA_UNAVAILABLE',error=f'{type(e).__name__}: {e}')
finally:
 receipt['elapsed_s']=time.monotonic()-t
 (D/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2),flush=True)
