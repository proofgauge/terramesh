import urllib.parse,urllib.request,json,hashlib,pathlib,time
D=pathlib.Path(__file__).resolve().parent
p=[('collections','sentinel-2-c1-l2a'),('bbox','35.28,31.395,35.4,31.505'),('datetime','2019-01-01T00:00:00Z/2025-08-31T23:59:59Z'),('sortby','properties.eo:cloud_cover'),('limit','10')]
url='https://earth-search.aws.element84.com/v1/search?'+urllib.parse.urlencode(p,safe=',/:')
t=time.monotonic();receipt={'official_registry':'https://registry.opendata.aws/sentinel-2-l2a-cogs/','collection':'https://earth-search.aws.element84.com/v1/collections/sentinel-2-c1-l2a','url':url,'method':'GET','auth':None,'metadata_only':True,'max_response_bytes':1048576}
try:
 with urllib.request.urlopen(urllib.request.Request(url,headers={'Accept':'application/geo+json,application/json','User-Agent':'TerrameshMetadataCheck/1.0'}),timeout=20) as r:
  if r.geturl()!=url:raise ValueError('unexpected redirect')
  b=r.read(1048577)
  if len(b)>1048576:raise ValueError('too large metadata')
  receipt.update(http_status=r.status,content_type=r.headers.get('Content-Type'),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
  d=json.loads(b)
  assert d['type']=='FeatureCollection' and len(d['features'])<=10
  (D/'metadata.json').write_bytes(b)
  receipt.update(numberMatched=d.get('numberMatched'),numberReturned=d.get('numberReturned'),features=[{'id':x['id'],'collection':x.get('collection'),'datetime':x['properties'].get('datetime'),'cloud':x['properties'].get('eo:cloud_cover'),'properties_keys':list(x['properties']),'asset_keys':list(x['assets'])} for x in d['features']],status='METADATA_RECEIVED')
except urllib.error.HTTPError as e:
 b=e.read(8193)
 receipt.update(status='HOLD_METADATA_UNAVAILABLE',http_status=e.code,error=f'{type(e).__name__}: {e}',error_body_truncated=len(b)>8192,error_body=b[:8192].decode('utf-8','replace'))
except Exception as e:
 receipt.update(status='HOLD_METADATA_UNAVAILABLE',error=f'{type(e).__name__}: {e}')
finally:
 receipt['elapsed_s']=time.monotonic()-t
 (D/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2),flush=True)
