"""Read exact selected 16-bit RGB PNG for area mean, no image alteration."""
from pathlib import Path
import numpy as np,struct,zlib,hashlib,json
D=Path(__file__).resolve().parent;asset=json.loads((D/'assets/receipt.json').read_text())
def png16(path,components):
 raw=path.read_bytes();assert raw[:8]==b'\x89PNG\r\n\x1a\n'
 w,h,depth,typ,cmp,filtering,interlace=struct.unpack('>IIBBBBB',raw[16:29])
 assert (w,h,depth,typ,cmp,filtering,interlace)==(1024,1024,16,2 if components==3 else 0,0,0,0)
 pos=8;parts=[]
 while pos<len(raw):
  n,kind=struct.unpack('>I4s',raw[pos:pos+8]);assert n<=len(raw)-pos-12
  payload=raw[pos+8:pos+8+n]
  assert zlib.crc32(kind+payload)&0xffffffff==struct.unpack('>I',raw[pos+8+n:pos+12+n])[0]
  if kind==b'IDAT':parts.append(payload)
  pos+=12+n
  if kind==b'IEND':break
 stride=w*components*2;bpp=components*2;size=(stride+1)*h
 dec=zlib.decompressobj();r=dec.decompress(b''.join(parts),size+1);assert len(r)==size and dec.eof and not dec.unconsumed_tail
 rows=np.empty((h,stride),np.uint8)
 prev=bytearray(stride)
 for i in range(h):
  f=r[i*(stride+1)];cur=bytearray(r[i*(stride+1)+1:(i+1)*(stride+1)])
  if f==1:
   a=np.array(cur,dtype=np.uint8)
   a=np.cumsum(a.reshape(-1,bpp),axis=0,dtype=np.uint32).astype(np.uint8).ravel();cur=bytearray(a)
  elif f==2:cur=bytearray((np.frombuffer(cur,np.uint8)+np.frombuffer(prev,np.uint8)).astype(np.uint8))
  elif f in (3,4):
   for j in range(stride):
    a=cur[j-bpp] if j>=bpp else 0;b=prev[j];c=prev[j-bpp] if j>=bpp else 0
    if f==3:pred=(a+b)//2
    else:
     t=a+b-c;pa=abs(t-a);pb=abs(t-b);pc=abs(t-c)
     pred=a if pa<=pb and pa<=pc else b if pb<=pc else c
    cur[j]=(cur[j]+pred)&255
  else:assert f==0
  rows[i]=np.frombuffer(cur,np.uint8);prev=cur
 return np.frombuffer(rows.tobytes(),'>u2').reshape(h,w,components).astype(float)/65535.
p=D/'assets'/asset['files']['Diffuse']['filename'];assert hashlib.sha256(p.read_bytes()).hexdigest()==asset['files']['Diffuse']['sha256'];rgb=png16(p,3)
lin=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
q=D/'assets'/asset['files']['Rough']['filename'];assert hashlib.sha256(q.read_bytes()).hexdigest()==asset['files']['Rough']['sha256'];rough=png16(q,1)
rec={'scope':'exact selected 16-bit PNG decoded then standard sRGB→linear area mean for unresolved physical-width 1.8m map','diffuse_sha':asset['files']['Diffuse']['sha256'],'rough_sha':asset['files']['Rough']['sha256'],'diffuse_linear_rgb_mean':lin.mean(axis=(0,1)).tolist(),'rough_mean':float(rough.mean()),'source_pixels':1024*1024,'physical_width_m':1.8,'no_map_edit':True}
with (D/'source-area-mean.json').open('x') as f:json.dump(rec,f,indent=2)
print(json.dumps(rec))
