#!/usr/bin/env python3
"""Narrow fail-closed uncompressed singlepart 32-bit scanline EXR reader.
Original implementation from public file format documentation, not imported library/code.
https://openexr.com/en/latest/OpenEXRFileLayout.html
"""
import struct,pathlib,hashlib,json
import numpy as np
REQUIRED=tuple(sorted(('S1.Combined.R','S1.Combined.G','S1.Combined.B','S1.Combined.A','S1.Depth.Z','S1.Position.X','S1.Position.Y','S1.Position.Z','S1.IndexOB.X')))
def require(x,m):
 if not bool(x):raise ValueError(m)
def cstr(b,p,lim):
 e=b.find(b'\0',p,min(len(b),p+lim+1));require(e>=p,'terminated EXR string')
 return b[p:e].decode('ascii'),e+1
def parse(data,shape=(180,320),expected=REQUIRED):
 require(isinstance(data,bytes) and 8<=len(data)<=64*1024*1024,'bounded exact EXR stream')
 magic,version=struct.unpack_from('<II',data,0);require(magic==20000630 and version&255==2 and (version&~(255|1024))==0,'singlepart plain scanline v2 only')
 at={};p=8
 while True:
  name,p=cstr(data,p,255)
  if not name:break
  kind,p=cstr(data,p,255);require(name not in at and p+4<=len(data),'unique complete header')
  sz=struct.unpack_from('<i',data,p)[0];p+=4
  require(0<=sz<=1<<20 and p+sz<=len(data),'bounded attr');at[name]=(kind,data[p:p+sz]);p+=sz
  require(p<=1<<20,'bounded header')
 def attr(n,k,s=None):
  require(n in at and at[n][0]==k,'expected EXR attr '+n);v=at[n][1];require(s is None or len(v)==s,'attr size');return v
 require(attr('compression','compression',1)==b'\x00','NO_COMPRESSION required')
 require(attr('lineOrder','lineOrder',1) in (b'\x00',b'\x01'),'scanline order')
 h,w=shape;require(1<=h<=2160 and 1<=w<=3840,'bounded resolution')
 for n in ('dataWindow','displayWindow'):
  require(struct.unpack('<4i',attr(n,'box2i',16))==(0,0,w-1,h-1),'uncropped exact window')
 require(struct.unpack('<f',attr('pixelAspectRatio','float',4))[0]==1.,'square pixels')
 ch=attr('channels','chlist');i=0;names=[]
 while True:
  n,i=cstr(ch,i,255)
  if not n:break
  require(i+16<=len(ch),'complete chlist')
  pt,plinear,sx,sy=struct.unpack_from('<iB3xii',ch,i);i+=16
  require(pt==2 and plinear in (0,1) and sx==sy==1,'float32 unsampled channel only');names.append(n)
 require(i==len(ch) and len(set(names))==len(names) and names==sorted(names) and tuple(names)==expected,'exact expected channel schema')
 require(p+8*h<=len(data),'scanline offset table');offsets=struct.unpack_from('<'+'Q'*h,data,p);start=p+8*h;step=w*4*len(names)
 require(len(set(offsets))==h and all(start<=o<=len(data)-8-step for o in offsets),'bounded unique offsets')
 # Exact non-overlap/complete scanline bodies; no hidden/trailing chunks.
 require(sorted(offsets)==list(range(start,start+h*(8+step),8+step)) and len(data)==start+h*(8+step),'contiguous scanline chunks')
 out={n:np.empty((h,w),dtype='<f4') for n in names}
 for y,o in enumerate(offsets):
  yy,size=struct.unpack_from('<ii',data,o);require(yy==y and size==step,'correct scanline y and length')
  for j,n in enumerate(names):out[n][y]=np.frombuffer(data,'<f4',w,o+8+j*w*4)
 return out,dict(version=int(version),channels=names,width=w,height=h,compression='NONE',sha256=hashlib.sha256(data).hexdigest(),bytes=len(data))
def read(path,shape=(180,320)):
 return parse(pathlib.Path(path).read_bytes(),shape)
def fixture(comp=0,wrong_channel=False,reverse=False):
 names=list(REQUIRED)
 if wrong_channel:names[-1]='S1.Wrong.X';names.sort()
 def a(n,k,v):return n.encode()+b'\0'+k.encode()+b'\0'+struct.pack('<i',len(v))+v
 header=struct.pack('<II',20000630,2)
 c=b''.join(n.encode()+b'\0'+struct.pack('<iB3xii',2,0,1,1) for n in names)+b'\0'
 header+=a('channels','chlist',c)+a('compression','compression',bytes([comp]))
 for d in ['dataWindow','displayWindow']:header+=a(d,'box2i',struct.pack('<4i',0,0,1,1))
 header+=a('lineOrder','lineOrder',bytes([int(reverse)]))+a('pixelAspectRatio','float',struct.pack('<f',1.))+a('screenWindowCenter','v2f',struct.pack('<2f',0.,0.))+a('screenWindowWidth','float',struct.pack('<f',1.))+b'\0'
 chunks=[]
 for y in range(2):
  raw=b''.join(struct.pack('<2f',float(100*j+10*y+1),float(100*j+10*y+2)) for j,n in enumerate(names))
  chunks.append(struct.pack('<ii',y,len(raw))+raw)
 p=len(header)+16;l=len(chunks[0])
 return header+struct.pack('<2Q',p+l,p) + chunks[1]+chunks[0] if reverse else header+struct.pack('<2Q',p,p+l)+chunks[0]+chunks[1]
def selftest(path):
 data=fixture();out,meta=parse(data,(2,2));r,_=parse(fixture(reverse=True),(2,2))
 for i,n in enumerate(REQUIRED):
  exp=np.array([[100*i+1,100*i+2],[100*i+11,100*i+12]],np.float32)
  require(np.array_equal(out[n],exp) and np.array_equal(r[n],exp),'independent fixture channel/row exact')
 bad=0
 for z in [fixture(comp=3),fixture(wrong_channel=True),data[:-1],data+b'\x00']:
  try:parse(z,(2,2))
  except ValueError:bad+=1
 require(bad==4,'invalid EXR format must reject')
 with pathlib.Path(path).open('x') as f:json.dump(dict(status='PASS',synthetic_32f_channel_scanline=True,reverse_order=True,invalid_format_controls=bad,fixture_sha=meta['sha256'],actual_blender_exr_not_rendered=True),f,indent=2)
if __name__=='__main__':
 import sys
 require(len(sys.argv)==2,'selftest receipt path');selftest(sys.argv[1])
