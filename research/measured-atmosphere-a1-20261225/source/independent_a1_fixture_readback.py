import hashlib,struct,pathlib,json,math,time,numpy as np
t=time.monotonic()
root=pathlib.Path.cwd(); q=root/'terramesh-a1-sample-transfer-private-20261225'; f=q/'fixture-actual'; e=json.loads((f/'evidence.json').read_text()); r=json.loads((f/'RAW-RECEIPT.json').read_text())
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as fp:
  for c in iter(lambda:fp.read(1024*1024),b''):h.update(c)
 return h.hexdigest()
assert sha(f/'evidence.json')=='f8da4b14bf9e12cb0bcb627f4a2a0a9677fe0c9a672c8aa3730f29090ef754bf'
assert sha(f/'fixture.exr')==e['raw_sha']==r['raw_sha']=='96b2fea6f811cfedd9b64198a5650746c1ff5f6f3dbf4996492a89453b301091'
assert sha(q/'a1.py')==e['source']==r['source']=='4307b6122cbb8751a9cc45f78107fd0a6ba0b837526c7ca93014e4102e2b8370'
assert sha(q/'MANIFEST.json')==e['manifest']==r['manifest']=='b97ff378dcd5bc6466c8fc9d537de27458d2d63085e7046b0e3d88eb31105b44'
m=json.loads((q/'MANIFEST.json').read_text())
assert sha(q/'PLAN.md')==m['plan_sha'] and sha(q/'airlight.json')==m['airlight_sha']
assert all((root/x['path']).stat().st_size==x['bytes'] and sha(root/x['path'])==x['sha256'] for x in m['source_files'])
assert r['rendered_fixture_only'] is True and r['actual_terrain'] is e['actual_terrain'] is False
b=(f/'fixture.exr').read_bytes()
assert b[:8]==b'v/1\x01\x02\x00\x00\x00'
i=8;a={}
while b[i]:
 j=b.index(b'\0',i);n=b[i:j].decode();i=j+1;j=b.index(b'\0',i);ty=b[i:j].decode();i=j+1;s=struct.unpack_from('<I',b,i)[0];i+=4;assert n not in a;a[n]=(ty,b[i:i+s]);i+=s
assert a['Camera']==('string',b'A1fixture') and a['cycles.S1.samples']==('string',b'1')
assert a['compression']==('compression',b'\0') and a['lineOrder']==('lineOrder',b'\0')
assert a['dataWindow'][1]==a['displayWindow'][1]==struct.pack('<4i',0,0,31,31)
assert a['pixelAspectRatio'][1]==struct.pack('<f',1.)
v=a['channels'][1];j=0;names=[]
while v[j]:
 k=v.index(b'\0',j);n=v[j:k].decode();j=k+1
 assert struct.unpack_from('<iB3xii',v,j)==(2,0,1,1);j+=16
 names.append(n)
assert j+1==len(v)
expect=sorted(['S1.'+q+'.'+c for q in ['A1Distance','A1Ground','Combined','SourceNormal'] for c in 'RGBA']+['S1.Position.'+c for c in 'XYZ']+['S1.Depth.Z','S1.IndexOB.X'])
assert names==expect
i+=1;offs=struct.unpack_from('<32Q',b,i);data=np.empty((32,len(names),32),np.float32);blockbytes=8+len(names)*32*4
assert offs==tuple(i+32*8+y*blockbytes for y in range(32)) and offs[-1]+blockbytes==len(b)
for y,k in enumerate(offs):
 assert struct.unpack_from('<ii',b,k)==(y,blockbytes-8)
 data[y]=np.frombuffer(b,'<f4',len(names)*32,offset=k+8).reshape(len(names),32)
ch=lambda n:data[:,names.index('S1.'+n),:]
stack=lambda n,z:np.stack([ch(n+'.'+c) for c in z],axis=-1)
idx=ch('IndexOB.X');g=idx==1;sk=idx==0;assert np.all(g|sk)
rgb=stack('Combined','RGBA');P=stack('Position','XYZ');N=stack('SourceNormal','RGBA');A=stack('A1Distance','RGBA');G=stack('A1Ground','RGBA');Z=ch('Depth.Z')
# Explicit 60-degree frustum, z=-5 plane and oriented triangle tests, no BVH or producer reader.
yy,xx=np.indices((32,32));txy=math.tan(math.pi/6);qxy=np.stack([(2*(xx+.5)/32-1)*5*txy,(1-2*(yy+.5)/32)*5*txy],axis=-1)
abc=np.array([[-6.,-6.],[6.,-6.],[-.75,6.]])
orients=[]
for aa,bb in zip(abc,np.roll(abc,-1,axis=0)):
 ab=bb-aa;q0=qxy-aa;orients.append(ab[0]*q0[...,1]-ab[1]*q0[...,0])
sides=np.stack(orients,axis=-1);hit=np.all(sides>=0,axis=-1)
assert np.array_equal(hit,g) and g.sum()==906 and sk.sum()==118
assert np.all(G[g]==1) and np.all(G[sk]==0) and np.all(A[sk]==0)
assert np.all(A[g,3]==1) and np.array_equal(A[g,0],A[g,1]) and np.array_equal(A[g,1],A[g,2])
assert np.all(rgb[g]==np.array([.25,.5,.75,1.],np.float32)) and np.all(rgb[sk]==np.array([.75,.25,.125,1.],np.float32))
assert np.all(N[g]==np.array([.5,.5,1.,1.],np.float32)) and np.all(N[sk]==0)
assert np.all(Z[g]==5) and np.all(Z[sk]==np.float32(1e10)) and np.all(P[g,2]==-5)
pos=P[g].astype(float);d=np.sqrt(np.sum(pos*pos,axis=1));rad=np.max(np.abs(A[g,0]-d))
cx=(pos[:,0]/5/txy+1)*16;cy=(1-pos[:,1]/5/txy)*16
ctr=max(np.max(np.abs(cx-(xx[g]+.5))),np.max(np.abs(cy-(yy[g]+.5))))
assert ctr<=.005 and rad<=.05
analytic_xy=np.max(np.abs(pos[:,:2]-qxy[g]));analytic_rad=np.max(np.abs(A[g,0]-np.sqrt(np.sum(qxy[g]*qxy[g],axis=-1)+25)))
cov=g.reshape(16,2,16,2).sum(axis=(1,3));hist=np.bincount(cov.ravel(),minlength=5)
assert np.count_nonzero((cov>0)&(cov<4))==10
# Independent nearest signed edge distance among all rays; no exact boundary contact.
margin=np.min(np.abs(sides)/np.linalg.norm(np.roll(abc,-1,axis=0)-abc,axis=1))
print(json.dumps(dict(status='PASS_SAVED_FIXTURE_ONLY',channels=len(names),fixture_dimensions=[32,32],manifest_files=len(m['source_files']),all_ray_classification_matches=int((hit==g).sum()),ground=int(g.sum()),sky=int(sk.sum()),coverage_histogram=hist.tolist(),minimum_analytic_edge_margin_m=float(margin),ground_center_error_px=float(ctr),ground_XY_error_analytic_m=float(analytic_xy),radial_vs_written_position_max_m=float(rad),radial_vs_analytic_center_max_m=float(analytic_rad),z_error_m=0,ground_sky_RGB_and_AOV_exact=True,source_normal_fixture_exact=True,sky_position_unique_values=np.unique(P[sk]).tolist(),producer_metadata_wall_s=e['wall_s'],independent_readback_s=time.monotonic()-t,terrain=False),indent=2))
