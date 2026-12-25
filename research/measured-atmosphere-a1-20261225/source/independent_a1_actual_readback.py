import hashlib,struct,pathlib,json,math,time,numpy as np
from PIL import Image
t=time.monotonic();root=pathlib.Path.cwd();q=root/'terramesh-a1-sample-transfer-private-20261225';out=q/'actual';ad=root/'terramesh-measured-scenic-s1-adapter-private-20261225';cp=root/'terramesh-measured-scenic-s1-private-20261225'/'geometry-actual'; ge=root/'terramesh-measured-geodetic-g1-private-20261225'/'actual'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as fp:
  for c in iter(lambda:fp.read(1024*1024),b''):h.update(c)
 return h.hexdigest()
def load(p):return json.loads(p.read_text())
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
e=load(out/'evidence.json');m=load(q/'MANIFEST.json');contract=load(out/'CONTRACT.json')
assert sha(out/'evidence.json')=='e3154876b88b82c4e53660c2396ecd716e8dc97e893165ea93b5419afef37b97'
assert e['status']=='HOLD' and e['art_unjudged'] and e['geometry_art_not_upgraded'] and e['wall_s']<60
assert sha(q/'a1.py')==e['source']==contract['source']==m['script_sha'] and sha(q/'MANIFEST.json')==e['manifest']==contract['manifest']
manifest_count=len(m['source_files']);assert all((root/x['path']).stat().st_size==x['bytes'] and sha(root/x['path'])==x['sha256'] for x in m['source_files'])
assert sha(q/'PLAN.md')==m['plan_sha'] and sha(q/'airlight.json')==m['airlight_sha']==contract['airlight'] and sha(q/'fixture-actual'/'evidence.json')==contract['fixture']
setup=load(ad/'render-preflight'/'setup-receipt.json')['settings']; assert setup==contract['original_settings']
assert contract['exposure']==-4 and contract['samples']==1 and contract['resolution']==[640,360] and contract['no_atmosphere_render']
p0=contract['old_graph'];p1=contract['diagnostic_graph'];assert all(p1['nodes'][k]==v for k,v in p0['nodes'].items())
assert p0['links']==[l for l in p1['links'] if l[0] in p0['nodes'] and l[2] in p0['nodes']]
newnodes=set(p1['nodes'])-set(p0['nodes']);assert newnodes=={'A1 ground','A1 opaque marker','A1 camera distance','A1 radial to RGB','A1 distance'}
newlinks=[x for x in p1['links'] if x not in p0['links']];assert len(newlinks)==5 and all(x[0] in newnodes and x[2] in newnodes for x in newlinks)
geo=np.load(ge/'geometry.npz');V=geo['V_world'];F=geo['F'];Ng=geo['N_glb'];N=np.column_stack([Ng[:,0],-Ng[:,2],Ng[:,1]]).astype(np.float32)
assert digest(N)==setup['source_attribute_sha'] and digest(V.astype(np.float64))==setup['geometry_readback']['positions']
assert sha(ge/'geometry.npz')==setup['geometry'] and sha(ge/'enu-display.glb')==setup['glb']
api=load(cp/'camera-api.json');crec=load(cp/'CAMERA-RECEIPT.json')
assert load(cp/'evidence.json')['status']=='BOTH_CAMERA_GEOMETRY_PASS'
air=load(q/'airlight.json');centers=np.array([r['center_deg'] for r in air['bins']]);airRGB=np.array([r['RGB'] for r in air['bins']]);beta=-math.log(.02)/120000
def parse(path,name,W=640,H=360):
 b=path.read_bytes();assert b[:8]==b'v/1\x01\x02\x00\x00\x00';i=8;a={}
 while b[i]:
  j=b.index(b'\0',i);n=b[i:j].decode();i=j+1;j=b.index(b'\0',i);ty=b[i:j].decode();i=j+1;s=struct.unpack_from('<I',b,i)[0];i+=4;assert n not in a;a[n]=(ty,b[i:i+s]);i+=s
 assert a['Camera']==('string',name.encode()) and a['cycles.S1.samples']==('string',b'1')
 assert a['compression']==('compression',b'\0') and a['lineOrder']==('lineOrder',b'\0')
 assert a['dataWindow'][1]==a['displayWindow'][1]==struct.pack('<4i',0,0,W-1,H-1)
 assert a['pixelAspectRatio'][1]==struct.pack('<f',1.)
 v=a['channels'][1];j=0;names=[]
 while v[j]:
  k=v.index(b'\0',j);n=v[j:k].decode();j=k+1;assert struct.unpack_from('<iB3xii',v,j)==(2,0,1,1);j+=16;names.append(n)
 assert j+1==len(v)
 expect=sorted(['S1.'+q+'.'+c for q in ['A1Distance','A1Ground','Combined','SourceNormal'] for c in 'RGBA']+['S1.Position.'+c for c in 'XYZ']+['S1.Depth.Z','S1.IndexOB.X'])
 assert names==expect==contract['channels']
 i+=1;offs=struct.unpack_from('<'+'Q'*H,b,i);data=np.empty((H,len(names),W),np.float32);blockbytes=8+len(names)*W*4
 assert offs==tuple(i+H*8+y*blockbytes for y in range(H)) and offs[-1]+blockbytes==len(b)
 for y,k in enumerate(offs):
  assert struct.unpack_from('<ii',b,k)==(y,blockbytes-8)
  data[y]=np.frombuffer(b,'<f4',len(names)*W,offset=k+8).reshape(len(names),W)
 ch=lambda n:data[:,names.index('S1.'+n),:]
 st=lambda n,z:np.stack([ch(n+'.'+c) for c in z],axis=-1)
 return {'Index':ch('IndexOB.X'),'Z':ch('Depth.Z'),'Position':st('Position','XYZ'),'ground_aov':st('A1Ground','RGBA'),'radial_aov':st('A1Distance','RGBA'),'source_normal_aov':st('SourceNormal','RGBA'),'rgba':st('Combined','RGBA')}
def blocks(a):
 # Four independent residue classes (not producer reshape axis order).
 return ((a[::2,::2]+a[1::2,::2])+(a[::2,1::2]+a[1::2,1::2]))/4
W,H=640,360;w,h=320,180;L=np.array([.2126,.7152,.0722]);rows={}
for row0 in e['views']:
 n=row0['view'];assert load(out/(n+'-evidence.json'))==row0
 raw=out/(n+'-raw.exr');npz=out/(n+'-transfer.npz');edp=out/(n+'-edges.npz')
 assert sha(raw)==row0['raw_sha'] and sha(npz)==row0['transfer_sha'] and sha(edp)==row0['edge_ids_sha']
 rr=load(out/(n+'-RAW-RECEIPT.json'));tr=load(out/(n+'-TRANSFER-RECEIPT.json'))
 assert rr['raw_sha']==tr['raw_sha']==sha(raw) and tr['npz_sha']==sha(npz) and rr['contract']==sha(out/'CONTRACT.json') and rr['view']==n and rr['samples']==1
 c=next(x for x in crec['cameras'] if x['name']==n);cam=next(x for x in api['cameras'] if x['name']==n);cv=rr['camera']['readback'].copy();assert cv.pop('resolution')==[W,H,100];ca=cam.copy();ca.pop('resolution')
 assert cv==ca and rr['camera']['actual_640_projection']==cam['projection']
 p=parse(raw,n);z=np.load(npz);r=p['rgba'].astype(float);rgb=r[:,:,:3];idx=p['Index'];g=idx==1;sky=idx==0
 assert np.all(g|sky) and np.array_equal(g,z['ground']) and np.all(r[:,:,3]==1) and np.all(np.isfinite(r)) and np.all(r>=0)
 assert all(np.array_equal(p[k],z[k]) for k in p if k!='rgba')
 assert np.all(p['ground_aov'][g]==1) and np.all(p['ground_aov'][sky]==0) and np.all(p['radial_aov'][sky]==0)
 A=p['radial_aov'];assert np.all(A[g,3]==1) and np.array_equal(A[g,0],A[g,1]) and np.array_equal(A[g,1],A[g,2])
 P=p['Position'][g].astype(float);eye=np.array(c['eye']);dir0=P-eye;d=np.linalg.norm(dir0,axis=1);basis=np.array(c['B']);xyz=dir0@basis.T;tol=np.maximum(.05,2e-5*d)
 tx,ty=c['projection_Txy'];yy,xx=np.where(g);px=(xyz[:,0]/xyz[:,2]/tx+1)*W/2;py=(1-xyz[:,1]/xyz[:,2]/ty)*H/2
 center=max(np.max(np.abs(px-xx-.5)),np.max(np.abs(py-yy-.5)));zr=np.abs(p['Z'][g]-xyz[:,2]);dr=np.abs(A[g,0]-d)
 assert center<=.005 and np.all(zr<=tol) and np.all(dr<=tol) and np.all(p['Z'][sky]==np.float32(1e10)) and np.all(p['Position'][sky]==0)
 assert np.all((xyz[:,2]>=c['projection_near'])&(xyz[:,2]<=c['projection_far']))
 # Independent source-face geometry witness. Producer closest-hit/sky queries are receipts; not rerunning its BVH.
 face=z['source_face_ids'];qhit=z['firsthit'];assert np.all((face>=0)&(face<len(F))) and len(face)==len(P)
 E=np.linalg.norm(qhit-P,axis=1);assert np.all(E<=tol) and tr['sky_center_misses']==int(sky.sum())
 abc=V[F[face]].astype(float);na=N[F[face]].astype(float)
 u=abc[:,1]-abc[:,0];v=abc[:,2]-abc[:,0];nn=np.cross(u,v);nn2=np.sum(nn*nn,axis=1);assert np.all(nn2>0)
 def bary(pos):
  w=pos-abc[:,0];b=np.sum(np.cross(w,v)*nn,axis=1)/nn2;cc=np.sum(np.cross(u,w)*nn,axis=1)/nn2
  return np.column_stack([1-b-cc,b,cc])
 wb=bary(qhit);wp=bary(P);hq=np.einsum('ni,nij->nj',wb,abc);pw=np.einsum('ni,nij->nj',wp,abc)
 source_res=np.linalg.norm(hq-qhit,axis=1);assert np.all(source_res<=tol) and np.all(np.linalg.norm(pw-P,axis=1)<=tol)
 gs=np.stack([-np.cross(v-u,nn),np.cross(v,nn),np.cross(nn,u)],axis=1)/nn2[:,None,None]
 # Gradient formula: w1 = dot(cross(w,v),nn)/||nn||², w2 = dot(cross(u,w),nn)/||nn||².
 bw=np.linalg.norm(gs,axis=2)*(E+np.linalg.norm(np.spacing(np.abs(P.astype(np.float32))).astype(float),axis=1)+1e-5)[:,None]
 assert np.all(wp>=-bw)
 definite=np.all(wp>=bw,axis=1)
 normal_source=np.einsum('ni,nij->nj',wp[definite],na[definite]);normal_source/=np.linalg.norm(normal_source,axis=1)[:,None]
 normal_actual=2*p['source_normal_aov'][g][definite,:3].astype(float)-1
 nerr=np.max(np.abs(normal_actual-normal_source),axis=1);nu=np.abs(np.linalg.norm(normal_actual,axis=1)-1)
 gf=nn[definite]/np.linalg.norm(nn[definite],axis=1)[:,None];mincos=np.min(np.einsum('fij,fj->fi',na[definite],gf),axis=1);assert np.all(mincos>0)
 eps=E+np.linalg.norm(np.spacing(np.abs(P.astype(np.float32))).astype(float),axis=1)+1e-5
 grad=np.einsum('fij,fik->fjk',na[definite],gs[definite]);bound=np.minimum(2e-4,2e-6+2*np.linalg.norm(grad,axis=(1,2))*eps[definite]/mincos)
 # A1 did not predeclare additional normal interpolation gate at these new samples; report diagnostic, not recovery claim.
 az=np.remainder(np.degrees(np.arctan2(dir0[:,0],dir0[:,1])),360);assert np.all((az>=62.5)&(az<=117.5))
 av=np.column_stack([np.interp(az,centers,airRGB[:,i]) for i in range(3)])
 T=np.exp(-beta*d);assert np.array_equal(d,z['d_ground']) and np.array_equal(az,z['az_ground']) and np.array_equal(av,z['A_ground']) and np.array_equal(T,z['T_ground'])
 assert np.all(np.diff(T[np.argsort(d)])<=0)
 sample=T[:,None]*rgb[g]+(1-T[:,None])*av
 assert np.all(sample>=np.minimum(rgb[g],av)-1e-12) and np.all(sample<=np.maximum(rgb[g],av)+1e-12)
 assert np.max(np.abs(sample.astype(np.float32)-z['transfer_rgb']))<=1e-6
 Bsample=rgb.copy();Bsample[g]=sample
 assert np.array_equal(Bsample[sky],rgb[sky])
 Ares=blocks(rgb);Bres=blocks(Bsample);Ares32=Ares.astype(np.float32);Bres32=Bres.astype(np.float32)
 assert np.array_equal(Ares32,z['control']) and np.max(np.abs(Bres32-z['candidate']))<=1e-6
 cov=blocks(g.astype(float))*4;cov=cov.astype(np.uint8);assert np.array_equal(cov,z['coverage'])
 depth=np.zeros(g.shape);depth[g]=d;dep=blocks(depth)*4/np.maximum(cov,1);assert np.allclose(dep,z['depth_resolved'],rtol=0,atol=3e-11)
 assert np.array_equal(z['control'][cov==0],z['candidate'][cov==0])
 resolve=np.max(np.abs((Bres-Ares)-blocks(Bsample-rgb)))
 # PNG readback (Pillow independent) and fixed old stable masks, display values from actual PNG.
 def img(k):
  p=out/(n+'-'+k+'.png');assert sha(p)==row0[k+'_png_sha']
  x=Image.open(p);assert x.mode=='RGBA' and x.size==(w,h);x.verify();v=np.array(Image.open(p));assert np.all(v[:,:,3]==255);return v[:,:,:3]
 imA,imB=img('A'),img('B');assert np.array_equal(imA[cov==0],imB[cov==0])
 old=np.load(ad/'render-actual'/(n+'-passes.npz'));sg=old['stable_ground'];ss=old['stable_sky'];assert np.all(cov[sg]==4) and np.all(cov[ss]==0)
 hist=np.bincount(cov.ravel(),minlength=5);met=row0['metrics']
 assert met['coverage_counts']==hist.tolist() and met['stable_ground']==int(sg.sum()) and met['stable_sky']==int(ss.sum())
 def lin(i):
  u=i.astype(float)/255;return np.where(u<=.04045,u/12.92,((u+.055)/1.055)**2.4)@L
 def clips(i):
  return dict(black=float(np.mean(np.all(i[sg]==0,axis=1))),white=float(np.mean(np.all(i[sg]==255,axis=1))),all_black=float(np.mean(np.all(i==0,axis=2))),all_white=float(np.mean(np.all(i==255,axis=2))))
 assert clips(imA)==met['clip_control'] and clips(imB)==met['clip_candidate']
 dl0,dl1=lin(imA),lin(imB);rl0=z['control'].astype(float)@L;rl1=z['candidate'].astype(float)@L
 ranges=[(0,2000),(2000,8000),(8000,20000),(20000,40000),(40000,100000)]
 st=np.repeat(np.repeat(sg,2,axis=0),2,axis=1)[g]
 for (a,b),r0 in zip(ranges,met['distance_bands']):
  m=st&(d>=a)&(d<b);assert int(m.sum())==r0['n']
  med=np.median(T[m]) if np.any(m) else None
  assert med==r0['T_median']
 sgm=sg if n=='high' else sg&(dep<2000)
 def con(x):
  lo,hi=np.quantile(x[sgm],[.1,.9]);return np.log2(hi/lo)
 assert abs(con(dl0)-met['control_display_contrast_stops'])<1e-12 and abs(con(dl1)-met['candidate_display_contrast_stops'])<1e-12
 # Derive independent edge pair set by direct raster adjacency (not producer vectorized order).
 rawedges={'skyline':[],'depth':[]}
 for y in range(h):
  for x in range(w):
   i=y*w+x
   for ny,nx in ((y,x+1),(y+1,x)):
    if ny>=h or nx>=w:continue
    j=ny*w+nx;a,b=cov[y,x],cov[ny,nx]
    if a==4 and b==0:rawedges['skyline'].append((i,j))
    if a==0 and b==4:rawedges['skyline'].append((j,i))
    if a==4 and b==4:
     D0,D1=dep[y,x],dep[ny,nx]
     if abs(D0-D1)>=5000:rawedges['depth'].append((i,j) if D0<D1 else (j,i))
 edge0=np.load(edp);edge_report={}
 for er in met['protected_edge_diagnostics']:
  k=er['kind'];I=edge0[k+'_i'];J=edge0[k+'_j']
  assert sorted(rawedges[k])==sorted(zip(I.tolist(),J.tolist()))
  def econ(x):x=x.ravel();return (x[I]-x[J])/np.maximum(x[J],1e-12)
  a,b,c0,d0=map(econ,[rl0,rl1,dl0,dl1]);sr=np.abs(a)>=.1;sd=np.abs(c0)>=.1;lr=sr&(np.abs(b)<.02);ld=sd&(np.abs(d0)<.02)
  assert [len(I),int(sr.sum()),int(sd.sum()),int(lr.sum()),int(ld.sum())]==[er[z] for z in ['pairs','strong_raw','strong_display','lost_raw','lost_display']]
  far=dep.ravel()[I if k=='skyline' else J]
  for (lo,hi),r0 in zip(ranges,er['bands']):
   m=(far>=lo)&(far<hi);vals=[m,m&sr,m&sd,m&lr,m&ld,m&(np.abs(a)>=.02)&(np.abs(b)<.02)&~sr,m&(a*b<0),m&(c0*d0<0)];assert [int(v.sum()) for v in vals]==[r0[z] for z in ('n','strong_raw','strong_display','lost_raw','lost_display','weak_raw_to_hidden','sign_flip_raw','sign_flip_display')]
  def fails(mask,before,after):
   return [dict(near_pixel=[int(I[i]//w),int(I[i]%w)],far_pixel=[int(J[i]//w),int(J[i]%w)],near_m=float(dep.ravel()[I[i]]),far_m=float(dep.ravel()[J[i]]),before=float(before[i]),after=float(after[i])) for i in np.flatnonzero(mask)]
  edge_report[k]=dict(pairs=len(I),strong_raw=int(sr.sum()),strong_display=int(sd.sum()),lost_raw=int(lr.sum()),lost_display=int(ld.sum()),failed_raw=fails(lr,a,b),failed_display=fails(ld,c0,d0))
 rows[n]=dict(ground=int(g.sum()),sky=int(sky.sum()),coverage=hist.tolist(),stable_ground=int(sg.sum()),stable_sky=int(ss.sum()),center_error_px=float(center),Z_error_m=float(zr.max()),radial_error_m=float(dr.max()),max_saved_firsthit_error_m=float(E.max()),source_face_projected_hit_max_error_m=float(source_res.max()),source_face_projected_raw_max_error_m=float(np.linalg.norm(pw-P,axis=1).max()),source_definite_count=int(definite.sum()),source_normal_max_error=float(nerr.max()),source_normal_gt2e6=int(np.count_nonzero(nerr>2e-6)),source_normal_old_adaptive_fail=int(np.count_nonzero(nerr>bound)),source_normal_old_adaptive_bound_max=float(bound.max()),source_normal_unit_error_max=float(nu.max()),independent_sample_transfer_resolve_error=float(resolve),resolved_B_f32_max_delta=float(np.max(np.abs(Bres32-z['candidate']))),az_minmax=[float(az.min()),float(az.max())],distance_T_bands=met['distance_bands'],display_contrast=[float(con(dl0)),float(con(dl1))],contrast_ratio=float(con(dl1)/con(dl0)),clip=met['clip_candidate'],edges=edge_report,raw_render_s=rr['render_s'])
print(json.dumps(dict(status='HOLD_CONFIRMED',views=rows,source_hashes=manifest_count,producer_wall_s=e['wall_s'],independent_wall_s=time.monotonic()-t,scope='Saved ray/face witness verification; producer full first-hit and sky miss BVH not rerun; no new render; PNG displayed bytes not re-encoded.'),indent=2))
