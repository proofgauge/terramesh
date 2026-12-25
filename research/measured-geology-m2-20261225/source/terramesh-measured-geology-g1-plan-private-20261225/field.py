#!/usr/bin/env python3
"""Fixed illustrative macro geology RGB proxy. No renderer or geometry mutation."""
import pathlib as P,json,hashlib,math,time,struct,sys
import numpy as np
D=P.Path(__file__).resolve().parent;ROOT=D.parent;G=ROOT/'terramesh-measured-geodetic-g1-private-20261225/actual';S=ROOT/'terramesh-measured-scenic-s1-adapter-private-20261225/render-actual';E=ROOT/'terramesh-measured-s1-exposure-e1-private-20261225';M=ROOT/'terramesh-measured-material-m1-private-20261225/field.npz'
PLAN='94e8a0f960d422c64635d9f882dbd28f9e2b5a9f6a4f00c2842e76ef80a3e2d5'
GEO='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426';GLB='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
PASSES={'high':'dfb5296e5c1d3a1a9a8f5db0c8ce6a4b28e15fd4032a076db999924b531c68a0','low':'a050ceb17703cb7333ca6324d827a6985ec6c1c80239e52b584b4e7f344b2f28'}
A=np.array([.36836448311805725,.3057672083377838,.2208716720342636],np.float32).astype(float)
SOIL=np.array([.36,.29,.20]);CHALK=np.array([.55,.52,.43]);MARL=np.array([.36,.30,.22]);CHERT=np.array([.25,.19,.13])
GRAVEL=.5*SOIL+.5*(.45*CHALK+.55*CHERT);BASE=.45*CHALK+.55*MARL;AGG=.3*CHALK+.7*CHERT
CENTER=np.array([1999.4772898494107,-46.00863911577326]);DIP=np.array([.0370578961179663,-.037057896117966296]);REF=387.1985949336464
STRIKE=np.array([math.sin(math.radians(45)),math.cos(math.radians(45))]);DIPUNIT=np.array([math.sin(math.radians(135)),math.cos(math.radians(135))]);Y=np.array([.2126,.7152,.0722])
def req(x,m):
 if not bool(x):raise ValueError(m)
def sha(p):return hashlib.sha256(P.Path(p).read_bytes()).hexdigest()
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def save(p,x):
 with P.Path(p).open('x') as f:json.dump(x,f,indent=2,allow_nan=False)
def sm(x,a,b):
 req(np.isfinite(x).all() and math.isfinite(a) and math.isfinite(b) and a<b,'finite smoothstep')
 t=np.clip((x-a)/(b-a),0,1);return t*t*(3-2*t)
def band(s,a,b):
 req(b-a>=20.,'finite complexes wider than transition')
 return sm(s,a-10,a+10)*(1-sm(s,b-10,b+10))
def field(xy,H,N):
 xy=np.asarray(xy,dtype=float);H=np.asarray(H,dtype=float);N=np.asarray(N,dtype=float)
 req(xy.ndim==2 and xy.shape[1]==2 and H.shape==(len(xy),) and N.shape==(len(xy),3) and np.isfinite(xy).all() and np.isfinite(H).all() and np.isfinite(N).all(),'finite material sample arrays')
 n=np.linalg.norm(N,axis=1);req(np.all(n>0),'source normal norm');N=N/n[:,None]
 delta=xy-CENTER;rad=np.linalg.norm(delta,axis=1);s=H+delta@DIP
 c=band(s,REF-55,REF-23);rho=np.sqrt((delta@STRIKE/1200.)**2+(delta@DIPUNIT/500.)**2)
 m=band(s,REF,REF+28)*(1-sm(rho,.65,1.))
 theta=np.degrees(np.arccos(np.clip(N[:,2],-1,1)));r=.20+.65*sm(theta,8.,28.)
 k=1-sm(rad,1600.,2000.)
 bed=(1-c[:,None])*((1-m[:,None])*BASE+m[:,None]*MARL)+c[:,None]*AGG
 local=(1-r[:,None])*GRAVEL+r[:,None]*bed;rgb=(1-k[:,None])*A+k[:,None]*local
 weights=np.column_stack((c,m,r,k));req(np.all((weights>=0)&(weights<=1)) and np.isfinite(rgb).all(),'convex material weights')
 req(np.all((rgb>=.12)&(rgb<=.55)) and np.all((rgb@Y>=.15)&(rgb@Y<=.60)),'physical reflectance proxy bounds')
 req(np.array_equal(rgb[rad>=2000],np.broadcast_to(A,(np.count_nonzero(rad>=2000),3))),'outside authored patch exact uniform')
 return dict(rgb=rgb.astype('<f4'),weights=weights.astype('<f4'),strat=s,patch_radius=rad,slope_deg=theta)
def synthetic():
 xs=np.linspace(-10,30,801);ss=sm(xs,0,20);req(ss[0]==0 and ss[-1]==1 and np.all(np.diff(ss)>=0) and sm(np.array([0.,20.]),0,20).tolist()==[0.,1.],'smoothstep endpoints monotonic')
 h=1e-3;lo=float((sm(np.array([h]),0,20)[0]-0)/h);hi=float((1-sm(np.array([20-h]),0,20)[0])/h);req(max(lo,hi)<1e-4,'smoothstep derivative near constant endpoints')
 q=band(np.array([REF-100,REF-55-10,REF-39,REF-23+10,REF+100]),REF-55,REF-23);req(np.array_equal(q,[0.,0.,1.,0.,0.]),'finite nonperiodic layer support')
 xy=np.array([CENTER,CENTER,CENTER+[2000.,0.],CENTER+[3000.,0.]]);H=np.array([REF-39,REF+14,REF,REF]);N=np.array([[0,0,1],[0,0,1],[0,0,1],[0,0,1.]])
 d=field(xy,H,N);req(d['weights'][0,0]==1 and d['weights'][1,1]==1 and np.all(d['weights'][2:,3]==0) and np.array_equal(d['rgb'][2:],np.broadcast_to(A.astype(np.float32),(2,3))),'field finite band/lens and patch endpoints')
 bad=0
 for badH in ([float('nan')],[float('inf')]):
  try:field(np.zeros((1,2)),np.array(badH),np.array([[0,0,1.]]))
  except ValueError:bad+=1
 req(bad==2,'nonfinite test')
 return dict(status='PASS',smoothstep_endpoint_derivatives_numeric=[lo,hi],band_endpoints=q.tolist(),outside_RGB_exact=True,nonfinite_rejected=bad)
def stats(v):
 if not len(v):return dict(n=0)
 a=np.quantile(v,[0,.1,.5,.9,.99,1]);return dict(n=len(v),min=float(a[0]),p10=float(a[1]),median=float(a[2]),p90=float(a[3]),p99=float(a[4]),max=float(a[5]),mean=float(np.mean(v)),p90_p10=float(a[3]-a[1]))
def evaluate(g,name,N):
 src=S/(name+'-passes.npz');req(sha(src)==PASSES[name],'exact actual view raw pass')
 d=np.load(src);m=d['stable_ground']&(d['index']==1);ids=d['stable_face_ids'];p=d['stable_first_hit'];V=g['V_world'];F=g['F'];H=g['raw_H']
 req(len(ids)==m.sum() and np.all((ids>=0)&(ids<len(F))),'actual stable source IDs')
 tri=V[F[ids]].astype(float);a=tri[:,1]-tri[:,0];b=tri[:,2]-tri[:,0];aa=np.sum(a*a,axis=1);bb=np.sum(b*b,axis=1);ab=np.sum(a*b,axis=1);det=aa*bb-ab*ab;req(np.all(det>0),'finite triangles')
 dp=p-tri[:,0];g1=(bb[:,None]*a-ab[:,None]*b)/det[:,None];g2=(aa[:,None]*b-ab[:,None]*a)/det[:,None];w1=np.sum(dp*g1,axis=1);w2=np.sum(dp*g2,axis=1);w=np.column_stack((1-w1-w2,w1,w2))
 pos=np.einsum('fi,fij->fj',w,tri);req(float(np.max(np.linalg.norm(pos-p,axis=1)))<.02 and np.min(w)>-1e-3,'actual projected source membership')
 hp=np.einsum('fi,fi->f',w,H[F[ids]].astype(float));nv=np.einsum('fi,fij->fj',w,N[F[ids]])
 r=field(pos[:,:2],hp,nv);rad=r['patch_radius'];inside=rad<2000.;core=rad<=1600.;luma=r['rgb'].astype(float)@Y;old=float(A@Y);dif=luma-old
 pm=np.full(m.shape,-1,np.int32);pm[m]=np.arange(len(ids));allp=[];corep=[]
 for a,b in [(pm[:,:-1],pm[:,1:]),(pm[:-1,:],pm[1:,:])]:
  ix=(a>=0)&(b>=0);i=a[ix];j=b[ix];allp.append(np.column_stack((i,j)));dx=np.linalg.norm(pos[i,:2]-pos[j,:2],axis=1);ok=core[i]&core[j]&(dx<100);corep.append(np.column_stack((i[ok],j[ok])))
 allp=np.concatenate(allp);corep=np.concatenate(corep);adj=np.abs(luma[allp[:,0]]-luma[allp[:,1]]);ds=np.abs(r['strat'][corep[:,0]]-r['strat'][corep[:,1]])
 patch=stats(luma[inside]);scale=20./float(np.quantile(ds,.99));visible=float(np.mean(np.abs(dif)>=.02));shift=float(np.mean(dif));ap99=float(np.quantile(adj,.99))
 checks=dict(physical_bounds=True,patch_visible=bool(np.mean(inside)>=.5),mean_luma_shift=abs(shift)<=.04,support_abs_delta_luma_ge_002=visible>=.05,patch_contrast=patch['p90_p10']>=.03,adjacent_p99_le_010=ap99<=.10,transition_projected_p99_ge2px=scale>=2.)
 rec=dict(view=name,stable_count=len(ids),patch_count=int(inside.sum()),patch_fraction=float(np.mean(inside)),core=int(core.sum()),outside_exact_uniform=True,mean_luma_shift=shift,abs_delta_luma_ge_002_fraction=visible,Luma_B_all=stats(luma),Luma_B_patch=patch,RGB_B_mean=np.mean(r['rgb'].astype(float),axis=0).tolist(),RGB_B_bounds=[float(r['rgb'].min()),float(r['rgb'].max())],adjacent_pair_count=len(allp),adjacent_abs_luma_delta_p99=ap99,adjacent_abs_luma_delta=stats(adj),core_pairs=len(corep),strat_neighbor_abs_delta=stats(ds),transition_projected_p99_pixels=scale,layer_chert_weight_gt005_fraction=float(np.mean(r['weights'][:,0]>.05)),layer_marl_weight_gt005_fraction=float(np.mean(r['weights'][:,1]>.05)),checks=checks,status='PASS' if all(checks.values()) else 'HOLD')
 return rec,dict(**r,face_ids=ids,position=pos,raw_H_interpolated=hp,luma_B=luma,stable_mask=m)
def actual():
 t=time.monotonic();req(sha(D/'PLAN.md')==PLAN and sha(G/'geometry.npz')==GEO and sha(G/'enu-display.glb')==GLB and sha(E/'evidence.json')=='5ecf19f6268aaf193f0b433f8f0c2f6b2baa59e26b7df8cc8c621be7b64a351b' and sha(M)=='d5e1d8cfdfb0f334e85e29533ac0f81bb2f4eea5d0b3e3b4257fc79b7dcc0bd0','all source hashes')
 req(np.array_equal(np.load(M)['rgb_A_uniform'],A.astype(np.float32)),'exact original A')
 pre=synthetic();save(D/'synthetic.json',pre)
 g=np.load(G/'geometry.npz');V=g['V_world'];F=g['F'];Nglb=g['N_glb'];Pglb=g['V_glb'];H=g['raw_H']
 data=(G/'enu-display.glb').read_bytes();n=struct.unpack_from('<I',data,12)[0];j=json.loads(data[20:20+n]);blob=memoryview(data)[28+n:]
 for info,a in zip(j['bufferViews'],(Pglb,Nglb,F.ravel())):req(blob[info['byteOffset']:info['byteOffset']+info['byteLength']].tobytes()==a.tobytes(),'GLB PFN exact raw')
 req(H.dtype==np.int16 and len(H)==len(V)==430794 and len(F)==850786,'actual signed native H and topology')
 N=np.column_stack((Nglb[:,0],-Nglb[:,2],Nglb[:,1])).astype(float)
 # H is exact source native Int16 field verified in G1 independent receipts. No source/normal modifications.
 vert=field(V[:,:2],H,N);rows=[];arr={}
 for name in ('high','low'):
  rec,values=evaluate(g,name,N);rows.append(rec);arr.update({name+'_'+k:v for k,v in values.items()})
 with (D/'field-proxy.npz').open('xb') as f:np.savez(f,vertex_RGB=vert['rgb'],vertex_weights=vert['weights'],vertex_strat=vert['strat'],vertex_radius=vert['patch_radius'],vertex_slope=vert['slope_deg'],**arr)
 save(D/'RAW-RECEIPT.json',dict(source_geometry=GEO,source_glb=GLB,source_P=digest(Pglb),source_F=digest(F),source_N=digest(Nglb),source_H=digest(H),A_exact=digest(A.astype(np.float32)),source_sha=sha(P.Path(__file__)),plan_sha=PLAN,field_proxy_sha=sha(D/'field-proxy.npz'),test_sha=sha(D/'synthetic.json'),actual_vertices=len(V),actual_faces=len(F),no_render=True,elapsed_s=time.monotonic()-t))
 ev=dict(status='PASS_NUMERICAL_PROXY_ONLY' if all(x['status']=='PASS' for x in rows) else 'HOLD',rows=rows,vertex_RGB_bounds=[float(vert['rgb'].min()),float(vert['rgb'].max())],vertex_patch_count=int(np.count_nonzero(vert['patch_radius']<2000)),vertex_outside_RGB_exact=True,shader_graph_not_tested=True,no_render=True,elapsed_s=time.monotonic()-t)
 save(D/'evidence.json',ev);print(json.dumps(ev));req(ev['status']=='PASS_NUMERICAL_PROXY_ONLY','predeclared material visibility gate HOLD')
if __name__=='__main__':actual()
