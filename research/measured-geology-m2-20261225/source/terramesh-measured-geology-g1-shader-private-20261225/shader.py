#!/usr/bin/env python3
"""Original fixed M2 math as material graph. Separate diagnostics and beauty; no implicit retries."""
import json, math, pathlib as P, sys, time
import bpy,numpy as np
D=P.Path(__file__).resolve().parent;ROOT=D.parent
Q=ROOT/'terramesh-measured-geology-g1-plan-private-20261225'
AD=ROOT/'terramesh-measured-scenic-s1-adapter-private-20261225'
E1=ROOT/'terramesh-measured-s1-exposure-e1-private-20261225'
sys.path.insert(0,str(AD));sys.path.insert(0,str(Q))
import adapter as a
import field as f
from camera_bpy import read_camera
from exr_reader import parse
PLAN='a623d1112e2348a61f86eea788ad8b062b911b6a3e9f256ec5e2ec5208f23d0d'
ADSHA='cc7183da8a57d36bd3c91d15e1700c7626aaaa81a70346f19cba74c73030dba2'
FIELD='e595f93a2865f6ddd747b910bc8c1e63a062b872199b12212b496ec3b077f629'
PROXY='28ab1ec7a67c2d5ebec02574d1f432250d08cdef1dfbcb57e4c7413d11a7633f'
EVID='2d1c798b589301ce92e8d101edf47aaab6394c8558e69e2537ce743fde285e59'
RCP='54dd92bdb572cfbcd042403c138c7a1427198c1961894f3637808b1192512eaa'
PRE='e567deaf9f7205be363f0b3cc79479182a29dd4a1f0c622b30b766e2375229c9'
ORIGNORM='2d70416a17bc7ddc938153abe80d1d529c16f80401ec8afc4ff85a2c27ba5b7b'
E1EV='5ecf19f6268aaf193f0b433f8f0c2f6b2baa59e26b7df8cc8c621be7b64a351b'
PNS={'high':'48bc8730daabb8c23a28658fc46d30bdd05337d0700ee2e0fb7614916f54a29d','low':'3d84f22c0af4dfcdf01b36ef1dcbc4765c4a09f6fed2a3e78001c8f91082285c'}
EXS={'high':'f4e0c058459ebdd66db509979ddda4fdcbff189bdb0a3ff27608ed1805b554ce','low':'4c68eaa55992096cced50f6776624a797ae545346a68863eb3c48df0c58887c4'}
OLD_CHANNELS=a.EXTENDED
CHANNELS=tuple(sorted(OLD_CHANNELS+tuple('S1.'+n+'.'+x for n in ('MaterialRGB','MaterialWeights') for x in 'RGBA')))
req,sha,digest,load,save=a.req,a.sha,a.digest,a.load,a.save
def sources():
 for p,h in [(D/'PLAN.md',PLAN),(AD/'adapter.py',ADSHA),(Q/'PLAN.md',f.PLAN),(Q/'field.py',FIELD),(Q/'field-proxy.npz',PROXY),(Q/'evidence.json',EVID),(Q/'RAW-RECEIPT.json',RCP),(AD/'render-preflight/setup-receipt.json',PRE),(AD/'diagnostic-actual/evidence.json',ORIGNORM),(E1/'evidence.json',E1EV)]:
  req(sha(p)==h,'frozen source: '+p.name)
 for v in ('high','low'):
  req(sha(E1/'fixed'/(v+'.png'))==PNS[v] and sha(AD/'render-actual'/(v+'.exr'))==EXS[v],'exact E1 A')
 req(load(Q/'evidence.json')['status']=='PASS_NUMERICAL_PROXY_ONLY' and load(AD/'diagnostic-actual/evidence.json')['status']=='PASS','frozen oracle + normal proof')
 return load(Q/'RAW-RECEIPT.json')
def value(v):
 if isinstance(v,(str,int,float,bool)):return v
 try:return list(v)
 except TypeError:return repr(v)
def signature(nd,ln,names=None):
 nodes={}
 for n in nd:
  if names is not None and n.name not in names:continue
  nodes[n.name]=dict(type=n.bl_idname,op=getattr(n,'operation',None),blend=getattr(n,'blend_type',None),
   clamp=getattr(n,'use_clamp',None),attribute=getattr(n,'attribute_name',None),attribute_type=getattr(n,'attribute_type',None),aov=getattr(n,'aov_name',None),
   socket=[[x.identifier,value(x.default_value)] for x in n.inputs if hasattr(x,'default_value')])
 links=sorted([l.from_node.name,l.from_socket.identifier,l.to_node.name,l.to_socket.identifier] for l in ln if names is None or (l.from_node.name in names and l.to_node.name in names))
 return dict(nodes=nodes,links=links)
class Graph:
 def __init__(self,mat):
  self.nodes=mat.node_tree.nodes;self.links=mat.node_tree.links;self.names=[]
 def node(self,kind,name):
  n=self.nodes.new(kind);n.name='M2 '+name;n.label=n.name;req(n.name=='M2 '+name,'duplicate graph name');self.names.append(n.name);return n
 def bind(self,s,v):
  if isinstance(v,bpy.types.NodeSocket):self.links.new(v,s)
  else:s.default_value=v
 def m(self,op,name,*args):
  n=self.node('ShaderNodeMath',name);n.operation=op;n.use_clamp=False
  for s,v in zip(n.inputs,args):self.bind(s,v)
  return n.outputs[0]
 def add(self,x,y,n):return self.m('ADD',n,x,y)
 def sub(self,x,y,n):return self.m('SUBTRACT',n,x,y)
 def mul(self,x,y,n):return self.m('MULTIPLY',n,x,y)
 def square(self,x,n):return self.mul(x,x,n)
 def one(self,x,n):return self.sub(1.,x,n)
 def sm(self,x,lo,hi,n):
  t=self.mul(self.sub(x,float(lo),n+' offset'),1./(hi-lo),n+' scale')
  t=self.m('MAXIMUM',n+' lower',t,0.);t=self.m('MINIMUM',n+' upper',t,1.)
  return self.mul(self.square(t,n+' t2'),self.sub(3.,self.mul(t,2.,n+' 2t'),n+' 3minus2t'),n+' smooth')
 def band(self,x,lo,hi,n):
  return self.mul(self.sm(x,lo-10,lo+10,n+' entry'),self.one(self.sm(x,hi-10,hi+10,n+' exit'),n+' exit inverse'),n+' band')
 def dot2(self,x,y,v,n):return self.add(self.mul(x,float(v[0]),n+' x'),self.mul(y,float(v[1]),n+' y'),n+' sum')
 def norm2(self,x,y,n):return self.m('SQRT',n+' sqrt',self.add(self.square(x,n+' x2'),self.square(y,n+' y2'),n+' sum'))
 def mix(self,w,A,B,n):
  z=self.node('ShaderNodeMixRGB',n);z.blend_type='MIX';z.use_clamp=False
  self.bind(z.inputs[0],w)
  for s,v in zip(z.inputs[1:3],(A,B)):self.bind(s,v if isinstance(v,bpy.types.NodeSocket) else (*map(float,v),1.))
  return z.outputs[0]
 def xyz(self,x,n):
  z=self.node('ShaderNodeSeparateXYZ',n);self.bind(z.inputs[0],x);return z.outputs
 def combine(self,v,n):
  z=self.node('ShaderNodeCombineXYZ',n)
  for s,x in zip(z.inputs,v):self.bind(s,x)
  return z.outputs[0]
 def aov(self,name,x):
  z=self.node('ShaderNodeOutputAOV',name+' AOV');z.aov_name=name;self.bind(z.inputs['Color'],x);return z
def raw_h(o,H):
 x=o.data.attributes.get('source_raw_H');req(x is not None and x.domain=='POINT' and x.data_type=='FLOAT' and len(x.data)==len(H),'native H POINT FLOAT')
 v=np.empty(len(H),np.float32);x.data.foreach_get('value',v)
 req(v.tobytes()==np.ascontiguousarray(H,dtype=np.float32).tobytes(),'exact signed native H f32 bytes')
 return digest(v)
def setup():
 receipt=sources();pre=load(AD/'render-preflight/setup-receipt.json');s,o,V,F,N,cams,cs,setting=a.setup()
 req(pre['settings']==setting,'original S1 actual setup bit-identical')
 g=np.load(a.G1/'geometry.npz');H=g['raw_H'];req(H.dtype==np.int16 and len(H)==len(V) and digest(H)==receipt['source_H'],'raw signed native height exact')
 mat=o.data.materials[0];nd=mat.node_tree.nodes;ln=mat.node_tree.links;p=nd.get('Principled BSDF');names=set(n.name for n in nd);before=signature(nd,ln)
 norm=p.inputs['Normal'].links[0].from_node;req(norm.operation=='NORMALIZE' and not p.inputs['Base Color'].is_linked,'fixed original native source normal graph')
 h=o.data.attributes.new(name='source_raw_H',type='FLOAT',domain='POINT');h.data.foreach_set('value',H.astype(np.float32));hs=raw_h(o,H)
 t=Graph(mat);ha=t.node('ShaderNodeAttribute','native signed EGM96 H');ha.attribute_type='GEOMETRY';ha.attribute_name=h.name
 geo=t.node('ShaderNodeNewGeometry','actual world Position')
 xy=t.xyz(geo.outputs['Position'],'ENU XYZ');x=t.sub(xy['X'],float(f.CENTER[0]),'delta E');y=t.sub(xy['Y'],float(f.CENTER[1]),'delta N')
 strat=t.add(ha.outputs['Fac'],t.dot2(x,y,f.DIP,'bed dip'),'strat H coordinate')
 c=t.band(strat,f.REF-55,f.REF-23,'chert')
 u=t.mul(t.dot2(x,y,f.STRIKE,'strike'),1./1200.,'strike normalized')
 v=t.mul(t.dot2(x,y,f.DIPUNIT,'dip'),1./500.,'dip normalized')
 rho=t.norm2(u,v,'tongue radius')
 m=t.mul(t.band(strat,f.REF,f.REF+28,'marl'),t.one(t.sm(rho,.65,1.,'tongue taper'),'tongue inverse'),'marl finite')
 z=t.xyz(norm.outputs['Vector'],'source N components')['Z'];nz=t.m('MINIMUM','N upper',t.m('MAXIMUM','N lower',z,-1.),1.)
 theta=t.mul(t.m('ARCCOSINE','N angle',nz),180./math.pi,'N degrees')
 r=t.add(.20,t.mul(.65,t.sm(theta,8.,28.,'exposure'),'exposure weight span'),'exposure blend')
 radius=t.norm2(x,y,'actual world patch radius');k=t.one(t.sm(radius,1600.,2000.,'world patch taper'),'world patch mask')
 bed=t.mix(c,t.mix(m,f.BASE,f.MARL,'marl bed mixture'),f.AGG,'chert bed mixture')
 local=t.mix(r,f.GRAVEL,bed,'surface rock/soil mixture')
 rgb=t.mix(k,f.A,local,'localized color')
 t.bind(p.inputs['Base Color'],rgb);t.aov('MaterialRGB',rgb);t.aov('MaterialWeights',t.combine((k,c,m),'weights k c m'))
 req(signature(nd,ln,names)==before,'every preexisting material node/socket/link unchanged')
 req(len(p.inputs['Base Color'].links)==1 and p.inputs['Base Color'].links[0].from_socket==rgb,'B only Principled Base Color')
 layer=s.view_layers[0]
 for n in ('MaterialRGB','MaterialWeights'):
  ao=layer.aovs.add();ao.name=n;ao.type='COLOR';req(ao.name==n and ao.type=='COLOR','new exact AOV')
  q=nd.get('M2 '+n+' AOV');req(q.inputs['Color'].is_linked and q.aov_name==n,'AOV graph output')
 req(nd.get('M2 MaterialRGB AOV').inputs['Color'].links[0].from_socket==rgb,'AOV exact same BSDF input socket')
 req(ha.attribute_name=='source_raw_H' and ha.attribute_type=='GEOMETRY' and geo.bl_idname=='ShaderNodeNewGeometry','actual position and H source')
 req(set(n.bl_idname for n in nd if n.name in t.names)<={'ShaderNodeMath','ShaderNodeMixRGB','ShaderNodeAttribute','ShaderNodeNewGeometry','ShaderNodeSeparateXYZ','ShaderNodeCombineXYZ','ShaderNodeOutputAOV'},'no other material dependencies')
 s.view_settings.exposure=-4.;req(s.view_settings.exposure==-4.,'fixed E1 exposure')
 contract=dict(source_settings=setting,graph=signature(nd,ln),old_graph=before,raw_H_sha=hs,source_H_sha=receipt['source_H'],source_H_range=[int(H.min()),int(H.max())],exposure=-4.,field_sha=FIELD,field_proxy_sha=PROXY,plan_sha=PLAN,source_sha=sha(P.Path(__file__)),add_nodes=len(t.names),expected_channels=list(CHANNELS))
 snapshot=lambda: (a.geom(o,V,F,N)==setting['geometry_readback'] and a.attr_snapshot(o,N)==setting['source_attribute_sha'] and raw_h(o,H)==hs and signature(nd,ln)==contract['graph'])
 req(snapshot(),'source geometry, rawH, source N and graph exact')
 return s,o,V,F,N,H,cams,cs,contract,snapshot
def diag_path(c):
 pre=load(AD/'render-preflight/setup-receipt.json');p=AD/'render-preflight'/(c['name']+'-rays.npz')
 req(sha(p)==next(x for x in pre['rays'] if x['name']==c['name'])['sha'],'original immutable ray preflight');return p
def camera(s,ca):
 s.camera=ca;prior=next(x for x in load(a.C/'camera-api.json')['cameras'] if x['name']==ca.name)
 req(read_camera(s,ca)==prior,'exact original camera API at actual render')
def exr_settings(s):
 im=s.render.image_settings;im.file_format='OPEN_EXR_MULTILAYER';im.color_mode='RGBA';im.color_depth='32';im.exr_codec='NONE';im.color_management='FOLLOW_SCENE'
 req(im.file_format=='OPEN_EXR_MULTILAYER' and im.exr_codec=='NONE' and im.color_depth=='32','strict raw EXR')
def bary(V,F,ids,P0):
 tri=V[F[ids]].astype(float);e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0]
 aa=np.sum(e1*e1,axis=1);bb=np.sum(e2*e2,axis=1);ab=np.sum(e1*e2,axis=1);det=aa*bb-ab*ab;req(np.all(det>0),'source triangle nondegenerate')
 g1=(bb[:,None]*e1-ab[:,None]*e2)/det[:,None];g2=(aa[:,None]*e2-ab[:,None]*e1)/det[:,None];G=np.stack((-g1-g2,g1,g2),axis=1)
 dp=P0-tri[:,0];w1=np.sum(dp*g1,axis=1);w2=np.sum(dp*g2,axis=1);w=np.column_stack((1-w1-w2,w1,w2));return tri,G,w
def mx(x):return float(np.max(np.abs(x)))
def oracle(V,F,N,H,fc,P0):
 tri,G,w=bary(V,F,fc,P0);ng=N[F[fc]].astype(float);hg=H[F[fc]].astype(float)
 h=np.einsum('fi,fi->f',w,hg);n=np.einsum('fi,fij->fj',w,ng)
 return f.field(P0[:,:2],h,n),tri,G,w,ng,hg
def bounds(tri,G,ng,hg,eps):
 gH=np.linalg.norm(np.einsum('fi,fij->fj',hg,G),axis=1)
 gN=np.linalg.norm(np.einsum('fij,fik->fjk',ng,G),axis=(1,2))
 gf=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);gf/=np.linalg.norm(gf,axis=1)[:,None]
 mn=np.min(np.einsum('fij,fj->fi',ng,gf),axis=1);req(np.all(mn>0),'positive source hemisphere')
 ds=(gH+np.linalg.norm(f.DIP))*eps;dc=.075*ds;dm=.075*ds+1.5/.35/500.*eps;dk=1.5/400.*eps
 dr=(.65*1.5/20*180/math.pi/math.sin(math.radians(8)))*(2*gN/mn*eps)
 db=mx(f.BASE-f.MARL)*dm+max(mx(f.AGG-f.BASE),mx(f.AGG-f.MARL))*dc
 dl=max(mx(f.BASE-f.GRAVEL),mx(f.MARL-f.GRAVEL),mx(f.AGG-f.GRAVEL))*dr+db
 df=max(mx(f.GRAVEL-f.A),mx(f.BASE-f.A),mx(f.MARL-f.A),mx(f.AGG-f.A))*dk+dl
 return np.minimum(2e-4,5e-6+df),np.minimum(2e-3,5e-6+np.column_stack((dk,dc,dm)))
def old_proxy(V,F,N,H,proxy,view):
 ids=proxy[view+'_face_ids'];p=proxy[view+'_position'];d,*_=oracle(V,F,N,H,ids,p);saved=proxy[view+'_rgb'];err=np.max(np.abs(d['rgb'].astype(float)-saved),axis=1)
 req(np.all(err<=1e-6),'frozen proxy independent position readback')
 return dict(samples=len(ids),bit_exact_count=int(np.count_nonzero(np.all(d['rgb']==saved,axis=1))),component_error_max=float(err.max()))
def analyze(exr,c,V,F,N,H,bvh,diag,out):
 out.mkdir();normal=out/'normal';normal.mkdir()
 req(a.EXTENDED==OLD_CHANNELS or a.EXTENDED==CHANNELS,'old exact channel contract');a.EXTENDED=CHANNELS
 a.source_aov_check(exr,c,V,F,N,bvh,diag,normal)
 d=np.load(normal/'passes.npz');q=np.load(normal/'aov-analysis.npz');p0=d['position'][d['stable_ground']&(d['index']==1)].astype(float);good=q['definite'];fc=q['source_face_ids'][good];p0=p0[good];eps=q['position_uncertainty_m'][good]
 er,tri,G,w,ng,hg=oracle(V,F,N,H,fc,p0)
 req(np.array_equal(w,q['barycentric'][good]),'same old source-normal face/barycentric mapping')
 br,bm=bounds(tri,G,ng,hg,eps);expected=er['rgb'];ew=er['weights'][:,[3,0,1]]
 ch,meta=parse(exr.read_bytes(),(a.H,a.W),CHANNELS)
 mask=d['stable_ground']&(d['index']==1)
 def pass3(name):return np.stack([ch['S1.'+name+'.'+x] for x in 'RGB'],axis=-1)[mask][good]
 rgb=pass3('MaterialRGB');mw=pass3('MaterialWeights')
 re=np.max(np.abs(rgb.astype(float)-expected),axis=1);we=np.abs(mw.astype(float)-ew)
 rad=er['patch_radius'];outmask=rad>=2000.+eps+.005;core=rad<=1600.-eps-.005
 fade=(rad>1600.+eps+.005)&(rad<2000.-eps-.005)&(ew[:,0]>=1e-4)&(ew[:,0]<=1-1e-4)
 boundary=np.abs(rad-2000.)<=eps+.005
 outside_exact=np.all(rgb[outmask]==f.A.astype(np.float32),axis=1)&(mw[outmask,0]==0.)
 proxy=np.load(Q/'field-proxy.npz');prior=old_proxy(V,F,N,H,proxy,c['name']);pm=proxy[c['name']+'_stable_mask']
 req(np.array_equal(pm,mask),'old vs new stable pixel region same')
 oldp=proxy[c['name']+'_position'][good];oldrgb=proxy[c['name']+'_rgb'][good]
 prior['same_pixel_position_delta_m_max']=float(np.max(np.linalg.norm(p0-oldp,axis=1)))
 prior['same_pixel_rgb_delta_max']=mx(rgb.astype(float)-oldrgb)
 checks=dict(finite=bool(np.isfinite(rgb).all() and np.isfinite(mw).all()),physical_RGB=bool(np.all((rgb>=.12)&(rgb<=.55))),weights=bool(np.all((mw>=-5e-6)&(mw<=1+5e-6))),
  RGB_error_bound=bool(np.all(re<=br)),weights_error_bound=bool(np.all(we<=bm)),
  robust_outside=bool(outmask.sum()>=100 and np.all(outside_exact)),robust_core=bool(core.sum()>=1000 and np.all(mw[core,0]==1.)),
  robust_fade=bool(fade.sum()>=25 and np.all((mw[fade,0]>0)&(mw[fade,0]<1))))
 ar=out/'actual-material.npz'
 with ar.open('xb') as fp:np.savez(fp,actual_RGB=rgb,expected_RGB=expected,actual_kcm=mw,expected_kcm=ew,RGB_error=re,weights_error=we,RGB_bound=br,weights_bound=bm,position=p0,source_face_ids=fc,eps=eps,rad=rad,robust_outside=outmask,robust_core=core,robust_fade=fade,boundary=boundary)
 ev=dict(status='PASS' if all(checks.values()) else 'HOLD',view=c['name'],one_sample=True,normal=load(normal/'evidence.json'),definite=int(good.sum()),checks=checks,RGB_error_max=float(re.max()),RGB_error_p95=float(np.quantile(re,.95)),RGB_strict_5e6_count=int(np.count_nonzero(re<=5e-6)),RGB_bound_max=float(br.max()),weight_error_max=we.max(axis=0).tolist(),weight_error_p95=np.quantile(we,.95,axis=0).tolist(),weight_strict_5e6_count=np.count_nonzero(we<=5e-6,axis=0).tolist(),weight_bound_max=bm.max(axis=0).tolist(),robust_outside=int(outmask.sum()),outside_exact_A_k0_count=int(outside_exact.sum()),robust_core=int(core.sum()),robust_fade=int(fade.sum()),uncertain_outer_boundary=int(boundary.sum()),source_proxy_readback=prior,arrays_sha=sha(ar))
 save(out/'evidence.json',ev);req(ev['status']=='PASS','material actual field gate HOLD')
 return ev
def diagnostic():
 t=time.monotonic();out=D/'diagnostic-actual';out.mkdir();s,o,V,F,N,H,cams,cs,contract,snapshot=setup()
 req(f.synthetic()['status']=='PASS' and a.synthetic_bvh(),'unchanged synthetic source field/BVH')
 # Existing exact source normal and original EXR fixture plus schema extension above.
 # No new physical model, no canvas/field render prior to the frozen real diagnostic.
 save(out/'preflight.json',dict(status='PASS',contract=contract,synthetic_field=True,synthetic_BVH=True,planned_spp=1,no_beauty=True))
 bvh=a.bvh_setup(o);rows=[];s.cycles.samples=1
 for ca,c in zip(cams,cs):
  req(snapshot(),'source and graph before diagnostic');camera(s,ca);exr_settings(s)
  exr=out/(ca.name+'.exr');req(not exr.exists(),'fresh raw');s.render.filepath=str(exr);q=time.monotonic()
  bpy.ops.render.render(write_still=True);req(exr.is_file() and exr.stat().st_size>0,'actual raw EXR')
  req(snapshot(),'source and graph after diagnostic')
  save(out/(ca.name+'-RAW-RECEIPT.json'),dict(view=ca.name,raw_exr_sha=sha(exr),setup_sha=sha(out/'preflight.json'),samples=1,wall_s=time.monotonic()-q))
  rows.append(analyze(exr,c,V,F,N,H,bvh,diag_path(c),out/ca.name))
 save(out/'evidence.json',dict(status='PASS_DIAGNOSTIC_ONLY',views=rows,preflight_sha=sha(out/'preflight.json'),elapsed_s=time.monotonic()-t,no_beauty=True,art_unjudged=True))
def beauty():
 t=time.monotonic();base=D/'diagnostic-actual';prior=load(base/'evidence.json');req(prior['status']=='PASS_DIAGNOSTIC_ONLY' and sha(base/'preflight.json')==prior['preflight_sha'],'exact D proof required')
 out=D/'beauty-actual';out.mkdir();s,o,V,F,N,H,cams,cs,contract,snapshot=setup();req(contract==load(base/'preflight.json')['contract'],'same diagnostic source graph and state')
 s.cycles.samples=8;bvh=a.bvh_setup(o);a.EXTENDED=CHANNELS;rows=[]
 for ca,c in zip(cams,cs):
  req(snapshot(),'source/graph before beauty');camera(s,ca);exr_settings(s)
  exr=out/(ca.name+'.exr');png=out/(ca.name+'.png');req(not exr.exists() and not png.exists(),'fresh B raw files');s.render.filepath=str(exr);q=time.monotonic()
  bpy.ops.render.render(write_still=True);req(exr.is_file() and exr.stat().st_size>0,'actual B raw EXR')
  im=s.render.image_settings;im.file_format='PNG';im.color_mode='RGBA';im.color_depth='8';im.color_management='FOLLOW_SCENE';bpy.data.images['Render Result'].save_render(str(png),scene=s);req(png.is_file() and png.stat().st_size>0,'actual B native display')
  req(snapshot(),'source/graph after beauty');raw=dict(view=ca.name,raw_exr_sha=sha(exr),png_sha=sha(png),render_s=time.monotonic()-q)
  save(out/(ca.name+'-RAW-RECEIPT.json'),raw)
  ppath=out/(ca.name+'-passes.npz');r=a.passcheck(exr,c,bvh,diag_path(c),ppath)
  old=np.load(AD/'render-actual'/(ca.name+'-passes.npz'));new=np.load(ppath)
  req(np.array_equal(old['stable_ground'],new['stable_ground']) and np.array_equal(old['stable_sky'],new['stable_sky']),'same immutable stable masks')
  mask=new['stable_ground']&(new['index']==1)
  A=old['combined'][mask,:3].astype(float)@f.Y;B=new['combined'][mask,:3].astype(float)@f.Y
  rr=dict(raw=raw,passes=r,scene_linear_A=f.stats(A),scene_linear_B=f.stats(B),paired_linear_delta=f.stats(B-A),raw_pass_sha=sha(ppath),A_unchanged=sha(E1/'fixed'/(ca.name+'.png'))==PNS[ca.name] and sha(AD/'render-actual'/(ca.name+'.exr'))==EXS[ca.name],no_8spp_AOV_vs_firsthit_claim=True)
  req(rr['A_unchanged'],'exact saved A unaffected')
  rows.append(rr);save(out/(ca.name+'-evidence.json'),rr)
 save(out/'evidence.json',dict(status='TECHNICAL_MATERIAL_RENDER_ONLY',views=rows,elapsed_s=time.monotonic()-t,art_unjudged=True,no_geology_calibration=True))
if __name__=='__main__':
 arg=sys.argv[sys.argv.index('--')+1:];req(len(arg)==1 and arg[0] in ('diagnostic','beauty'),'explicit distinct phase')
 {'diagnostic':diagnostic,'beauty':beauty}[arg[0]]()
