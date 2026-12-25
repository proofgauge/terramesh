#!/usr/bin/env python3
"""Separate source-normal shader representation; original native S1 HOLD remains. No actual until approved."""
import os,sys,time,math,json,hashlib,pathlib as P
import bpy,numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree
D=P.Path(__file__).resolve().parent;ROOT=D.parent;G1=ROOT/'terramesh-measured-geodetic-g1-private-20261225/actual';OLD=ROOT/'terramesh-measured-scenic-s1-private-20261225';C=OLD/'geometry-actual';COUPON=ROOT/'terramesh-source-normal-adapter-private-20261225'
sys.path.insert(0,str(OLD))
from camera_bpy import config_scene,make_camera,read_camera
from exr_reader import parse, REQUIRED
EXTENDED=tuple(sorted(REQUIRED+tuple('S1.SourceNormal.'+x for x in 'RGBA')))
NATIVE_HOLD='f3cbd6fe5ebd4e813fba95ab8e4a04ab256ebf98715a0ca859bd8e10d8377999'
HEMI='e6f7f334738603bf642121a7e6911a21b4a09132576f3c939216ee563ecd0f4f'
FIXTURE='8c4a95f5058a49a3d318a8d117d432ada0cfa2bf19725c0bd1652aec865914d8'
OLD_RENDER='7b9c7653e031eb8f731d56db9cd900dcf058bbea13b3be11f63633006311bc46'
GEO='adb07cac90efeded104f77c41af388e7e534f641b6bdc5fa1b58b9d733747426';GLB='a9aecccf85bcb002278c7b8865033bcfe8a274a5a9de0020a4a2c9b5b75e08b0'
CERT='603930bcc9fbe862f14f6c62ffd59a66bc579bb18c44c8247b3fdc7db6f2086d';CAMREC='9e474f4f669d60289b63adf528c988f074c21b4f0eef31a4ea5280210374ce15'
API='5092e6f9014f85bb49d4dddbc7a9d4a8520eefaed11c7d44439de50d0897c839';CAM_SRC='0214d77b0eb6cc94c703c41f12b640de6526c02bc40644bac6ed6b34bd9e2a89'
EXR_SRC='b335fec2c1fa57b0d6607be07ddf4b3d02ccf36cad4dce641a419b731898e8f5';EXR_PREF='205b91b5844a663083714c35b17b703873c4912a69ed64bac936ea0324cea28a'
M1='d5e1d8cfdfb0f334e85e29533ac0f81bb2f4eea5d0b3e3b4257fc79b7dcc0bd0';RGB=np.array([.36836448311805725,.3057672083377838,.2208716720342636],np.float32)
W,H=320,180
def req(x,m):
 if not bool(x):raise RuntimeError(m)
def sha(p):return hashlib.sha256(P.Path(p).read_bytes()).hexdigest()
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def save(p,v):
 with P.Path(p).open('x') as f:json.dump(v,f,indent=2,allow_nan=False)
def load(p):return json.loads(P.Path(p).read_text())
def geom(o,V,F,N):
 m=o.data;req(len(m.vertices)==len(V),'actual GLB vertex count')
 a=np.empty(3*len(V),np.float32);m.vertices.foreach_get('co',a);a=a.reshape(-1,3)
 x=np.array(o.matrix_world,float);v=a.astype(float)@x[:3,:3].T+x[:3,3]
 m.calc_loop_triangles();req(len(m.loop_triangles)==len(F) and len(m.polygons)==len(F),'triangulated source')
 fa=np.empty(3*len(F),np.int32);m.loop_triangles.foreach_get('vertices',fa);fa=fa.reshape(-1,3)
 canon=lambda a: np.take_along_axis(a,(np.argmin(a,axis=1)[:,None]+np.arange(3)[None,:])%3,axis=1)
 req(np.array_equal(x,np.eye(4)) and np.array_equal(v,V) and np.array_equal(canon(fa),canon(F)),'actual source world identity, positions and oriented faces')
 i=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',i)
 cn=np.empty(3*len(m.corner_normals),np.float32);m.corner_normals.foreach_get('vector',cn);cn=cn.reshape(-1,3).astype(float)@np.linalg.inv(x[:3,:3]);cn/=np.linalg.norm(cn,axis=1)[:,None]
 source=N[i].astype(float);source/=np.linalg.norm(source,axis=1)[:,None];nerr=float(np.max(np.abs(cn-source)))
 prior=load(OLD/'normal-import-diagnostic.json');req(abs(nerr-prior['component_error']['max'])<1e-7 and nerr>2e-6,'old native corner HOLD faithfully reproduced')
 return dict(positions=digest(v),faces=digest(fa),world_normals=digest(cn),native_imported_corner_error_max=nerr,native_imported_normal_gate='HOLD; unchanged and not the shader input')
def attr_snapshot(o,N):
 a=o.data.attributes.get('source_normal_world');req(a is not None and a.domain=='POINT' and a.data_type=='FLOAT_VECTOR' and len(a.data)==len(N),'source world POINT vector')
 v=np.empty(N.size,np.float32);a.data.foreach_get('vector',v);req(v.tobytes()==np.ascontiguousarray(N,dtype=np.float32).tobytes(),'exact source world normal attribute bytes')
 return digest(v)
def setup():
 req(bpy.app.version==(4,3,2),'fixed Blender')
 for p,h in [(G1/'geometry.npz',GEO),(G1/'enu-display.glb',GLB),(C/'evidence.json',CERT),(C/'CAMERA-RECEIPT.json',CAMREC),(C/'camera-api.json',API),(OLD/'camera_bpy.py',CAM_SRC),(OLD/'exr_reader.py',EXR_SRC),(OLD/'exr-schema-preflight.json',EXR_PREF),(OLD/'normal-import-diagnostic.json',NATIVE_HOLD),(OLD/'s1_render.py',OLD_RENDER),(COUPON/'source-face-evidence.json',HEMI),(COUPON/'fixture-actual/evidence.json',FIXTURE),(ROOT/'terramesh-measured-material-m1-private-20261225/field.npz',M1)]:req(sha(p)==h,'source receipt '+p.name)
 req(load(C/'evidence.json')['status']=='BOTH_CAMERA_GEOMETRY_PASS' and load(OLD/'exr-schema-preflight.json')['status']=='PASS','camera and schema preflight')
 req(load(COUPON/'source-face-evidence.json')['status']=='PASS' and load(COUPON/'fixture-actual/evidence.json')['status']=='PASS','actual source hemisphere and shader normal fixture')
 g=np.load(G1/'geometry.npz');V=g['V_world'];F=g['F'];ng=g['N_glb'];N=np.column_stack((ng[:,0],-ng[:,2],ng[:,1])).astype(np.float32)
 ref=np.load(ROOT/'terramesh-measured-material-m1-private-20261225/field.npz');req(np.array_equal(ref['rgb_A_uniform'],RGB),'M1 same exact linear uniform')
 bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene;bpy.ops.import_scene.gltf(filepath=str(G1/'enu-display.glb'))
 objs=[o for o in s.objects if o.type=='MESH'];req(len(objs)==1 and len(s.objects)==1,'one G1 mesh')
 o=objs[0];o.pass_index=1;snap=geom(o,V,F,N)
 mat=bpy.data.materials.new('S1 fixed M1 linear uniform');mat.use_nodes=True;p=mat.node_tree.nodes.get('Principled BSDF')
 p.inputs['Base Color'].default_value=(*map(float,RGB),1.);p.inputs['Roughness'].default_value=.9;p.inputs['Metallic'].default_value=0.;p.inputs['Transmission Weight'].default_value=0.;p.inputs['Emission Strength'].default_value=0.
 o.data.materials.clear();o.data.materials.append(mat)
 a=o.data.attributes.new(name='source_normal_world',type='FLOAT_VECTOR',domain='POINT');a.data.foreach_set('vector',N.ravel())
 attr_sha=attr_snapshot(o,N)
 nd=mat.node_tree.nodes;ln=mat.node_tree.links;source=nd.new('ShaderNodeAttribute');source.attribute_type='GEOMETRY';source.attribute_name=a.name
 norm=nd.new('ShaderNodeVectorMath');norm.operation='NORMALIZE';ln.new(source.outputs['Vector'],norm.inputs[0]);ln.new(norm.outputs['Vector'],p.inputs['Normal'])
 scale=nd.new('ShaderNodeVectorMath');scale.operation='SCALE';scale.inputs['Scale'].default_value=.5;ln.new(norm.outputs['Vector'],scale.inputs[0]);bias=nd.new('ShaderNodeVectorMath');bias.operation='ADD';bias.inputs[1].default_value=(.5,.5,.5);ln.new(scale.outputs['Vector'],bias.inputs[0])
 aov=nd.new('ShaderNodeOutputAOV');aov.aov_name='SourceNormal';ln.new(bias.outputs['Vector'],aov.inputs['Color'])
 req(p.inputs['Normal'].is_linked and p.inputs['Normal'].links[0].from_node==norm and mat.node_tree.nodes.get('Material Output').inputs['Surface'].links[0].from_node==p,'physical BSDF surface and same normalized source input')
 req(np.array_equal(np.array(p.inputs['Base Color'].default_value[:3],np.float32),RGB),'M1 material exact')
 s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=8;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225;s.cycles.use_animated_seed=False;s.cycles.pixel_filter_type='BOX';s.cycles.filter_width=1.
 s.render.threads_mode='FIXED';s.render.threads=2;config_scene(s);s.render.use_motion_blur=False;s.render.use_compositing=False;s.render.use_sequencer=False;s.use_nodes=False;s.render.film_transparent=False;s.render.dither_intensity=0.
 s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-2.;s.view_settings.gamma=1.;s.display_settings.display_device='sRGB'
 layer=s.view_layers[0];layer.name='S1';layer.use_pass_z=True;layer.use_pass_position=True;layer.use_pass_object_index=True
 ao=layer.aovs.add();ao.name='SourceNormal';ao.type='COLOR';req(ao.name=='SourceNormal' and ao.type=='COLOR','same shader AOV output')
 s.world=bpy.data.worlds.new('S1 one Nishita');s.world.use_nodes=True;nodes=s.world.node_tree.nodes;nodes.clear();sky=nodes.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_size=math.radians(.53);sky.sun_intensity=1.;sky.altitude=583.;sky.air_density=sky.dust_density=sky.ozone_density=1.
 cr=load(C/'CAMERA-RECEIPT.json');sun=np.array(cr['solar']['common_ENU']);sky.sun_elevation=math.asin(sun[2]);sky.sun_rotation=math.atan2(sun[0],sun[1])%(2*math.pi)
 se,sr=float(sky.sun_elevation),float(sky.sun_rotation);rec=np.array([math.sin(sr)*math.cos(se),math.cos(sr)*math.cos(se),math.sin(se)]);req(np.dot(rec,sun)>1-1e-9,'source common ENU sun direction')
 bg=nodes.new('ShaderNodeBackground');bg.inputs['Strength'].default_value=1.;out=nodes.new('ShaderNodeOutputWorld');s.world.node_tree.links.new(sky.outputs['Color'],bg.inputs['Color']);s.world.node_tree.links.new(bg.outputs['Background'],out.inputs['Surface']);req(len(s.world.node_tree.nodes)==3 and len(s.world.node_tree.links)==2 and not any(x.type=='LIGHT' for x in s.objects),'single world sky no extra sun')
 actual=load(C/'camera-api.json');it=load(C/'intended.json');cams=[]
 for i in it['cameras']:
  ca=make_camera(s,i);cams.append(ca)
  rr=read_camera(s,ca);prior=next(x for x in actual['cameras'] if x['name']==i['name']);req(rr==prior,'actual camera API reimport exact')
 im=s.render.image_settings;im.file_format='OPEN_EXR_MULTILAYER';im.color_mode='RGBA';im.color_depth='32';im.exr_codec='NONE';im.color_management='FOLLOW_SCENE'
 req(im.file_format=='OPEN_EXR_MULTILAYER' and im.exr_codec=='NONE' and im.color_depth=='32','exact EXR writer settings')
 settings=dict(camera_receipt=CAMREC,geometry=GEO,glb=GLB,geometry_readback=snap,source_attribute_sha=attr_sha,source_attribute_exact=True,old_native_gate_HOLD=True,shader_normal_contract='source world POINT F32 -> NORMALIZE -> Principled.Normal; same encoded AOV separate; internal BSDF correction unverified',linear_RGB=RGB.tolist(),rough=float(p.inputs['Roughness'].default_value),metal=float(p.inputs['Metallic'].default_value),sun_readback=rec.tolist(),sun_rotation=sr,sun_elevation=se,sun_size=float(sky.sun_size),altitude=float(sky.altitude),sun_intensity=float(sky.sun_intensity),air=float(sky.air_density),dust=float(sky.dust_density),ozone=float(sky.ozone_density),samples=s.cycles.samples,adaptive=s.cycles.use_adaptive_sampling,denoise=s.cycles.use_denoising,seed=s.cycles.seed,filter=s.cycles.pixel_filter_type,filter_width=s.cycles.filter_width,exposure=s.view_settings.exposure,gamma=s.view_settings.gamma,look=s.view_settings.look,view=s.view_settings.view_transform,display=s.display_settings.display_device,threads=s.render.threads,world_volume=False,lights=0,render_source_sha=sha(P.Path(__file__)),plan_sha=sha(D/'PLAN.md'))
 req(settings['filter']=='BOX' and settings['filter_width']==1. and geom(o,V,F,N)==snap and attr_snapshot(o,N)==attr_sha,'source geometry, native corners, shader attr and render settings')
 return s,o,V,F,N,cams,cr['cameras'],settings
def bvh_setup(o):
 deps=bpy.context.evaluated_depsgraph_get();b=BVHTree.FromObject(o,deps);m=np.array(o.matrix_world,float);iv=np.linalg.inv(m);return b,m,iv
def cast(bvh,eye,dirs):
 b,m,iv=bvh;origin=iv[:3,:3]@eye+iv[:3,3];dr=dirs@iv[:3,:3].T;dr/=np.linalg.norm(dr,axis=1)[:,None]
 loc=np.full((len(dirs),3),np.nan,np.float64);ids=np.full(len(dirs),-1,np.int32)
 for i,d in enumerate(dr):
  hit,normal,idx,dis=b.ray_cast(tuple(origin),tuple(d),100000.)
  if hit is not None:loc[i]=hit;ids[i]=idx
 ok=ids>=0;loc[ok]=loc[ok]@m[:3,:3].T+m[:3,3];rad=np.linalg.norm(loc-eye,axis=1)
 return loc,ids,rad
def rays(c,x,y):
 B=np.array(c['B']);tx,ty=c['projection_Txy'];d=np.column_stack(((2*x/W-1)*tx,(1-2*y/H)*ty,np.ones_like(x)))
 d=d@np.linalg.inv(B).T;return d/np.linalg.norm(d,axis=1)[:,None]
def erode(a):
 h,w=a.shape;r=np.zeros_like(a);r[1:-1,1:-1]=a[1:-1,1:-1]
 for i in range(3):
  for j in range(3):r[1:-1,1:-1]&=a[i:i+h-2,j:j+w-2]
 return r
def diag_rays(bvh,c,path):
 yy,xx=np.indices((H,W),dtype=float);eye=np.array(c['eye']);positions=[];ids=[];rad=[]
 for dx,dy in [(.5,.5),(.1,.1),(.9,.1),(.1,.9),(.9,.9)]:
  d=rays(c,xx.ravel()+dx,yy.ravel()+dy);p,i,z=cast(bvh,eye,d);positions.append(p.reshape(H,W,3));ids.append(i.reshape(H,W));rad.append(z.reshape(H,W))
 p=np.array(positions);i=np.array(ids);r=np.array(rad);ag=np.all(i>=0,axis=0);sk=np.all(i<0,axis=0)
 spread=np.max(np.where(np.isfinite(r),r,-np.inf),axis=0)-np.min(np.where(np.isfinite(r),r,np.inf),axis=0)
 stable=erode(ag&(spread<=np.maximum(2.,.01*np.nan_to_num(r[0],nan=0.))));sks=erode(sk)
 with path.open('xb') as f:np.savez(f,positions=p,face_ids=i,radial_m=r,stable_ground=stable,stable_sky=sks)
 return dict(name=c['name'],center_ground=int((i[0]>=0).sum()),center_sky=int((i[0]<0).sum()),stable_ground=int(stable.sum()),stable_sky=int(sks.sum()),transition=int(H*W-stable.sum()-sks.sum()),sha=sha(path))
def synthetic_bvh():
 b=BVHTree.FromPolygons([(10,-4,-4),(10,4,-4),(10,0,4)],[(0,1,2)],all_triangles=True);m=np.eye(4);c=(b,m,m)
 d=np.array([[1.,0.,0.],[1.,.1,.1],[1.,2.,0.]]);d/=np.linalg.norm(d,axis=1)[:,None]
 p,i,r=cast(c,np.zeros(3),d);req(i.tolist()==[0,0,-1] and np.max(np.abs(p[:2]-[[10,0,0],[10,1,1]]))<1e-5 and abs(r[1]-math.sqrt(102))<1e-5 and r[1]>10.,'known plane center/offaxis forward/radial and miss')
 return True
def preflight(out):
 t=time.monotonic();out.mkdir();s,o,V,F,N,cam,cs,settings=setup();req(synthetic_bvh(),'synthetic BVH')
 bvh=bvh_setup(o);rows=[diag_rays(bvh,c,out/(c['name']+'-rays.npz')) for c in cs]
 req(rows[0]['stable_ground']>0 and rows[1]['stable_ground']>0 and rows[1]['stable_sky']>0,'fixed low must contain sky and ground')
 save(out/'setup-receipt.json',dict(status='PASS',settings=settings,rays=rows,synthetic_BVH=True,elapsed_s=time.monotonic()-t,no_render=True))
def stats(a):
 return dict(n=int(a.size),p10=float(np.quantile(a,.1)),p50=float(np.quantile(a,.5)),p90=float(np.quantile(a,.9))) if a.size else dict(n=0)
def passcheck(path,c,bvh,diag,out):
 ch,meta=parse(path.read_bytes(),(H,W),EXTENDED);comb=np.stack([ch['S1.Combined.'+x] for x in 'RGBA'],axis=-1)
 pos=np.stack([ch['S1.Position.'+x] for x in 'XYZ'],axis=-1);z=ch['S1.Depth.Z'];idx=ch['S1.IndexOB.X']
 req(np.isfinite(comb).all() and np.all(comb[:,:,:3]>=0),'linear beauty finite nonnegative')
 ds=np.load(diag);sg=ds['stable_ground'];ss=ds['stable_sky'];g=idx==1.;sky=idx==0.;req(np.all(g|sky) and np.all(g[sg]) and np.all(sky[ss]),'actual stable ray object ID agreement')
 eligible=sg&g;yy,xx=np.where(eligible);P0=pos[eligible].astype(float);eye=np.array(c['eye']);B=np.array(c['B']);cam=(P0-eye)@B.T;rad=np.linalg.norm(P0-eye,axis=1)
 req(np.isfinite(P0).all() and np.all(cam[:,2]>0),'actual position finite ahead')
 tx,ty=c['projection_Txy'];px=(cam[:,0]/cam[:,2]/tx+1)*W/2;py=(1-cam[:,1]/cam[:,2]/ty)*H/2
 projerr=np.maximum.reduce((xx-px,px-xx-1,yy-py,py-yy-1,np.zeros_like(px)));req(float(projerr.max())<=.005,'Position projected originating pixel box')
 tol=np.maximum(.05,2e-5*rad);zerr=np.abs(z[eligible]-cam[:,2]);req(np.all(np.isfinite(zerr)) and np.all(zerr<=tol),'actual Depth forward vs world Position')
 q,ids,dd=cast(bvh,eye,(P0-eye)/rad[:,None]);err=np.linalg.norm(q-P0,axis=1);req(np.all(ids>=0) and np.all(np.isfinite(err)) and np.all(err<=tol),'actual Position first hit')
 y=comb[:,:,:3]@np.array([.2126,.7152,.0722]);bins=[0,2000,8000,20000,40000,np.inf];rows=[]
 for a,b in zip(bins[:-1],bins[1:]):
  m=(rad>=a)&(rad<b);rows.append(dict(range_m=[a,None if not math.isfinite(b) else b],distance=stats(rad[m]),linear_luma=stats(y[eligible][m])))
 with out.open('xb') as f:np.savez(f,combined=comb,position=pos,Z=z,index=idx,stable_ground=sg,stable_sky=ss,source_normal_aov=np.stack([ch['S1.SourceNormal.'+x] for x in 'RGBA'],axis=-1),stable_face_ids=ids,stable_first_hit=q)
 return dict(exr=meta,ground=int(g.sum()),sky=int(sky.sum()),stable_ground=int(eligible.sum()),stable_sky=int(ss.sum()),transition=int(H*W-sg.sum()-ss.sum()),projection_error_px_max=float(projerr.max()),forward_Z_error_m_max=float(zerr.max()),first_hit_error_m_max=float(err.max()),sky_Z_finite=int(np.isfinite(z[sky]).sum()),sky_Z_minmax=[float(np.min(z[sky])),float(np.max(z[sky]))] if np.any(sky) and np.isfinite(z[sky]).all() else None,linear_luma=stats(y),distance_bins=rows)
def source_aov_check(path,c,V,F,N,bvh,diag,out):
 metrics=passcheck(path,c,bvh,diag,out/'passes.npz')
 d=np.load(out/'passes.npz');eligible=d['stable_ground']&(d['index']==1.);P0=d['position'][eligible].astype(float);ix=d['stable_face_ids'];q=d['stable_first_hit']
 req(len(ix)==len(P0) and np.all(ix>=0),'same first hit actual source face ids')
 tri=V[F[ix]].astype(float);nn=N[F[ix]].astype(float);e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0]
 d11=np.sum(e1*e1,axis=1);d22=np.sum(e2*e2,axis=1);d12=np.sum(e1*e2,axis=1);det=d11*d22-d12*d12;req(np.all(det>0),'actual source triangle gradient')
 g1=(d22[:,None]*e1-d12[:,None]*e2)/det[:,None];g2=(d11[:,None]*e2-d12[:,None]*e1)/det[:,None];G=np.stack((-g1-g2,g1,g2),axis=1)
 dr=P0-tri[:,0];w1=np.sum(dr*g1,axis=1);w2=np.sum(dr*g2,axis=1);w=np.column_stack((1-w1-w2,w1,w2))
 projected=np.einsum('fi,fij->fj',w,tri);res=np.linalg.norm(P0-projected,axis=1)
 ulp=np.linalg.norm(np.spacing(np.abs(P0.astype(np.float32))).astype(float),axis=1)
 eps=np.linalg.norm(P0-q,axis=1)+ulp+1e-5;bw=np.linalg.norm(G,axis=2)*eps[:,None]
 req(np.all(res<=eps) and np.all(w>=-bw),'actual barycentric position uncertainty coverage')
 good=np.all(w>=bw,axis=1);count=int(good.sum());req(count>=1000 and count/len(good)>=.99,'predeclared definite source face coverage')
 raw=np.einsum('fi,fij->fj',w[good],nn[good]);nr=np.linalg.norm(raw,axis=1);req(np.all(nr>0),'source normal interpolation nonzero');expected=raw/nr[:,None]
 gf=np.cross(e1[good],e2[good]);gf/=np.linalg.norm(gf,axis=1)[:,None];mindot=np.min(np.einsum('fij,fj->fi',nn[good],gf),axis=1);req(np.all(mindot>0),'actual source hemisphere')
 grad=np.einsum('fij,fik->fjk',nn[good],G[good]);lip=np.linalg.norm(grad,axis=(1,2));bound=np.minimum(2e-4,2e-6+2*lip*eps[good]/mindot)
 value=2*d['source_normal_aov'][eligible][good,:3].astype(float)-1;req(np.isfinite(value).all(),'finite source normal AOV')
 error=np.max(np.abs(value-expected),axis=1);unit=np.abs(np.linalg.norm(value,axis=1)-1);ang=np.degrees(np.arctan2(np.linalg.norm(np.cross(value,expected),axis=1),np.sum(value*expected,axis=1)))
 ev=dict(status='PASS' if np.all(error<=bound) and np.all(unit<=2e-6) else 'HOLD',stable_ground=len(good),definite_source_face=count,near_edge_excluded=len(good)-count,coverage=count/len(good),component_error_max=float(error.max()),component_error_p95=float(np.quantile(error,.95)),angular_error_deg_max=float(ang.max()),unit_error_max=float(unit.max()),position_uncertainty_m_max=float(eps.max()),allowed_bound_max=float(bound.max()),bound_fail_count=int(np.count_nonzero(error>bound)),strict_2e_6_component_count=int(np.count_nonzero(error<=2e-6)),strict_2e_6_component_fraction=float(np.mean(error<=2e-6)),physical_BSDF_internal_normal_not_claimed=True,position_checks=metrics)
 with (out/'aov-analysis.npz').open('xb') as f:np.savez(f,source_face_ids=ix,definite=good,barycentric=w,expected_normal=expected,actual_normal=value,error=error,bound=bound,position_uncertainty_m=eps)
 save(out/'evidence.json',ev);req(ev['status']=='PASS','single sample source input AOV strict normal gate')
def diagnostic(out):
 t=time.monotonic();out.mkdir();pre=load(D/'render-preflight/setup-receipt.json');req(pre['status']=='PASS','adapter preflight')
 s,o,V,F,N,cams,cs,settings=setup();req(settings==pre['settings'],'actual AOV setup equals approved preflight');cam,c=cams[1],cs[1];s.camera=cam;s.cycles.samples=1
 prior=next(x for x in load(C/'camera-api.json')['cameras'] if x['name']=='low');req(read_camera(s,cam)==prior,'fixed low camera')
 exr=out/'low-source-aov.exr';s.render.filepath=str(exr);bpy.ops.render.render(write_still=True);req(exr.is_file() and exr.stat().st_size>0,'actual raw 1spp diagnostic')
 req(geom(o,V,F,N)==settings['geometry_readback'] and attr_snapshot(o,N)==settings['source_attribute_sha'],'actual source unchanged')
 save(out/'RAW-RECEIPT.json',dict(source_geometry=GEO,source_glb=GLB,raw_exr_sha=sha(exr),settings=settings,samples=1,elapsed_s=time.monotonic()-t,not_beauty=True))
 diag=D/'render-preflight/low-rays.npz';req(sha(diag)==next(x for x in pre['rays'] if x['name']=='low')['sha'],'actual fixed low preflight ray receipt');source_aov_check(exr,c,V,F,N,bvh_setup(o),diag,out)
def render(out):
 t=time.monotonic();out.mkdir();pre=load(D/'render-preflight/setup-receipt.json');req(pre['status']=='PASS' and load(D/'diagnostic-actual/evidence.json')['status']=='PASS','independent 1spp AOV diagnostic required')
 s,o,V,F,N,cams,cs,settings=setup();req(settings==pre['settings'],'actual render setup exact preflight')
 rows=[]
 for cam,c in zip(cams,cs):
  req(geom(o,V,F,N)==settings['geometry_readback'] and attr_snapshot(o,N)==settings['source_attribute_sha'],'actual geometry and attr unchanged');s.camera=cam
  prior=next(x for x in load(C/'camera-api.json')['cameras'] if x['name']==cam.name);req(read_camera(s,cam)==prior,'same actual camera at render')
  im=s.render.image_settings;im.file_format='OPEN_EXR_MULTILAYER';im.color_mode='RGBA';im.color_depth='32';im.exr_codec='NONE';im.color_management='FOLLOW_SCENE'
  exr=out/(cam.name+'.exr');png=out/(cam.name+'.png');req(not exr.exists() and not png.exists(),'fresh raw paths');s.render.filepath=str(exr)
  q=time.monotonic();bpy.ops.render.render(write_still=True);req(exr.is_file() and exr.stat().st_size>0,'actual raw linear EXR')
  im.file_format='PNG';im.color_mode='RGBA';im.color_depth='8';im.color_management='FOLLOW_SCENE';bpy.data.images['Render Result'].save_render(str(png),scene=s);req(png.is_file() and png.stat().st_size>0,'same render display PNG')
  rec=dict(name=cam.name,raw_exr_sha=sha(exr),display_png_sha=sha(png),render_s=time.monotonic()-q,source_geometry_exact=geom(o,V,F,N)==settings['geometry_readback'] and attr_snapshot(o,N)==settings['source_attribute_sha'])
  req(rec['source_geometry_exact'],'after render geometry unchanged');save(out/(cam.name+'-RAW-RECEIPT.json'),rec);rows.append(rec)
 save(out/'RAW-RECEIPT.json',dict(rows=rows,settings=settings,elapsed_s=time.monotonic()-t))
 bvh=bvh_setup(o);checks=[]
 for c in cs:
  d=D/'render-preflight'/(c['name']+'-rays.npz');req(sha(d)==next(x for x in pre['rays'] if x['name']==c['name'])['sha'],'diagnostic ray raw receipt')
  r=passcheck(out/(c['name']+'.exr'),c,bvh,d,out/(c['name']+'-passes.npz'));checks.append(r);save(out/(c['name']+'-pass-check.json'),r)
 save(out/'render-evidence.json',dict(status='TECHNICAL_RENDER_PASS',raw=rows,checks=checks,elapsed_s=time.monotonic()-t,art_unjudged=True))
if __name__=='__main__':
 arg=sys.argv[sys.argv.index('--')+1:];req(len(arg)==1 and arg[0] in ('preflight','diagnostic','render'),'fixed mode')
 {'preflight':preflight,'diagnostic':diagnostic,'render':render}[arg[0]](D/{'preflight':'render-preflight','diagnostic':'diagnostic-actual','render':'render-actual'}[arg[0]])
