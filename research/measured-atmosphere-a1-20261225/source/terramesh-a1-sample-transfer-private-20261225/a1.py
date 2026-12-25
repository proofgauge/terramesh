#!/usr/bin/env python3
"""A1 frozen source: synthetic renderer sample binding, then same-sample scene-linear path transfer.
No scene geometry edits, no new material inputs (diagnostic AOV only), never modifies source files.
"""
import bpy,numpy as np,math,pathlib as P,hashlib,json,sys,time,struct,zlib
from mathutils.bvhtree import BVHTree
D=P.Path(__file__).resolve().parent;ROOT=D.parent;AD=ROOT/'terramesh-measured-scenic-s1-adapter-private-20261225'
sys.path.insert(0,str(AD));import adapter as a
from camera_bpy import read_camera
from exr_reader import parse
C=a.C
W,H=640,360;OUTW,OUTH=320,180;BETA=-math.log(.02)/120000.;L=np.array([.2126,.7152,.0722]);AIR_SHA='d7f2dae0a721dfb0411183c038180c578710771bb4e720cc8f09fe659c827e24'
EXTRA=tuple('S1.'+key+'.'+d for key in ('A1Ground','A1Distance') for d in 'RGBA');CH=tuple(sorted(a.EXTENDED+EXTRA))
def req(x,m):
 if not bool(x):raise RuntimeError(m)
def sha(p):return hashlib.sha256(P.Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(P.Path(p).read_text())
def save(p,x):
 with P.Path(p).open('x') as f:json.dump(x,f,indent=2,allow_nan=False)
def dig(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def budget(t,cap):
 req(time.monotonic()-t<cap,'internal budget exceeded; immutable partial output')
def args():
 req(bpy.app.version==(4,3,2),'fixed Blender 4.3.2')
 q=sys.argv[sys.argv.index('--')+1:]
 req(len(q)==3 and q[0] in ('fixture','actual'),'mode manifest_sha source_sha')
 req(sha(D/'MANIFEST.json')==q[1] and sha(P.Path(__file__))==q[2],'fixed exact approval hashes')
 m=load(D/'MANIFEST.json');req(m['script_sha']==q[2] and m['airlight_sha']==AIR_SHA and sha(D/'airlight.json')==AIR_SHA,'fixed manifest')
 req(sha(D/'PLAN.md')==m['plan_sha'],'fixed plan')
 for r in m['source_files']:
  p=ROOT/r['path'];req(p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],'source bytes '+p.name)
 return q[0],m
def add_layer(s,name):
 x=s.view_layers[0].aovs.add();x.name=name;x.type='COLOR';req(x.name==name and x.type=='COLOR','fixed AOV layer '+name)
def add_diag(s,mat,include_source_normal=False):
 nd=mat.node_tree.nodes;ln=mat.node_tree.links
 def new(ty,n):
  p=nd.new(ty);p.name='A1 '+n;req(p.name=='A1 '+n,'unique A1 graph name');return p
 g=new('ShaderNodeOutputAOV','ground');g.aov_name='A1Ground';one=new('ShaderNodeRGB','opaque marker');one.outputs[0].default_value=(1.,1.,1.,1.);ln.new(one.outputs[0],g.inputs['Color']);add_layer(s,'A1Ground')
 ca=new('ShaderNodeCameraData','camera distance');z=new('ShaderNodeCombineXYZ','radial to RGB')
 for x in z.inputs:ln.new(ca.outputs['View Distance'],x)
 d=new('ShaderNodeOutputAOV','distance');d.aov_name='A1Distance';ln.new(z.outputs[0],d.inputs['Color']);add_layer(s,'A1Distance')
 if include_source_normal:
  v=new('ShaderNodeOutputAOV','fixture source normal');v.aov_name='SourceNormal';n=new('ShaderNodeRGB','fixture normal color');n.outputs[0].default_value=(.5,.5,1.,1.);ln.new(n.outputs[0],v.inputs['Color']);add_layer(s,'SourceNormal')
 return ['A1 ground','A1 opaque marker','A1 camera distance','A1 radial to RGB','A1 distance']+(['A1 fixture source normal','A1 fixture normal color'] if include_source_normal else [])
def graphsig(mat,names=None):
 nd=mat.node_tree.nodes;ln=mat.node_tree.links
 def val(v):
  if isinstance(v,(str,int,float,bool)):return v
  try:return list(v)
  except TypeError:return repr(v)
 rows={}
 for n in nd:
  if names is not None and n.name not in names:continue
  rows[n.name]=dict(type=n.bl_idname,op=getattr(n,'operation',None),aov=getattr(n,'aov_name',None),attribute=getattr(n,'attribute_name',None),attribute_type=getattr(n,'attribute_type',None),inputs=[[x.identifier,val(x.default_value)] for x in n.inputs if hasattr(x,'default_value')])
 links=sorted([l.from_node.name,l.from_socket.identifier,l.to_node.name,l.to_socket.identifier] for l in ln if names is None or (l.from_node.name in names and l.to_node.name in names))
 return dict(nodes=rows,links=links)
def exr_settings(s,path):
 im=s.render.image_settings;im.file_format='OPEN_EXR_MULTILAYER';im.color_mode='RGBA';im.color_depth='32';im.exr_codec='NONE';im.color_management='FOLLOW_SCENE';s.render.filepath=str(path)
 req(im.file_format=='OPEN_EXR_MULTILAYER' and im.color_depth=='32' and im.exr_codec=='NONE','strict output format')
def exr(path,h,w,camera_name):
 raw=path.read_bytes();ch,meta=parse(raw,(h,w),CH)
 off=8;attr={}
 while raw[off]!=0:
  z=raw.index(b'\0',off);n=raw[off:z].decode('ascii');off=z+1;z=raw.index(b'\0',off);off=z+1;size=struct.unpack_from('<I',raw,off)[0];off+=4;attr[n]=raw[off:off+size];off+=size
 req(attr.get('Camera')==camera_name.encode() and attr.get('cycles.S1.samples')==b'1','EXR actual camera/sample metadata')
 stack=lambda k,c:np.stack([ch['S1.'+k+'.'+v] for v in c],axis=-1)
 return dict(rgb=stack('Combined','RGBA'),pos=stack('Position','XYZ'),Z=ch['S1.Depth.Z'],idx=ch['S1.IndexOB.X'],N=stack('SourceNormal','RGBA'),occ=stack('A1Ground','RGBA'),dist=stack('A1Distance','RGBA')),meta
def bindcheck(p,eye,B,tx,ty,w,h):
 # Validate every actual primary sample, not stable-mask data alone.
 rgb,pos,Z,idx,occ,dd=[p[x] for x in ('rgb','pos','Z','idx','occ','dist')]
 g=idx==1.;sk=idx==0.;req(np.all(g|sk),'all exact ground/sky IDs')
 req(np.isfinite(rgb).all() and np.all(rgb[...,:3]>=0) and np.all(rgb[...,3]==1.),'opaque raw scene radiance')
 req(np.all(occ[g]==1.) and np.all(occ[sk]==0.),'sample ground AOV exactly agrees IndexOB, no matte mixing')
 req(np.all(dd[g,3]==1.) and np.all(dd[sk]==0.) and np.array_equal(dd[g,0],dd[g,1]) and np.array_equal(dd[g,0],dd[g,2]),'same sample distance AOV coverage')
 P0=pos[g].astype(float);cam=(P0-eye)@B.T;d=np.linalg.norm(P0-eye,axis=1);tol=np.maximum(.05,2e-5*d)
 req(np.isfinite(P0).all() and np.all(cam[:,2]>0),'valid forward ground samples')
 yy,xx=np.where(g);px=(cam[:,0]/cam[:,2]/tx+1)*w/2;py=(1-cam[:,1]/cam[:,2]/ty)*h/2
 # Existing single-sample raw captures position at pixel centers; require this for independent complete sky ray proof.
 ctr=np.maximum(np.abs(px-(xx+.5)),np.abs(py-(yy+.5)));req(np.all(ctr<=.005),'all single-sample positions map to pixels center within .005px')
 zd=np.abs(Z[g]-cam[:,2]);de=np.abs(dd[g,0]-d)
 req(np.all(zd<=tol) and np.all(de<=tol) and np.all(Z[sk]==1e10),'radial AOV, forward Z identity and sky sentinel')
 return g,sk,P0,d,cam[:,2],dict(ground=int(g.sum()),sky=int(sk.sum()),center_error_px=float(ctr.max()),Z_error_m=float(zd.max()),radial_error_m=float(de.max()))
def fixture(m):
 t=time.monotonic();out=D/'fixture-actual';out.mkdir();bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene
 s.render.engine='CYCLES';s.cycles.device='CPU';s.cycles.samples=1;s.cycles.use_adaptive_sampling=False;s.cycles.use_denoising=False;s.cycles.seed=20261225;s.cycles.use_animated_seed=False;s.cycles.pixel_filter_type='BOX';s.cycles.filter_width=1.;s.render.threads_mode='FIXED';s.render.threads=1
 s.render.resolution_x=32;s.render.resolution_y=32;s.render.resolution_percentage=100;s.render.pixel_aspect_x=s.render.pixel_aspect_y=1.;s.render.use_border=False;s.render.film_transparent=False;s.render.use_compositing=False;s.render.use_sequencer=False;s.use_nodes=False;s.render.dither_intensity=0.
 layer=s.view_layers[0];layer.name='S1';layer.use_pass_z=True;layer.use_pass_position=True;layer.use_pass_object_index=True
 camdat=bpy.data.cameras.new('A1fixture');cam=bpy.data.objects.new('A1fixture',camdat);s.collection.objects.link(cam);s.camera=cam;camdat.type='PERSP';camdat.sensor_fit='HORIZONTAL';camdat.lens_unit='FOV';camdat.angle=math.radians(60.);camdat.clip_start=1.;camdat.clip_end=100000.;camdat.dof.use_dof=False
 # Triangle covering half the projected square, with a deliberate diagonal slant through many 2x2 blocks. z=-5 camera looks along -Z.
 mesh=bpy.data.meshes.new('synthetic emissive triangle');mesh.from_pydata([(-6.,-6.,-5.),(6.,-6.,-5.),(-.75,6.,-5.)],[],[(0,1,2)]);mesh.update()
 o=bpy.data.objects.new('synthetic emissive triangle',mesh);s.collection.objects.link(o);o.pass_index=1
 mat=bpy.data.materials.new('synthetic pure emission');mat.use_nodes=True;nd=mat.node_tree.nodes;nd.clear();ln=mat.node_tree.links;en=nd.new('ShaderNodeEmission');G=np.array([.25,.5,.75],np.float32);en.inputs['Color'].default_value=(*G,1.);en.inputs['Strength'].default_value=1.;mo=nd.new('ShaderNodeOutputMaterial');ln.new(en.outputs['Emission'],mo.inputs['Surface']);mesh.materials.append(mat);add_diag(s,mat,True)
 s.world=bpy.data.worlds.new('synthetic constant sky');s.world.use_nodes=True;bg=s.world.node_tree.nodes.get('Background');SK=np.array([.75,.25,.125],np.float32);bg.inputs['Color'].default_value=(*SK,1.);bg.inputs['Strength'].default_value=1.
 bpy.context.view_layer.update();deps=bpy.context.evaluated_depsgraph_get();proj=np.array(cam.calc_matrix_camera(deps,x=32,y=32,scale_x=1.,scale_y=1.),float);tx,ty=1/proj[0,0],1/proj[1,1];B=np.diag([1.,1.,-1.])
 path=out/'fixture.exr';exr_settings(s,path);bpy.ops.render.render(write_still=True);req(path.is_file(),'raw fixture')
 save(out/'RAW-RECEIPT.json',dict(raw_sha=sha(path),source=sha(P.Path(__file__)),manifest=sha(D/'MANIFEST.json'),rendered_fixture_only=True,actual_terrain=False))
 p,meta=exr(path,32,32,'A1fixture');g,sk,P0,d,z,stats=bindcheck(p,np.zeros(3),B,tx,ty,32,32)
 err=max(float(np.max(np.abs(p['rgb'][g,:3]-G))),float(np.max(np.abs(p['rgb'][sk,:3]-SK))))
 req(g.sum()>100 and sk.sum()>100 and err<=2e-6,'single-sample ID/AOV/Combined on known emission edge')
 req(np.max(np.abs(P0[:,2]+5))<=.005,'known plane actual Position')
 cov=g.reshape(16,2,16,2).sum(axis=(1,3));mix=int(np.count_nonzero((cov>0)&(cov<4)));req(mix>=10,'fixture covers mixed ground/sky edges')
 # Independent center ray triangle test for all 1024 samples, including diagonal edges.
 b=BVHTree.FromPolygons([(-6.,-6.,-5.),(6.,-6.,-5.),(-.75,6.,-5.)],[(0,1,2)],all_triangles=True);yy,xx=np.indices((32,32));dirs=np.column_stack(((2*(xx.ravel()+.5)/32-1)*tx,(1-2*(yy.ravel()+.5)/32)*ty,np.ones(1024)))@np.linalg.inv(B).T;dirs/=np.linalg.norm(dirs,axis=1)[:,None]
 pred=np.array([b.ray_cast((0,0,0),tuple(v),100000.)[0] is not None for v in dirs]).reshape(32,32)
 req(np.array_equal(g,pred),'all exact fixture primary ground/sky rays')
 budget(t,9);save(out/'evidence.json',dict(status='PASS_FIXTURE_SAMPLE_BINDING_ONLY',source=sha(P.Path(__file__)),manifest=sha(D/'MANIFEST.json'),raw_sha=sha(path),stats=stats,emission_color_max_error=err,mixed_blocks=mix,actual_terrain=False,wall_s=time.monotonic()-t))
def camera640(s,ca,expected):
 got=read_camera(s,ca);pre=dict(expected);pre['resolution']=[W,H,100]
 req(got==pre,'all old camera readbacks except resolution exact')
 bpy.context.view_layer.update();deps=bpy.context.evaluated_depsgraph_get();pr=np.asarray(ca.calc_matrix_camera(deps,x=W,y=H,scale_x=1.,scale_y=1.),float)
 req(np.array_equal(pr,np.asarray(expected['projection'])),'640 actual projection EXACT old continuous geometry proof')
 return dict(readback=got,actual_640_projection=pr.tolist())
def transfer(p,g,sk,d,eye,table):
 rgb=p['rgb'][...,:3].astype(np.float64);pos=p['pos'][g].astype(float);direction=pos-eye;az=np.degrees(np.arctan2(direction[:,0],direction[:,1]))%360
 centers=np.array([x['center_deg'] for x in table['bins']],float);clr=np.array([x['RGB'] for x in table['bins']],float)
 req(np.all((az>=62.5)&(az<=117.5)),'all actual ground azimuths in prebound directional support')
 air=np.column_stack([np.interp(az,centers,clr[:,j]) for j in range(3)]);tt=np.exp(-BETA*d);at=-np.expm1(-BETA*d)
 req(np.all(np.isfinite(air)) and np.all(air>=0) and np.all((tt>=0)&(tt<=1)) and np.all(np.diff(tt[np.argsort(d)])<=1e-15),'air table finite / T monotonic')
 target=tt[:,None]*rgb[g]+at[:,None]*air
 req(np.all(np.isfinite(target)) and np.all(target>=0) and np.all(target>=np.minimum(rgb[g],air)-1e-12) and np.all(target<=np.maximum(rgb[g],air)+1e-12),'convex scene-linear transfer')
 residual=np.max(np.abs(target-air-tt[:,None]*(rgb[g]-air)));req(residual<=1e-9,'exact directional transfer residual')
 out=rgb.copy();out[g]=target;req(np.array_equal(out[sk],rgb[sk]),'every pure sky sample exact')
 def down(a):return a.reshape(OUTH,2,OUTW,2,3).mean(axis=(1,3))
 A=down(rgb);B=down(out);cov=g.reshape(OUTH,2,OUTW,2).sum(axis=(1,3));r=down(out-rgb);err=np.max(np.abs((B-A)-r));req(err<=1e-9,'resolve actual ground transfer after sample, not average-first')
 req(np.array_equal(A[cov==0],B[cov==0]),'pure-sky resolved linear exact')
 dmap=np.zeros(g.shape,float);dmap[g]=d;td=dmap.reshape(OUTH,2,OUTW,2).sum(axis=(1,3))/np.maximum(cov,1)
 return dict(control=A.astype(np.float32),candidate=B.astype(np.float32),coverage=cov.astype(np.uint8),d_ground=d,T_ground=tt,A_ground=air,az_ground=az,ground=g,depth_resolved=td,transfer_rgb=target.astype(np.float32),directional_transfer_residual=float(residual),mixed_block_residual=float(err))
def pngread(path):
 b=path.read_bytes();req(b[:8]==bytes([137,80,78,71,13,10,26,10]),'PNG signature');off=8;chunks=[];header=False
 while off<len(b):
  n,k=struct.unpack_from('>I4s',b,off);data=b[off+8:off+8+n];crc=struct.unpack_from('>I',b,off+8+n)[0];req(zlib.crc32(k+data)==crc,'PNG CRC')
  if k==b'IHDR':req(struct.unpack('>IIBBBBB',data)==(OUTW,OUTH,8,6,0,0,0),'RGBA8 noninterlaced 320x180');header=True
  if k==b'IDAT':chunks.append(data)
  off+=n+12
  if k==b'IEND':break
 req(header and len(chunks)>0 and off==len(b),'PNG exact complete')
 dec=zlib.decompress(b''.join(chunks));w=OUTW*4;req(len(dec)==OUTH*(w+1),'PNG scanline bytes')
 def paeth(l,u,ul):
  p=l+u-ul;pl=abs(p-l);pu=abs(p-u);pul=abs(p-ul)
  return l if pl<=pu and pl<=pul else (u if pu<=pul else ul)
 prev=bytes(w);rows=[]
 for j in range(OUTH):
  f=dec[j*(w+1)];row=bytearray(dec[j*(w+1)+1:(j+1)*(w+1)]);req(f in (0,1,2,3,4),'PNG filter')
  if f:
   for i in range(w):
    l=row[i-4] if i>=4 else 0;u=prev[i];ul=prev[i-4] if i>=4 else 0
    pred=l if f==1 else u if f==2 else ((l+u)//2 if f==3 else paeth(l,u,ul))
    row[i]=(row[i]+pred)&255
  rows.append(bytes(row));prev=row
 a0=np.frombuffer(b''.join(rows),np.uint8).reshape(OUTH,OUTW,4);req(np.all(a0[...,3]==255),'display fully opaque')
 return a0[...,:3]
def png(s,out,p,arr):
 rgba=np.concatenate((arr,np.ones(arr.shape[:2]+(1,),np.float32)),axis=-1)
 img=bpy.data.images.new('a1 '+p.name,width=OUTW,height=OUTH,alpha=True,float_buffer=True,is_data=False)
 img.colorspace_settings.name='Linear Rec.709';img.alpha_mode='STRAIGHT';img.use_view_as_render=True
 buf=np.ascontiguousarray(rgba[::-1],dtype=np.float32);img.pixels.foreach_set(buf.ravel());back=np.empty(buf.size,np.float32);img.pixels.foreach_get(back)
 req(np.array_equal(back,buf.ravel()),'render display f32 buffer exact')
 s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-4.;s.view_settings.gamma=1.;s.display_settings.display_device='sRGB'
 im=s.render.image_settings;im.file_format='PNG';im.color_mode='RGBA';im.color_depth='8';im.color_management='FOLLOW_SCENE'
 oldres=[s.render.resolution_x,s.render.resolution_y];s.render.resolution_x=OUTW;s.render.resolution_y=OUTH
 try:img.save_render(str(p),scene=s)
 finally:s.render.resolution_x,s.render.resolution_y=oldres
 req(p.is_file(),'display image saved');bpy.data.images.remove(img)
 im=pngread(p);req(im.shape==(OUTH,OUTW,3),'two small preview shape')
 return im
def lin(im):
 u=im.astype(float)/255;return np.where(u<=.04045,u/12.92,((u+.055)/1.055)**2.4)
def stops(x):
 a,b=np.quantile(x,[.1,.9]);req(a>0 and b>=a,'finite contrast reference');return float(np.log2(b/a))
def edge_definitions(cov,dep):
 # Define before atmosphere image evaluation from fixed raw geometry only.
 # For sky pairs ground first, sky second; for within-ground depth pairs near first.
 result=[]
 ix=np.arange(OUTH*OUTW).reshape(OUTH,OUTW)
 for aa,bb in [(ix[:,:-1],ix[:,1:]),(ix[:-1],ix[1:])]:
  x=aa.ravel();y=bb.ravel();c0=x[(cov.ravel()[x]==4)&(cov.ravel()[y]==0)];c1=y[(cov.ravel()[x]==4)&(cov.ravel()[y]==0)]
  r0=y[(cov.ravel()[x]==0)&(cov.ravel()[y]==4)];r1=x[(cov.ravel()[x]==0)&(cov.ravel()[y]==4)]
  result.append(('skyline',np.r_[c0,r0],np.r_[c1,r1]))
  ok=(cov.ravel()[x]==4)&(cov.ravel()[y]==4)&(np.abs(dep.ravel()[x]-dep.ravel()[y])>=5000.)
  i,j=x[ok],y[ok];near=np.where(dep.ravel()[i]<=dep.ravel()[j],i,j);far=np.where(dep.ravel()[i]<=dep.ravel()[j],j,i)
  result.append(('depth',near,far))
 return [(k,np.concatenate([x[1] for x in result if x[0]==k]),np.concatenate([x[2] for x in result if x[0]==k])) for k in ('skyline','depth')]
def metrics(z,oldmask,newmask,imA,imB,name,edges_frozen):
 cov=z['coverage'];d=z['depth_resolved'];sg=oldmask;ss=newmask
 req(np.all(cov[sg]==4) and np.all(cov[ss]==0),'fixed original stable masks still pure in all subpixel occupancy')
 A=lin(imA)@L;B=lin(imB)@L;rawA=z['control'].astype(float)@L;rawB=z['candidate'].astype(float)@L
 req(np.array_equal(imA[cov==0],imB[cov==0]),'pure sky display exact, no halo')
 clip=lambda p:dict(black=float(np.mean(np.all(p[sg]==0,axis=1))),white=float(np.mean(np.all(p[sg]==255,axis=1))),all_black=float(np.mean(np.all(p==0,axis=2))),all_white=float(np.mean(np.all(p==255,axis=2))))
 cA,cB=clip(imA),clip(imB);checks=dict(clipping=max(cB['black'],cB['white'],cB['all_black'],cB['all_white'])<=.02)
 stable_sub=np.repeat(np.repeat(sg,2,axis=0),2,axis=1)[z['ground']];dsub=z['d_ground'];tt=z['T_ground'];bands=[]
 for lo,hi in [(0,2000),(2000,8000),(8000,20000),(20000,40000),(40000,100000)]:
  ii=stable_sub&(dsub>=lo)&(dsub<hi);bands.append(dict(lo=lo,hi=hi,n=int(ii.sum()),T_median=float(np.median(tt[ii])) if ii.any() else None))
 if name=='low':
  checks['low_distance_transfer']=bands[0]['n']>=100 and bands[3]['n']>=100 and bands[0]['T_median']>=.95 and bands[3]['T_median']<=.45 and bands[3]['T_median']/bands[0]['T_median']<=.5
  m=sg&(d<2000);req(m.sum()>=100,'near ground support');control=stops(A[m]);candidate=stops(B[m]);checks['near_contrast_retention']=candidate>=.90*control
 else:
  control=stops(A[sg]);candidate=stops(B[sg]);checks['high_contrast_retention']=candidate>=.75*control
 edges=[]
 for k,i,j in edges_frozen:
  def contrasts(u):
   h=u.ravel();v=(h[i]-h[j])/np.maximum(h[j],1e-12);return v
  aa,bb=contrasts(rawA),contrasts(rawB);da,db=contrasts(A),contrasts(B)
  strong_raw=np.abs(aa)>=.1;strong_display=np.abs(da)>=.1;lost_raw=strong_raw&(np.abs(bb)<.02);lost_display=strong_display&(np.abs(db)<.02)
  rows=[]
  fd=d.ravel()[i if k=='skyline' else j]
  for lo,hi in [(0,2000),(2000,8000),(8000,20000),(20000,40000),(40000,100000)]:
   m=(fd>=lo)&(fd<hi);rows.append(dict(lo=lo,hi=hi,n=int(m.sum()),strong_raw=int((m&strong_raw).sum()),strong_display=int((m&strong_display).sum()),lost_raw=int((m&lost_raw).sum()),lost_display=int((m&lost_display).sum()),weak_raw_to_hidden=int((m&(np.abs(aa)>=.02)&(np.abs(bb)<.02)&~strong_raw).sum()),sign_flip_raw=int((m&(aa*bb<0)).sum()),sign_flip_display=int((m&(da*db<0)).sum())))
  checks[k+'_protected_edges_retained']=not np.any(lost_raw|lost_display)
  if name=='low' and k=='skyline':checks['low_visible_skyline_before_transfer']=bool(np.any(strong_raw|strong_display))
  edges.append(dict(kind=k,pairs=len(i),strong_raw=int(strong_raw.sum()),strong_display=int(strong_display.sum()),lost_raw=int(lost_raw.sum()),lost_display=int(lost_display.sum()),bands=rows))
 return dict(status='PASS_TECHNICAL_OPTICAL_DIAGNOSTIC_ONLY' if all(checks.values()) else 'HOLD',checks=checks,coverage_counts=[int(np.count_nonzero(cov==k)) for k in range(5)],stable_ground=int(sg.sum()),stable_sky=int(ss.sum()),distance_bands=bands,control_display_contrast_stops=control,candidate_display_contrast_stops=candidate,clip_control=cA,clip_candidate=cB,protected_edge_diagnostics=edges,art_unjudged=True)
def actual(m):
 t=time.monotonic();fix=load(D/'fixture-actual/evidence.json');req(fix['status']=='PASS_FIXTURE_SAMPLE_BINDING_ONLY' and fix['source']==sha(P.Path(__file__)) and fix['manifest']==sha(D/'MANIFEST.json') and fix['raw_sha']==sha(D/'fixture-actual/fixture.exr'),'fixed same-source synthetic binding proof')
 out=D/'actual';out.mkdir()
 s,o,V,F,N,cams,cs,setting=a.setup();oldnames=set(x.name for x in o.data.materials[0].node_tree.nodes);mat=o.data.materials[0];before=graphsig(mat);new_names=add_diag(s,mat)
 req(graphsig(mat,oldnames)==before,'all original material nodes and links unchanged')
 full=graphsig(mat);req(len(full['nodes'])==len(before['nodes'])+5 and all(x.startswith('A1 ') for x in new_names),'only diagnostic graph additions')
 s.render.resolution_x=W;s.render.resolution_y=H;s.cycles.samples=1;s.view_settings.exposure=-4.;s.render.threads=2
 req(s.cycles.samples==1 and s.cycles.pixel_filter_type=='BOX' and s.cycles.filter_width==1. and s.render.threads==2 and s.view_settings.exposure==-4.,'fixed sampling')
 snap=lambda: (a.geom(o,V,F,N)==setting['geometry_readback'] and a.attr_snapshot(o,N)==setting['source_attribute_sha'] and full==graphsig(mat))
 req(snap(),'original exact source geometry and input graph')
 camapi=load(C/'camera-api.json');bvh=a.bvh_setup(o);table=load(D/'airlight.json');rows=[]
 contract=dict(original_settings=setting,old_graph=before,diagnostic_graph=full,channels=CH,exposure=-4.,samples=1,resolution=[W,H],source=sha(P.Path(__file__)),manifest=sha(D/'MANIFEST.json'),airlight=sha(D/'airlight.json'),fixture=sha(D/'fixture-actual/evidence.json'),no_atmosphere_render=True)
 save(out/'CONTRACT.json',contract)
 for ca,c in zip(cams,cs):
  budget(t,59);req(snap(),'source before raw capture')
  cam=next(x for x in camapi['cameras'] if x['name']==ca.name);camread=camera640(s,ca,cam)
  x=out/(ca.name+'-raw.exr');exr_settings(s,x);q=time.monotonic();bpy.ops.render.render(write_still=True)
  req(x.is_file() and snap(),'single raw capture and source state untouched')
  save(out/(ca.name+'-RAW-RECEIPT.json'),dict(raw_sha=sha(x),contract=sha(out/'CONTRACT.json'),view=ca.name,samples=1,camera=camread,render_s=time.monotonic()-q))
  p,meta=exr(x,H,W,ca.name);eye=np.asarray(c['eye']);B=np.asarray(c['B']);tx,ty=c['projection_Txy'];gg,sk,P0,d,z,stats=bindcheck(p,eye,B,tx,ty,W,H)
  req(np.all((z>=c['projection_near'])&(z<=c['projection_far'])),'actual camera clip all ground')
  hit,ids,rad=a.cast(bvh,eye,(P0-eye)/d[:,None]);err=np.linalg.norm(hit-P0,axis=1);req(np.all(ids>=0) and np.all(err<=np.maximum(.05,2e-5*d)),'all raw ground sample actual first hit')
  ys,xs=np.where(sk);dirs=np.column_stack(((2*(xs+.5)/W-1)*tx,(1-2*(ys+.5)/H)*ty,np.ones(len(xs))))@np.linalg.inv(B).T
  if len(dirs):
   dirs/=np.linalg.norm(dirs,axis=1)[:,None];pS,iS,rS=a.cast(bvh,eye,dirs);req(np.all(iS<0),'all raw sky primary center rays miss exact geometry')
  cov0=gg.reshape(OUTH,2,OUTW,2).sum(axis=(1,3));dmap=np.zeros(gg.shape,float);dmap[gg]=d;dep0=dmap.reshape(OUTH,2,OUTW,2).sum(axis=(1,3))/np.maximum(cov0,1)
  edge=edge_definitions(cov0,dep0);ep=out/(ca.name+'-edges.npz')
  with ep.open('xb') as fp:np.savez(fp,**{k+'_'+v:x for k,i,j in edge for v,x in [('i',i),('j',j)]})
  # Geometry-defined edge IDs frozen to disk before any transfer or candidate display.
  z0=transfer(p,gg,sk,d,eye,table);req(np.array_equal(z0['coverage'],cov0) and np.array_equal(z0['depth_resolved'],dep0),'resolved geometry exact frozen edge partition');f=out/(ca.name+'-transfer.npz')
  # Raw scene-linear A/B, per-hit parameters, identities and independent first-hit receipts before any display.
  with f.open('xb') as fp:np.savez(fp,**z0,Position=p['pos'],Z=p['Z'],Index=p['idx'],ground_aov=p['occ'],radial_aov=p['dist'],source_normal_aov=p['N'],firsthit=hit,source_face_ids=ids)
  save(out/(ca.name+'-TRANSFER-RECEIPT.json'),dict(raw_sha=sha(x),npz_sha=sha(f),meta=meta,bindcheck=stats,firsthit_error_m=float(err.max()),sky_center_misses=int(len(dirs)),transfer_residual=z0['directional_transfer_residual'],resolve_residual=z0['mixed_block_residual']))
  imA=png(s,out,out/(ca.name+'-A.png'),z0['control']);imB=png(s,out,out/(ca.name+'-B.png'),z0['candidate'])
  old=np.load(AD/'render-actual'/(ca.name+'-passes.npz'));mm=metrics(z0,old['stable_ground'],old['stable_sky'],imA,imB,ca.name,edge)
  row=dict(view=ca.name,raw_sha=sha(x),transfer_sha=sha(f),A_png_sha=sha(out/(ca.name+'-A.png')),B_png_sha=sha(out/(ca.name+'-B.png')),edge_ids_sha=sha(ep),metrics=mm)
  save(out/(ca.name+'-evidence.json'),row);rows.append(row)
  req(snap(),'source after transfer and display')
 budget(t,59)
 save(out/'evidence.json',dict(status='PASS_OPTICAL_DIAGNOSTIC_ONLY' if all(x['metrics']['status']=='PASS_TECHNICAL_OPTICAL_DIAGNOSTIC_ONLY' for x in rows) else 'HOLD',views=rows,wall_s=time.monotonic()-t,art_unjudged=True,no_historical_weather_claim=True,geometry_art_not_upgraded=True,source=sha(P.Path(__file__)),manifest=sha(D/'MANIFEST.json')))
if __name__=='__main__':
 mode,m=args()
 (fixture if mode=='fixture' else actual)(m)
