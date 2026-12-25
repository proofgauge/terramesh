#!/usr/bin/env python3
"""Saved S1 EXR to native AgX display only; no renderer call."""
import pathlib as P,sys,json,hashlib,time
import bpy,numpy as np
D=P.Path(__file__).resolve().parent;ROOT=D.parent
S=ROOT/'terramesh-measured-scenic-s1-adapter-private-20261225/render-actual'
OLD=ROOT/'terramesh-measured-scenic-s1-private-20261225'
sys.path.insert(0,str(OLD))
from exr_reader import parse,REQUIRED
EXPECTED=tuple(sorted(REQUIRED+tuple('S1.SourceNormal.'+k for k in 'RGBA')))
FILES={'high':('f4e0c058459ebdd66db509979ddda4fdcbff189bdb0a3ff27608ed1805b554ce','b4c59bf7d248f2483cd019215e3f76227fd948fad6a5e79717483ddb151382f6'),'low':('4c68eaa55992096cced50f6776624a797ae545346a68863eb3c48df0c58887c4','603e6c3853c16d35645f05ff5e9b1e7f4341db952c426363e87ec03dc2457d15')}
def sha(p):return hashlib.sha256(P.Path(p).read_bytes()).hexdigest()
def req(x,m):
 if not bool(x):raise RuntimeError(m)
def save(p,v):
 with P.Path(p).open('x') as f:json.dump(v,f,indent=2,allow_nan=False)
args=sys.argv[sys.argv.index('--')+1:];req(len(args)==1 and args[0] in ('control','fixed'),'fixed stage')
mode=args[0];t=time.monotonic();req(bpy.app.version==(4,3,2) and sha(OLD/'exr_reader.py')=='b335fec2c1fa57b0d6607be07ddf4b3d02ccf36cad4dce641a419b731898e8f5' and sha(S/'render-evidence.json')=='e52ab037f59dfafacf49c18e8160da46b3ee653e86710e12b0d605bdda51db28','exact source renderer/EXR')
if mode=='fixed':
 c=json.loads((D/'control-evidence.json').read_text());req(c['status']=='PASS' and c['chosen_common_E']==-4 and c['plan_sha']==sha(D/'PLAN.md') and c['reencode_sha']==sha(P.Path(__file__)),'exact decoded old control prerequisite')
for n,(e,p) in FILES.items():req(sha(S/(n+'.exr'))==e and sha(S/(n+'.png'))==p,'source assets exact')
out=D/mode;out.mkdir();bpy.ops.wm.read_factory_settings(use_empty=True);s=bpy.context.scene
s.render.resolution_x=320;s.render.resolution_y=180;s.render.resolution_percentage=100;s.render.pixel_aspect_x=s.render.pixel_aspect_y=1.;s.render.dither_intensity=0.
s.view_settings.view_transform='AgX';s.view_settings.look='None';s.view_settings.exposure=-2. if mode=='control' else -4.;s.view_settings.gamma=1.;s.display_settings.display_device='sRGB'
im=s.render.image_settings;im.file_format='PNG';im.color_mode='RGBA';im.color_depth='8';im.color_management='FOLLOW_SCENE'
req(s.view_settings.exposure==(-2. if mode=='control' else -4.) and s.view_settings.gamma==1. and s.view_settings.look=='None' and s.view_settings.view_transform=='AgX','exact display settings')
rows=[]
for name,(exr,png) in FILES.items():
 ch,meta=parse((S/(name+'.exr')).read_bytes(),(180,320),EXPECTED)
 rgba=np.stack([ch['S1.Combined.'+x] for x in 'RGBA'],axis=-1).astype(np.float32)
 req(np.isfinite(rgba).all() and np.all(rgba[:,:,:3]>=0) and np.all(rgba[:,:,3]==1),'raw f32 opaque scene color')
 img=bpy.data.images.new(name=name,width=320,height=180,alpha=True,float_buffer=True,is_data=False)
 img.colorspace_settings.name='Linear Rec.709';img.alpha_mode='STRAIGHT';img.use_view_as_render=True
 buf=np.ascontiguousarray(rgba[::-1]);img.pixels.foreach_set(buf.ravel());back=np.empty(buf.size,np.float32);img.pixels.foreach_get(back)
 req(back.tobytes()==buf.tobytes(),'float32 image exact raw buffer readback')
 p=out/(name+'.png');img.save_render(str(p),scene=s);req(p.exists() and p.stat().st_size>0,'native save_render png')
 rows.append(dict(view=name,source_exr=exr,source_png=png,output_png=sha(p),raw_combined_sha=hashlib.sha256(rgba.tobytes()).hexdigest(),buffer_readback_exact=True,colorspace=img.colorspace_settings.name,view_as_render=bool(img.use_view_as_render),alpha_mode=img.alpha_mode))
 bpy.data.images.remove(img)
for n,(e,p) in FILES.items():req(sha(S/(n+'.exr'))==e and sha(S/(n+'.png'))==p,'source assets remained exact')
save(out/'receipt.json',dict(mode=mode,exposure=float(s.view_settings.exposure),look=s.view_settings.look,view=s.view_settings.view_transform,gamma=float(s.view_settings.gamma),display=s.display_settings.display_device,no_render=True,rows=rows,source_sha=sha(P.Path(__file__)),plan_sha=sha(D/'PLAN.md'),elapsed_s=time.monotonic()-t))
