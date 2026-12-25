#!/usr/bin/env python3
import pathlib as P,sys,hashlib,json,struct,math
import numpy as np
from PIL import Image
D=P.Path(__file__).resolve().parent;S=D.parent/'terramesh-measured-scenic-s1-adapter-private-20261225/render-actual'
F={'high':('f4e0c058459ebdd66db509979ddda4fdcbff189bdb0a3ff27608ed1805b554ce','b4c59bf7d248f2483cd019215e3f76227fd948fad6a5e79717483ddb151382f6'),'low':('4c68eaa55992096cced50f6776624a797ae545346a68863eb3c48df0c58887c4','603e6c3853c16d35645f05ff5e9b1e7f4341db952c426363e87ec03dc2457d15')}
def sha(p):return hashlib.sha256(P.Path(p).read_bytes()).hexdigest()
def req(x,m):
 if not bool(x):raise ValueError(m)
def save(p,v):
 with P.Path(p).open('x') as f:json.dump(v,f,indent=2,allow_nan=False)
def img(p):
 with Image.open(p) as im:
  a=np.asarray(im.convert('RGBA'))
 req(a.shape==(180,320,4) and a.dtype==np.uint8 and np.all(a[:,:,3]==255),'exact opaque output dimensions')
 return a
def idat(p):
 b=p.read_bytes();req(b[:8]==b'\x89PNG\r\n\x1a\n','PNG signature');off=8;chunks=[]
 while off+12<=len(b):
  n=struct.unpack_from('>I',b,off)[0];typ=b[off+4:off+8];req(off+12+n<=len(b),'PNG chunk')
  if typ==b'IDAT':chunks.append(b[off+8:off+8+n])
  off+=12+n
  if typ==b'IEND':break
 req(off==len(b) and chunks,'PNG IDAT')
 return hashlib.sha256(b''.join(chunks)).hexdigest()
def quant(a):
 q=np.quantile(a,[.10,.50,.90,.99]);return dict(p10=float(q[0]),p50=float(q[1]),p90=float(q[2]),p99=float(q[3]),p90_p10_stop=float(math.log2(q[2]/q[0])) if q[0]>0 else None)
def luma(a):return a@np.array([.2126,.7152,.0722])
def display(a,m):
 x=a[m,:3];return dict(luma=quant(luma(x)),clip_black=float(np.mean(np.all(x==0,axis=1))),clip_white=float(np.mean(np.all(x==255,axis=1))),rgb_mean=np.mean(x,axis=0).tolist())
mode=sys.argv[1];req(mode in ('control','fixed'),'stage mode')
rec=json.loads((D/mode/'receipt.json').read_text());req(rec['source_sha']==sha(D/'reencode.py') and rec['plan_sha']==sha(D/'PLAN.md') and rec['exposure']==(-2. if mode=='control' else -4.) and rec['no_render'],'fixed stage receipt')
rows=[];pmax=0.;all_equal=True
for name,(e,p) in F.items():
 req(sha(S/(name+'.exr'))==e and sha(S/(name+'.png'))==p,'source raw exact')
 old=img(S/(name+'.png'));new=img(D/mode/(name+'.png'));r=next(x for x in rec['rows'] if x['view']==name);req(sha(D/mode/(name+'.png'))==r['output_png'],'actual output receipt')
 # Actual render pass NPZ is source cache; verify Combined raw channel equality via strict EXR parser.
 sys.path.insert(0,str(D.parent/'terramesh-measured-scenic-s1-private-20261225'))
 from exr_reader import parse,REQUIRED
 ext=tuple(sorted(REQUIRED+tuple('S1.SourceNormal.'+k for k in 'RGBA')))
 ch,_=parse((S/(name+'.exr')).read_bytes(),(180,320),ext);comb=np.stack([ch['S1.Combined.'+x] for x in 'RGBA'],axis=-1)
 m0=np.load(S/(name+'-passes.npz'));req(np.array_equal(m0['combined'],comb) and np.array_equal(m0['index'],ch['S1.IndexOB.X']),'immutable true linear/ID pass data')
 m=m0['stable_ground']&(m0['index']==1);req(m.any(),'stable ground mask')
 raw=luma(comb[m,:3].astype(float));q=quant(raw);pmax=max(pmax,q['p99'])
 equal=np.array_equal(old,new);all_equal&=equal;err=np.abs(old.astype(int)-new)
 row=dict(view=name,stable_ground=int(m.sum()),raw_q=q,old_linear_exposed=quant(raw*.25),candidate_linear_exposed=quant(raw/16.),old_png_sha=p,output_png_sha=r['output_png'],decoded_pixel_equal=equal,decoded_channel_diff_count=int(np.count_nonzero(err)),decoded_max_abs_error=int(err.max()),old_IDAT_sha=idat(S/(name+'.png')),reencoded_IDAT_sha=idat(D/mode/(name+'.png')),original_display=display(old,m),new_display=display(new,m))
 rows.append(row)
chosen=-int(math.ceil(math.log2(max(1,pmax))))
req(chosen==-4 and pmax/8>1 and pmax/16<=1,'predeclared shared raw p99 integer exposure rule')
if mode=='control':
 ev=dict(status='PASS' if all_equal else 'HOLD',rows=rows,chosen_common_E=chosen,max_p99_raw=pmax,plan_sha=sha(D/'PLAN.md'),reencode_sha=sha(D/'reencode.py'))
 save(D/'control-evidence.json',ev);req(ev['status']=='PASS','old PNG control exact pixels required')
else:
 c=json.loads((D/'control-evidence.json').read_text());req(c['status']=='PASS' and c['chosen_common_E']==chosen,'old exact control')
 ok=all(x['new_display']['clip_black']<=.02 and x['new_display']['clip_white']<=.02 for x in rows)
 ev=dict(status='DISPLAY_DIAGNOSTIC_PASS' if ok else 'HOLD_DISPLAY_CLIPPING',rows=rows,common_E=chosen,max_raw_p99=pmax,no_render=True,not_calibrated_scene_exposure=True,art_unjudged=True)
 save(D/'evidence.json',ev)
print(json.dumps(ev))
