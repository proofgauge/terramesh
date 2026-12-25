import pathlib as P, json,hashlib
import numpy as np
from PIL import Image
D=P.Path(__file__).resolve().parent/'render-actual'
def req(x,m):
 if not bool(x):raise ValueError(m)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
rec=json.loads((D/'RAW-RECEIPT.json').read_text());rows=[]
for name in ('high','low'):
 path=D/(name+'.png');r=next(x for x in rec['rows'] if x['name']==name);req(sha(path)==r['display_png_sha'],'raw display source sha')
 a=np.asarray(Image.open(path).convert('RGB'));req(a.shape==(180,320,3) and a.dtype==np.uint8,'actual display png')
 d=np.load(D/(name+'-passes.npz'));g=d['stable_ground']&(d['index']==1);req(g.any(),'stable display masks')
 rgb=a[g];y=rgb@np.array([.2126,.7152,.0722]);black=float(np.mean(np.all(rgb==0,axis=1)));white=float(np.mean(np.all(rgb==255,axis=1)))
 rows.append(dict(name=name,stable_pixels=len(rgb),clip_black_fraction=black,clip_white_fraction=white,display_luma_p1_p50_p99=np.quantile(y,[.01,.5,.99]).tolist(),visibility_pass=black<=.02 and white<=.02))
with (D/'display-evidence.json').open('x') as f:json.dump(dict(status='PASS' if all(x['visibility_pass'] for x in rows) else 'HOLD_DISPLAY_CLIPPING',rows=rows),f,indent=2)
