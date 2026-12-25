#!/usr/bin/env python3
"""Only unfinished B low camera; high completed and preserved. Explicit separate approval required."""
import pathlib as P,sys,time
D=P.Path(__file__).resolve().parent
sys.path.insert(0,str(D))
import shader as z
import bpy,numpy as np
a,f=z.a,z.f
req,sha,load,save=z.req,z.sha,z.load,z.save
SRC='954257a86305d9d1980054a7e8a0e31242b5aca6bfdb222e8559c4bfce3e7d02'
MAN='34a6796f8fea5603a8e2ec00e7ec9482d435d8aaac00d37c2321ca92a3f0ecca'
DPROOF='0153ec6d8fa00215eca6395f3bd0b3e27cc759988de919e9e29fa62954308e21'
PARTIAL='6ec7f2659ab95fc8557e31ef1ecc56f3a26c9dcee69ef603516f5ce277ffd010'
PRE='2436130dede6aa30998b4fc03612d6de6869c36470bcc15dbe86de16196af2a6'
def main():
 t=time.monotonic();base=D/'diagnostic-actual';high=D/'beauty-actual';prior=load(base/'evidence.json')
 req(sha(D/'shader.py')==SRC and sha(D/'BEAUTY-MANIFEST.json')==MAN and sha(base/'evidence.json')==DPROOF and sha(base/'preflight.json')==PRE and sha(high/'PARTIAL-HOLD.json')==PARTIAL,'immutable old source/manifest/diagnostic and partial HOLD')
 for r in load(D/'BEAUTY-MANIFEST.json')['read_only_inputs']:
  p=D.parent/r['path'];req(p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],'all original frozen receipts')
 old_H=load(high/'PARTIAL-HOLD.json')
 def completed_unchanged():
  return (sha(high/'high.png')==old_H['high_PNG_sha'] and sha(high/'high.exr')==old_H['high_EXR_sha'] and sha(high/'high-comparison.png')==old_H['comparison_sha'] and sha(D/'beauty.log')==old_H['log_sha'] and not (high/'low.png').exists() and not (high/'low.exr').exists() and sha(high/'high-evidence.json')=='bcb9e266c09fb65e1369d49387c1e0dc5339263e7900e8acab49168ee4717f16')
 req(prior['status']=='PASS_DIAGNOSTIC_ONLY' and old_H['status']=='HIGH_ONLY_TECHNICAL_PASS_LOW_INCOMPLETE_TIME_CAP_HOLD' and completed_unchanged(),'original high complete/low incomplete, no rerender high')
 out=D/'beauty-low-continuation-actual';out.mkdir();s,o,V,F,N,H,cams,cs,contract,snapshot=z.setup()
 req(contract==load(base/'preflight.json')['contract'],'exact same diagnostic shader graph/state')
 s.cycles.samples=8;bvh=a.bvh_setup(o);a.EXTENDED=z.CHANNELS
 ca,c=next((ca,c) for ca,c in zip(cams,cs) if ca.name=='low' and c['name']=='low')
 # The low arm below reproduces the original shader.beauty() loop body with no settings or equations changed.
 req(snapshot(),'source/graph before beauty');z.camera(s,ca);z.exr_settings(s)
 exr=out/(ca.name+'.exr');png=out/(ca.name+'.png');req(not exr.exists() and not png.exists(),'fresh B raw files');s.render.filepath=str(exr);q=time.monotonic()
 bpy.ops.render.render(write_still=True);req(exr.is_file() and exr.stat().st_size>0,'actual B raw EXR')
 im=s.render.image_settings;im.file_format='PNG';im.color_mode='RGBA';im.color_depth='8';im.color_management='FOLLOW_SCENE';bpy.data.images['Render Result'].save_render(str(png),scene=s);req(png.is_file() and png.stat().st_size>0,'actual B native display')
 req(snapshot(),'source/graph after beauty');raw=dict(view=ca.name,raw_exr_sha=sha(exr),png_sha=sha(png),render_s=time.monotonic()-q)
 save(out/(ca.name+'-RAW-RECEIPT.json'),raw)
 ppath=out/(ca.name+'-passes.npz');r=a.passcheck(exr,c,bvh,z.diag_path(c),ppath)
 old=np.load(z.AD/'render-actual'/(ca.name+'-passes.npz'));new=np.load(ppath)
 req(np.array_equal(old['stable_ground'],new['stable_ground']) and np.array_equal(old['stable_sky'],new['stable_sky']),'same immutable stable masks')
 mask=new['stable_ground']&(new['index']==1)
 A=old['combined'][mask,:3].astype(float)@f.Y;B=new['combined'][mask,:3].astype(float)@f.Y
 rr=dict(raw=raw,passes=r,scene_linear_A=f.stats(A),scene_linear_B=f.stats(B),paired_linear_delta=f.stats(B-A),raw_pass_sha=sha(ppath),A_unchanged=sha(z.E1/'fixed'/(ca.name+'.png'))==z.PNS[ca.name] and sha(z.AD/'render-actual'/(ca.name+'.exr'))==z.EXS[ca.name],no_8spp_AOV_vs_firsthit_claim=True)
 req(rr['A_unchanged'] and completed_unchanged(),'exact saved A and completed high unaffected')
 save(out/'low-evidence.json',rr)
 save(out/'evidence.json',dict(status='TECHNICAL_LOW_CONTINUATION_ONLY',views=[rr],elapsed_s=time.monotonic()-t,art_unjudged=True,no_geology_calibration=True,original_aggregate_30s_HOLD_retained=True,high_no_rerender=True,continuation_source_sha=sha(P.Path(__file__))))
if __name__=='__main__':
 req(sys.argv[sys.argv.index('--')+1:]==['low-only'],'explicit low-only continuation')
 main()
