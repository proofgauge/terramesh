"""Create a self-contained offline gallery and validate each preview light rig."""
import csv
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from PIL import Image
from radiance import illuminate,Y
from stills import ROOT,HOURS,TYPES


def photo(path,alt):
    return f'<a href="{path}"><img loading="lazy" alt="{alt}" src="{path}"></a>'


def gallery(rows):
    html = """<!doctype html><html lang="ja"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>空と窓の光</title><style>
*{box-sizing:border-box}html{color-scheme:dark}body{max-width:1460px;margin:auto;
padding:4vw;color:#eae4d8;background:#13191f;font:16px/1.7 system-ui,sans-serif}
header{border-bottom:1px solid #4c5457;padding-bottom:1.4em}
small,nav,a{color:#e2bf92}small{letter-spacing:.15em}a{text-underline-offset:.25em}
h1{font-size:clamp(30px,4vw,54px);font-family:serif;font-weight:500;letter-spacing:.06em;margin:.3em 0}
h2{font-size:1.45em;font-weight:500;margin-top:2em}
h3{font-size:1.1em;font-weight:450;margin:.6em 0}
p{color:#c1cbd0;margin:.6em 0}article{margin:2em 0}
time,b{font-variant-numeric:tabular-nums;color:white;letter-spacing:.02em}
time{font-size:1.5em}span{font-size:.88em;color:#a3b7c3;margin-left:.8em}
.row,.pairs{display:grid;grid-template-columns:1fr 1fr;gap:1rem;align-items:center}
.row{grid-template-columns:1.1555fr 1fr}img,video{display:block;width:100%;height:auto}
@media(max-width:680px){.row,.pairs{grid-template-columns:1fr;gap:.5em}span{display:block;margin:0}}
</style><header><small>31.8° N　35.2° E　/　0030.04.07</small>
<h1>空と窓の光</h1><p>ユリウス暦の一日。時刻は地方平均太陽時です。空は光源の方位に合わせて構図を選び、室内の窓は南東146°に固定しました。画像を開くと原寸で確認できます。</p>
<nav><a href="#timing">一日の光</a>　<a href="#clouds">天気と星</a>　<a href="#motion">動画</a>　<a href="qa/angles.csv">角度の比較表</a>　<a href="qa/eight.csv">8時刻の値</a>　<a href="LIMITS.ja.md">制約</a></nav></header>
<h2 id="timing">一日の光</h2>"""
    captions=['月の高い夜','夜明け前','朝日','雲越しの光','正午','日の入り前','日没後','月夜']
    for r,label in zip(rows,captions,strict=True):
        stamp=r['local']
        lux=float(r['total_horizontal_lux'])
        angle=float(r['sun_alt_deg'])
        html+=f'''<article><h3><time>{stamp.replace("-",":")}</time>　{label}
<span>太陽高度 {angle:.1f}°　水平面 {lux:,.5g} lx　<a href="lights/{stamp}.hdr" download>全天 HDR</a>
　<a href="lights/{stamp}.json">光源値</a></span></h3><div class="row">'''
        html+=photo(f'sky/{stamp}.jpg',label+'の空')+photo(f'room/{stamp}.jpg',label+'の石室')
        html+='</div></article>'
    html+='<h2 id="clouds">天気と星</h2><div class="pairs">'
    for k,a in zip(TYPES,['薄い筋雲','積雲','層雲','遠い雨','ほこりの多い日','澄んだ日','星だけの夜　4月21日 00:12'],strict=True):
        html+='<section><h3>'+a+'</h3>'+photo(f'weather/{k[0]}.jpg',a)+'</section>'
    html+='</div><h2 id="motion">動画</h2><div class="pairs">'
    for k,a in [('clouds','雲の移動　4秒'),('midday','昼の3時間　8秒')]:
        html+=f'<section><h3>{a}</h3><video controls playsinline preload="metadata" src="motion/{k}.mp4"></video></section>'
    return html+'''</div><p>いずれも24 fps、音声なし。昼の減光は太陽の輪郭を保つ演出です。</p>
<p><a href="CHECKS.ja.md">検査記録</a>　<a href="SOURCES.ja.md">出典と利用条件</a></p></html>'''


def check_light(stamp):
    base=ROOT/'lights'/stamp
    info=json.loads(base.with_suffix('.json').read_text())
    assert info['dome']==stamp+'.hdr' and not info['dome_disks']
    raw=subprocess.check_output(['ffmpeg','-v','error','-threads','1','-i',str(base.with_suffix('.hdr')),
        '-pix_fmt','gbrpf32le','-threads','1','-f','rawvideo','-'])
    rgb=np.frombuffer(raw,'<f4').reshape(3,512,1024)[[2,0,1]].transpose(1,2,0)
    assert np.isfinite(rgb).all() and rgb.min()>=0
    error=abs(float(illuminate(rgb)@Y)/info['diffuse_horizontal_lux']-1)
    assert error<.01
    return error


def main():
    with open('qa/eight.csv') as f:
        rows=list(csv.DictReader(f))
    assert [r['local'] for r in rows]==[stamp for stamp,_,_ in HOURS]
    entries={'index.html':gallery(rows).encode()}
    def include(path,name=None):
        path=Path(path)
        entries[name or str(path)]=path.read_bytes()
    def picture(path,size):
        include(ROOT/path,path)
        with Image.open(io.BytesIO(entries[path])) as im:
            assert im.size==size
            im.verify()
    errors=[]
    for stamp,_,_ in HOURS:
        errors.append(check_light(stamp))
        picture(f'sky/{stamp}.jpg',(1920,1080))
        picture(f'room/{stamp}.jpg',(1920,1248))
        for ext in ('hdr','json'):
            item=f'lights/{stamp}.{ext}'
            include(ROOT/item,item)
    print('Peak HDR diffuse error',max(errors))
    for kind,*_ in TYPES:
        picture(f'weather/{kind}.jpg',(1920,1080))
    for item in ('clouds','midday'):
        for ext in ('mp4','csv'):
            name=f'motion/{item}.{ext}'
            include(ROOT/name,name)
    for doc in ('CHECKS.ja.md','LIMITS.ja.md','SOURCES.ja.md','直し方.md','README.md'):
        if doc=='README.md':
            entries[doc]=Path(doc).read_text().replace('preview/sky-v1.zip','index.html').encode()
        else:
            include(doc)
    for qa in ('angles.csv','eight.csv','video.json','clouds-decoded.csv','midday-decoded.csv'):
        include('qa/'+qa)
    data=io.BytesIO()
    with zipfile.ZipFile(data,'w') as z:
        for name,content in entries.items():
            z.writestr(zipfile.ZipInfo(name),content,compress_type=zipfile.ZIP_DEFLATED,compresslevel=8)
    with zipfile.ZipFile(data) as z:
        assert z.testzip() is None and len(z.namelist())==len(entries)
    out=Path('preview/sky-v1.zip')
    out.parent.mkdir(exist_ok=True)
    if data.tell()>25000000 or len(data.getvalue())>25000000:
        raise ValueError('Preview exceeds 25 MB')
    out.write_bytes(data.getvalue())
    print(len(entries),'files',out.stat().st_size,'bytes')


if __name__=='__main__':
    main()
