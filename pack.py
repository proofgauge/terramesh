"""Collect render timings and validation data. Build a self-contained local gallery."""
from measure import D,VIEWS,cases,HERE
from zipfile import ZipFile, ZIP_DEFLATED
import json,html,re,subprocess
from PIL import Image

names=dict(river='下流の濁りと流木',sea='風のある日の波打ち際',lake='湖面とアシ',vessel='鉢と波紋',rain='雨と石畳',wade='立ち上がる人と後流',jar='つぼの口',cup='杯',calm='風の弱い海')
def get(name,suffix):return json.loads((HERE/'work'/f'{name}-{suffix}.json').read_text())
lines=['# 速度と連続性','',
  'Linux x86-64、CPU 4スレッド。時間は各条件で依存ライブラリの読み込みと静的地形の用意を済ませ、0.72秒時点で横1920・縦1080、空間サンプル1の frame を1回呼んだ実測。波の形状更新を含む。PNG圧縮、動画符号化、連番の保存は別。','',
  '| 条件 | 1920幅の1枚（秒） | 24コマ中の最大点灯率（%） | 96コマ中の最大点灯率（%） |',
  '|---|---:|---:|---:|']
files=[];report={}
for k,_ in cases():
    timing=get(k,'time')['seconds'];sample=get(k,'sample')
    assert sample['unique_frames']==sample['n']==24
    assert sample['peak_percent']<=.5 and sample['minimum_step']>0
    report[k]=dict(seconds1920=timing,sample=sample)
    value='対象外'
    if k in VIEWS:
        movie=get(k,'movie')
        assert movie['n']==movie['unique_frames']==96 and movie['peak_percent']<=.5
        p=D/(k+'.mp4')
        info=json.loads(subprocess.check_output(['ffprobe','-v','error','-count_frames','-show_streams',
                '-of','json',str(p)]))['streams']
        assert len(info)==1
        v=info[0]
        assert int(v['nb_read_frames'])==96 and v['r_frame_rate']=='24/1' and float(v['duration'])==4.
        assert (v['width'],v['height'])==(800,450)
        files.append(p.name)
        report[k]['video']=movie
        value='%.5f'%movie['peak_percent']
    lines.append(f"| {names[k]} | {timing:.3f} | {sample['peak_percent']:.5f} | {value} |")
lines.extend(['','## 方法','',
  '- measure.py で昼の見本9条件を各24コマ（480×270、空間サンプル1）、動画5本を各96コマ（800×450、空間サンプル2）で別に検査した。各コマは毎秒24コマの時刻から直接作り、動画の圧縮前の画素を使用した。',
  '- 水の被覆が半分以上の画素を母数とする。8ビット輝度が192以上で前後の両方より32階調以上明るい画素を一時的な点灯とした。3枚組を1コマずつずらして割合を測り、最大値が0.5%以内かを判定した。連続する明るい泡や空の反射は持続するので数えない。',
  '- 水面のマスクをかけた各フレームの輝度配列に完全な重複がないこと、隣接差がゼロにならないことも検査した。近い模様の周期性はコマを並べて別に確認した。水際と器の縁は2倍にして確認した。',
  '- FFmpeg で動画5本を最後まで読み、各96コマ・4秒・24 fps、音声なしを確認した。静止画は1152×648、空間サンプル3。地形、照度、時刻の異なる組み合わせすべてに対する保証ではない。',
  '- check_fields.py は照度、濁り、流速、種、風、揺れが反映されることと、各24コマの画像連番の復号値を検査する。高さの最大許容差0.013 mm、速度0.000246 m/s、線形色0.004、泡0.002、濡れマスクは完全一致。'])
(HERE/'CHECKS.md').write_text('\n'.join(lines)+'\n')
(HERE/'timings.json').write_text(json.dumps(report,indent=2)+'\n')
doc="""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>水面の見本</title>
<style>
body{font:16px/1.9 system-ui,sans-serif;background:#f2f1ea;margin:5vw auto;color:#182a33;width:90%;max-width:1460px}
article{border-top:1px solid #928e7c;margin-top:3em;padding-top:.6em}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(300px,100%),1fr));gap:1em}
h1,h2{font-family:serif;font-weight:500;letter-spacing:.13em}h1{font-size:clamp(2rem,6vw,4.5rem);margin:0}
figure{margin:0}img,video{width:100%;display:block;aspect-ratio:16/9}video{max-width:800px;margin-top:1.3em}
small,figcaption{font-size:.875rem;color:#41565c}p,li{max-width:54rem;color:#344951}
nav{display:flex;flex-wrap:wrap;gap:.4em 1.15em}a{color:#21505e;text-underline-offset:5px}
</style><small>ながれ・うねり・波紋</small><h1>水面の見本</h1><p>左から昼、夕方、近景。湖の昼は低い朝日です。画像は選ぶと原寸で開きます。動画は各4秒、毎秒24コマで、音声はありません。</p>"""
order=VIEWS+['lake','calm','jar','cup']
doc+='<nav>'+''.join(f'<a href="#{k}">{names[k]}</a>' for k in order)+'</nav>'
for k in order:
    doc+=f'<article id="{k}"><h2>{names[k]}</h2><main>'
    for t,word in [('day','朝' if k=='lake' else '昼'),('dusk','夕方'),('near','近景')]:
        name=k+'-'+t+'.jpg';files.append(name)
        with Image.open(D/name) as im:assert im.size==(1152,648);im.verify()
        doc+=f'<figure><a href="{name}"><img alt="{names[k]}　{word}" src="{name}"></a><figcaption>{word}</figcaption></figure>'
    doc+='</main>'
    if k in VIEWS:doc+=f'<video controls playsinline preload="metadata" src="{k}.mp4"></video>'
    doc+='</article>'
doc+='<article><h2>制約の大きい順</h2><ol>'
for s in (HERE/'LIMITS.md').read_text().splitlines():
    if s[:1].isdigit():doc+='<li>'+html.escape(s[3:])+'</li>'
doc+='</ol></article></html>'
out=HERE/'preview/water.zip'
with ZipFile(out,'w',ZIP_DEFLATED) as z:
    for f in files:z.write(D/f,f)
    for f in ['LIMITS.md','CHECKS.md']:z.write(HERE/f,f)
    z.writestr('index.html',doc)
with ZipFile(out) as z:
    assert z.testzip() is None and len(z.namelist())==35
    assert set(re.findall('src="([^"]+)"',doc))==set(files)
assert out.stat().st_size<=25000000
print(out.name,out.stat().st_size)
