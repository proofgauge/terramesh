"""Offline image pairs, daylight and moonlight, with silent wind loops."""
from pathlib import Path
import zipfile,json,sys
from PIL import Image
from compare import CASES
from plant import HERE
sys.path.insert(0,str(HERE/'tests'))
from video import check

ROOT=HERE/'out/album'
labels=['夏のいちじく','下から見た葉脈','いちじくの葉','実と葉の付け根','なめらかな樹皮','葦の穂','水ぎわ',
        'オリーブの樹冠','対生の葉','垂れる房','樹皮とくぼみ','幹の裾と根','麦の茎','畑の風向き','小穂と芒',
        '乾いた草地','糸杉の全体','高さ6m','高さ9m','頂部の傾き']
assert len(labels)==len(CASES)
files=[]
html="""<!doctype html><html lang="ja"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>木と草の比較</title>
<style>
body{font:16px/1.5 system-ui;background:#131a17;color:#eeeadd;max-width:1400px;padding:2vw;margin:auto}
main{max-width:1120px;margin:auto}h2{font-size:1.1em;margin:2.4em 0 .4em}
img,video{display:block;width:100%;max-height:90vh;object-fit:contain}a{color:#c7d0b6}
p{margin:.45em 0}header{display:flex;justify-content:space-around;border-top:1px solid #837a62;padding:.45em}
</style><main><h1>木と草の比較</h1>
<p>各組の左は第2版、右は第3版。同じ視点と光で比べられます。画像を開くと原寸で確認できます。</p>
<p><a href="#garden">昼と月夜の園</a>　<a href="#wind">風の動き</a></p>
"""
def photo(file,label,both=False):
    global html
    url=file+'.jpg'
    files.append(url)
    with Image.open(ROOT/url) as img:
        assert img.height==(900 if both else 1080) and not img.getexif()
    html+='<h2>'+label+'</h2>'
    if both:html+='<header><span>v2</span><span>v3</span></header>'
    html+='<a href="'+url+'"><img src="'+url+'" alt="'+label+'" loading="lazy"></a>\n'
for key,title in zip(CASES,labels):
    photo('pairs/'+key,title,True)
html+='<section id="garden">'
photo('day','昼の園')
photo('moon','月夜の園')
html+='</section><section id="wind">'
for name,title in [('olive','オリーブの葉裏'),('reed','風下に傾く葦')]:
    file=name+'.mp4'
    files.append(file)
    check(ROOT/file,5)
    html+='<h2>'+title+'</h2><video controls muted playsinline loop preload="metadata" src="'+file+'"></video>'
html+='</section></main></html>'
(ROOT/'index.html').write_text(html)
files.append('index.html')
dest=HERE/'preview/plants-v3.zip'
dest.parent.mkdir(exist_ok=True)
with zipfile.ZipFile(dest,'w') as z:
    for file in files:
        info=zipfile.ZipInfo(file)
        info.compress_type=zipfile.ZIP_DEFLATED
        z.writestr(info,(ROOT/file).read_bytes())
with zipfile.ZipFile(dest) as z:
    assert z.testzip() is None and len(z.namelist())==len(files)
    for file in files:assert z.read(file)==(ROOT/file).read_bytes()
print(dest.name,len(files),'files',dest.stat().st_size,'bytes')
assert dest.stat().st_size<=25_000_000
