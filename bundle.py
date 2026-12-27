"""Package a self-contained, offline gallery from gallery.py outputs."""
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile
from PIL import Image
from plant import HEIGHT

PACK=Path('out/pack')
PREVIEW=Path('preview')
DEST=Path('out/delivery')
NAMES=['オリーブ','イチジク','イトスギ','ナツメヤシ','アカシア','ポプラ','タマリスク',
       'ブドウ','アシ','イバラ','枯れ草','春草と小さな花','小麦']
LABELS=['Olea europaea','Ficus carica','Cupressus sempervirens','Phoenix dactylifera',
        'Vachellia tortilis','Populus nigra','Tamarix ramosissima','Vitis vinifera',
        'Phragmites australis','Rubus ulmifolius','Hordeum murinum','Lolium perenne + Papaver rhoeas',
        'Triticum aestivum']


def index():
    entries=[]
    for i,((key,h),name,latin) in enumerate(zip(HEIGHT.items(),NAMES,LABELS),1):
        entries.append(f'<article><h3>{i:02d}　{name}<small>{latin}　{h:g} m</small></h3><div class="pair">')
        for view,caption in [('near','近景'),('far','遠景')]:
            src=f'{view}/{key}.webp'
            entries.append(f'<figure><a href="{src}"><img loading="lazy" src="{src}" '
                           f'alt="{name}の{caption}"></a><figcaption>{caption}　{key}</figcaption></figure>')
        entries.append('</div></article>')
    template=Path('preview_template.html').read_text(encoding='utf-8')
    return template.replace('<!-- SPECIMENS -->','\n'.join(entries))


def bundle():
    PREVIEW.mkdir(exist_ok=True)
    (DEST/'wind').mkdir(exist_ok=True,parents=True)
    files=[]
    for view in ('near','far'):
        (DEST/view).mkdir(exist_ok=True)
        files.extend([view+'/'+s+'.webp' for s in HEIGHT])
    files.extend([f+'.webp' for f in ['ages','trees','herbs','light','trunk','shapes']])
    for path in files:
        shutil.copyfile(PACK/path,DEST/path)
    for light in ['day','dusk','moon']:
        path=light+'.jpg'
        with Image.open(PACK/path) as img:
            assert img.size==(1920,1080)
            img.save(DEST/path,quality=91,subsampling=2,optimize=True)
        files.append(path)
    for kind,crf in [('olive',19),('palm',21),('wheat',22)]:
        path='wind/'+kind+'.mp4'
        subprocess.run(['ffmpeg','-v','error','-y','-i',PACK/path,'-map_metadata','-1',
                        '-an','-c:v','libx264','-crf',str(crf),'-preset','slow','-pix_fmt','yuv420p',
                        '-movflags','+faststart',DEST/path],check=True)
        files.append(path)
    subprocess.run([sys.executable,'tests/video.py',*sorted((DEST/'wind').glob('*.mp4'))],check=True)
    for path in ('SOURCES.md','LIMITS.md','CHECKS.md'):
        shutil.copyfile(path,DEST/path)
        files.append(path)
    (DEST/'index.html').write_text(index(),encoding='utf-8')
    files.insert(0,'index.html')
    for path in files:
        if path.endswith(('.jpg','.webp')):
            with Image.open(DEST/path) as img:
                img.load()
    target=PREVIEW/'plants-v1.zip'
    with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name in files:
            z.write(DEST/name,name)
    with zipfile.ZipFile(target) as z:
        assert z.testzip() is None and len(z.namelist())==42
    size=target.stat().st_size
    print(f'{target}  {size:,} bytes')
    assert size<=25_000_000
    for name,dest in [('day.jpg','grove.jpg'),('near/olive.webp','leaf.webp'),('trunk.webp','trunk.webp')]:
        shutil.copyfile(DEST/name,PREVIEW/dest)


if __name__=='__main__':
    bundle()
