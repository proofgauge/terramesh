"""Collect media and a timed offline reading check into a portable ZIP."""
from zipfile import ZipFile,ZIP_STORED
import json
from examples import ROOT,FOLDER,ROUTES,MOVIES,THEMES,get_spec
from audit import run

HTML="""<!doctype html>
<html lang="ja"><meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>旅の地図を5秒見る</title>
<style>
body{background:#142425;color:#f4ecd2;font:17px/1.7 system-ui;text-align:center;margin:1em auto;max-width:1050px}
button{background:#edcb7b;color:#172629;border:0;padding:10px 22px;font:bold 18px system-ui;border-radius:5px}
button:disabled{opacity:.55}img{max-height:76vh;max-width:100%}p{margin:.5em}
</style>
<h2>どこから、どこへ？</h2>
<p id="status">地図を5秒見たら、出発地と到着地を順に声に出してください。</p>
<img id="map" hidden alt="旅の地図">
<p><button id="go">開始</button></p>
<script>
const items=ITEMS;
const b=document.querySelector('#go'),p=document.querySelector('#status'),m=document.querySelector('#map');
for(let i=items.length-1;i>0;i--){
 let k=Math.floor(Math.random()*(i+1));[items[k],items[i]]=[items[i],items[k]]
}
let n=0;
function show(){
 b.disabled=true;
 const route=items[n],which=Math.floor(Math.random()*3);
 m.onload=()=>{
   m.hidden=false;p.textContent=(n+1)+' / '+items.length;
   requestAnimationFrame(()=>setTimeout(()=>{
     m.hidden=true;b.disabled=false;p.textContent='出発地と到着地を順に答えてください。';
     b.textContent='答えを見る';
     b.onclick=()=>{
       p.textContent=route[1]+' → '+route[2];n++;
       if(n===items.length){b.hidden=true;return}
       b.textContent='次の地図';b.onclick=show
     }
   },5000))
 };
 m.onerror=()=>{p.textContent='ZIP 全体を展開してから開いてください。'};
 m.src=route[0][which]
}
b.onclick=show
</script></html>"""


def collect():
    target=ROOT/'preview'/'maps-v1.zip'
    target.parent.mkdir(exist_ok=True)
    items=[]
    with ZipFile(target,'w',compression=ZIP_STORED) as f:
        for n,file in enumerate(ROUTES,1):
            routes=get_spec(file)['stops']
            names=[]
            for style in THEMES:
                filename=file.stem+'-'+style+'.jpg'
                f.write(FOLDER/filename,filename)
                names.append(filename)
            items.append([names,routes[0]['city'],routes[-1]['city']])
            if n in MOVIES:
                name=file.stem+'-'+MOVIES[n]+'.mp4'
                f.write(FOLDER/name,name)
        f.writestr('five-seconds.html',HTML.replace('ITEMS',json.dumps(items)))
        for doc in ('検査.md','出典.md'):
            f.write(ROOT/doc,doc)
    with ZipFile(target) as z:
        assert z.testzip() is None
        assert len(z.namelist())==28
    print(target,target.stat().st_size)
    assert target.stat().st_size<=25000000


if __name__=='__main__':
    run()
    collect()
