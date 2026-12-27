"""Build one machine-readable descriptor per plant in the rest pose."""
import json
import math
from pathlib import Path

import numpy as np

from plant import HEIGHT, HERE, generate

WORDS={
    "olive":("オリーブ","オリーブの木 オリーブ園 かんらん olive grove"),
    "fig":("いちじく","いちじく 無花果 イチジク fig fruit tree"),
    "cypress":("糸杉","イトスギ 糸杉 並木 cypress tree"),
    "palm":("なつめやし","ナツメヤシ やし date palm"),
    "acacia":("アカシア","アカシア 荒れ野 acacia"),
    "poplar":("ポプラ","ポプラ はこやなぎ poplar"),
    "tamarisk":("ぎょりゅう","ギョリュウ 柳 tamarisk"),
    "grape":("ぶどう","ブドウ ぶどう園 つる 葡萄 grape vine vineyard"),
    "reed":("葦","よし アシ 葦原 水辺 reed reeds riverbank"),
    "thorn":("いばら","茨 とげ いばら thorn bramble"),
    "dry_grass":("枯れ草","枯草 枯れ草 乾草 dry grass straw"),
    "spring_grass":("春の草花","草地 春 草花 spring grass meadow"),
    "wheat":("麦","小麦 麦畑 麦の穂 wheat field ear"),
}
def vertices(raw):
    meshes,placements,_=raw
    for k,base,yaw,scale,wave in placements:
        p=meshes[k][0][:,:3]
        if not len(p):continue
        c,s=math.cos(yaw),math.sin(yaw)
        yield (p@np.array([[c,s,0],[-s,c,0],[0,0,1]]))*scale+base

def bounds(raw):
    lower,upper=[],[]
    width=0
    right=np.array([math.cos(.15),math.sin(.15),0])
    for p in vertices(raw):
        lower.append(p.min(0))
        upper.append(p.max(0))
        width=max(width,np.abs(p@right).max())
    return np.min(lower,0),np.max(upper,0),width

def describe(name):
    h=HEIGHT[name]
    ja,words=WORDS[name]
    data=generate(name,height=h)
    lower,upper,width=bounds(data)
    # Match the default 16:9 solo projection in src/render.cpp.
    span=max(h*1.26,width*2.43/(16/9))
    distance=span*3.31
    look=np.array([0.,0.,h*.489])
    direction=[math.sin(.15)*math.cos(.078),-math.cos(.15)*math.cos(.078),math.sin(.078)]
    eye=look+np.array(direction)*distance
    sun=np.array([-.72,-.41,.86])
    day=dict(eye=eye.tolist(),look=look.tolist(),lens=36*distance/(span*16/9),hour="day",says=ja+"の全体")
    call=f"generate('{name}', age=300, height={h}, season='spring', seed=7, lod='near', wind=3, origin=(0,0), direction=0)"
    return dict(name=name,kind='prop',ja=ja,words=words.split(),module="plant.py",call=call,
                world="bible",hours=["day","dusk","night"],size_m=(upper-lower).round(6).tolist(),
                views=[day],light=dict(sun=(sun/np.linalg.norm(sun)).tolist()),
                never=["歩ける地形や座席として使わない","個別の樹木の実測資料にしない"],
                **{"from":"Procedural. Repository terms inherited from delivery-plants-v2. See SOURCES.md."})

if __name__=='__main__':
    assert set(HEIGHT)==set(WORDS)
    for name in HEIGHT:
        (HERE/(name+'.part.json')).write_text(json.dumps(describe(name),indent=2,ensure_ascii=False)+'\n')
