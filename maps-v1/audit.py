"""Verify the atlas without network access. Generates a Markdown test sheet."""
import json,subprocess
from itertools import combinations
from pathlib import Path
import numpy as np
from PIL import Image
from atlas import Grid,Journey,Typeset,ZOOM,FPS,get_spec,soft
from terrain import layer,read
from history import cities,lakes,CORRIDORS,zones
from journey import km
from controls import PEAKS,TOWNS
from examples import ROOT,FOLDER,MOVIES,ROUTES,THEMES
from plate import intersects,surround


def geometry(n):
    file=ROUTES[n-1] if n else ROOT/'route.json'
    spec=get_spec(file)
    g=Grid(spec['box'],2160,spec['year'])
    j=Journey(spec,g)
    return g,j,Typeset(g,j,ZOOM)


def xy(g,px,width,t):
    h=round(width*g.h/g.w/2)*2
    zoom=1+(ZOOM-1)*soft(0,1,t)
    return (np.asarray(px)/(g.w,g.h)-.5)*zoom*(width,h)+(.5*width,.5*h)


def measurements():
    report=['# 位置と再生の検査','','## 都市','',
        '最終静止画の地図部分は横 1440 px。枠を除いた左上を原点とし、点の中心を最寄りの整数画素に丸めてから投影を逆算した。距離は半径 6371 km の球での大円距離。参照点は Wikidata の P625。古い市域の中心や港の位置とは異なる場合がある。','',
        '|図|都市|資料|参照経度|参照緯度|x, y|逆算経度|逆算緯度|差 km|','|---|---|---|---:|---:|---|---:|---:|---:|']
    plates={i:geometry(i) for i in range(1,8)}
    for i,n,ref,x,y in TOWNS:
        g,j,types=plates[i]
        assert n in [t[0] for t in types.labels]
        h=round(g.h/3)*2
        pt=types.mark[n][:2]
        a,b=np.rint(xy(g,pt,1440,1)).astype(int)
        p,q=g.inverse((a-720)*1.5/ZOOM+1080,(b-h/2)*g.h/h/ZOOM+g.h/2)
        dist=km((p,q),(x,y))
        assert dist<2,(i,n,dist)
        report.append(f'|{i}|{n}|[{ref}](https://www.wikidata.org/wiki/{ref})|{x:.6f}|{y:.6f}|{a}, {b}|{p:.6f}|{q:.6f}|{dist:.3f}|')
    report.extend(['','## 山の高さ','',
        '資料は同じく P625、P2044 の一点。比較するのは各点から半径 3 km 以内の GMTED2010 の 7.5 秒角平均セルの最高値。高い順に並べた。山頂そのものの測量値とは一致しない。広域図の色や陰影はさらに出力解像度に応じて標本化する。','',
        '|山|資料|経度|緯度|公表 m|格子 m|差 m|','|---|---|---:|---:|---:|---:|---:|'])
    expected=[]
    measured=[]
    for name,ref,x,y,height in sorted(PEAKS,key=lambda t:-t[-1]):
        z,(w,_,_,t),res=layer(ref)
        assert res==480
        lat=t-1/7200-(np.arange(z.shape[0])+.5)/res
        lon=w-1/7200+(np.arange(z.shape[1])+.5)/res
        r=111.195*np.hypot((lon-x)[None,:]*np.cos(np.deg2rad(y)),(lat-y)[:,None])
        peak=z[r<=3].max().item()
        measured.append(peak)
        expected.append(height)
        report.append(f'|{name}|[{ref}](https://www.wikidata.org/wiki/{ref})|{x:.6f}|{y:.6f}|{height}|{peak}|{peak-height:+.2f}|')
    assert min(-np.diff(measured))>0 and min(-np.diff(expected))>0
    report.extend(['','## 経路とラベル','',
        '出力時の文字の外接枠同士と、伸びきった線の通り道との重なりを検査。副次的な地名は収まらないときに省略する。地図の水域マスクに約 50 m 間隔で経路を照合し、船の出入りは市中心と船着き場のずれを両端それぞれ 2 km まで許容。0 は CLI 用の見本。','',
        '|図|経路 km|文字数（地名の件数）|重なり|両端を除く陸海の誤り|','|---|---:|---:|---:|---:|'])
    plates[0]=geometry(0)
    for i,(g,j,types) in plates.items():
        if i>0:
            for style in THEMES:
                with Image.open(FOLDER/(ROUTES[i-1].stem+'-'+style+'.jpg')) as picture:
                    plate,_=surround((1440,round(g.h/3)*2),style,j,g.year)
                    assert picture.size==plate.size
                    picture.verify()
        for a,b in combinations(types.labels,2):
            assert not intersects(a[-1],b[-1]),(a[0],b[0])
        assert all(not types.crosses(t[-1]) for t in types.labels)
        assert all(n in [t[0] for t in types.labels] for n in (j.names[0],j.names[-1]))
        d=np.linspace(0,j.distance[-1],1+int(np.ceil(j.distance[-1]*20)))
        x,y=[np.interp(d,j.distance,p) for p in j.path.T]
        wet=read('shorefine' if g.key=='valley' else 'shore',x,y)<.5
        z=read(g.key,x,y)
        gal,dead=lakes(g.year)
        wet|=(x>35.39)&(x<35.75)&(y>32.701)&(y<32.945)&(z<gal)
        wet|=(x>35.2)&(x<35.71)&(y>30.92)&(y<31.81)&(z<dead)
        bad=wet if j.mode=='foot' else (~wet&(d>2)&(d<j.distance[-1]-2))
        assert not bad.any(),(i,x[bad],y[bad])
        report.append(f'|{i}|{j.distance[-1]:.2f}|{len(types.labels)}|0|0|')
    assert 'Constantinople' not in cities(100) and 'Constantinople' in cities(650)
    assert 'Alexandria' not in cities(-600) and 'Alexandria' in cities(120)
    assert lakes(-480)!=lakes(30) and zones(650)!=zones(30)
    assert [n for a,b,n in CORRIDORS if a<=-480<=b]!=[n for a,b,n in CORRIDORS if a<=120<=b]
    basin=Grid([34.89,30.92,36.16,32.98],720,30)
    z=basin.heights()
    a=basin.water(z)
    basin.year=-480
    b=basin.water(z)
    assert np.any(a[1]!=b[1]) and np.any(a[2]!=b[2])
    # No reservoir polygons. The historical Nile is a line.
    nile=Grid([30.4,21.5,33.8,24.5],840,-600)
    assert not np.logical_or.reduce(nile.water(nile.heights())).any()
    return report


def motion(n):
    style=MOVIES[n]
    g,j,types=geometry(n)
    path=FOLDER/(ROUTES[n-1].stem+'-'+style+'.mp4')
    data=json.loads(subprocess.check_output(['ffprobe','-v','error','-select_streams','v:0','-show_entries',
                        'stream=width,height,r_frame_rate,duration:frame=best_effort_timestamp_time','-of','json',str(path)]))
    stream=data['streams'][0]
    times=np.array([float(q['best_effort_timestamp_time']) for q in data['frames']])
    assert len(times)==144 and np.max(abs(times-np.arange(144)/FPS))<.000002
    assert stream['r_frame_rate']=='24/1' and float(stream['duration'])==6
    width=1152
    h=round(width*g.h/g.w/2)*2
    board,pos=surround((width,h),style,j,g.year)
    assert (stream['width'],stream['height'])==board.size
    W,H=board.size
    labels=[t[-1] for t in types.labels if t[0] in [j.names[0],j.names[-1]]]
    fronts=[]
    levels=[]
    aligned=[]
    previous=None
    duplicate=0
    cmd=['ffmpeg','-v','error','-threads','1','-i',str(path),'-pix_fmt','gray','-f','rawvideo','pipe:1']
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as task:
        for i in range(len(times)):
            t=i/(len(times)-1)
            frame=np.frombuffer(task.stdout.read(W*H),np.uint8).reshape(H,W)
            levels.append(float(frame.mean()))
            if previous is not None and np.array_equal(frame,previous):duplicate+=1
            previous=frame
            _,distance=j.progress(t)
            fronts.append(xy(g,j.at(distance),width,t))
            im=Image.fromarray(frame)
            row=[]
            for box in labels:
                a,b=xy(g,box[:2],width,t)+pos
                c,d=xy(g,box[2:],width,t)+pos
                crop=im.resize((160,32),Image.Resampling.BICUBIC,box=(a,b,c,d))
                row.append(np.array(crop,dtype='f'))
            aligned.append(row)
        assert not task.stdout.read(1)
        assert task.wait()==0
    lettering=np.abs(np.diff(aligned,axis=0)).mean(axis=(2,3))
    brightness=abs(np.diff(levels))
    advance=np.linalg.norm(np.diff(fronts,axis=0),axis=1)
    result=f'|{n}|{len(times)}|{duplicate}|{advance.max():.3f}|{lettering.max():.3f}|{brightness.max():.3f}|'
    print(result,flush=True)
    assert advance.max()<.009*width and brightness.max()<2.55 and lettering.max()<12 and duplicate==0
    return result


def run():
    report=measurements()
    report.extend(['','## 動画','',
        '各 6 秒、24 fps。復号後の表示時刻と理想値のずれは 2 μs 未満。隣接フレームでまったく同じ輝度画像が続かないこと、先端の移動量が地図幅の 0.9% 未満であることを確認。発着地ごとにズームを逆算し、文字領域を 160 × 32 にそろえた隣接画像の平均絶対輝度差が 12/255 未満、画面平均の変動が 2.55/255 未満かを検査。各列は全区間で最大の値。視聴者が発着地を言い当てる試験は別に行う。','',
        '|図|枚数|重複|移動 px|地名の差 /255|画面の差 /255|','|---|---:|---:|---:|---:|---:|'])
    for n in MOVIES:report.append(motion(n))
    (ROOT/'検査.md').write_text('\n'.join(report)+'\n')
    print('verified')


if __name__=='__main__':run()
