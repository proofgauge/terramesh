"""Render linear combinations of direct light, skylight and leaf transmission."""
from pathlib import Path
import subprocess as sp
import numpy as np
from PIL import Image
import sys,csv
ROOT=Path(__file__).resolve().parent
VIEWS={
    'lane':([0,-11,1.65],[0,3,2.6],7.68),
    'near':([-.911,-4.038,1.45],[-3.006,.11,1.965],3.176),
    'tips':([-.586,-3.063,3.062],[-.926,-2.07,3.36],.652),
    'press':([-.111,9.611,1.377],[2.391,15.402,1.453],4.83),
    'fruit':([-.28,-2.703,2.592],[-.62,-1.71,2.89],.543),
    'hollow':([-3.19,-3.592,1.21],[-3.03,.19,.748],1.945),
    'whole':([13,-19,8.27],[0,5.021,2.36],16.92),
}
HOURS=['day','dusk','dawn','moon']
def render(time,key,width=1600,ss=3,count=1,atlas=3904):
    h=width*9//16
    eye,target,span=VIEWS[key]
    cmd=[str(ROOT/'work/grove'),time,*map(str,[width,h,ss,atlas,count,*eye,*target,span])]
    log=(ROOT/'work'/(key+'-'+time+'.log')).open('a')
    p=sp.Popen(cmd,stdout=sp.PIPE,stderr=log)
    for i in range(count):
        rgb=np.frombuffer(p.stdout.read(width*h*3),'u1').reshape(h,width,3)
        if i==0:mask=np.frombuffer(p.stdout.read(width*h),'u1').reshape(h,width)
        yield rgb,mask
    assert p.wait()==0
    log.close()

def stills(test=False):
    out=ROOT/'work'/('test' if test else 'stills')
    out.mkdir(exist_ok=True)
    with open(ROOT/('work/trial.csv' if test else 'lights.csv'),'w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('view hour tree_samples black_32_pct wood_mean upper_mean underside_mean shining_back_count'.split())
        for key in VIEWS:
            for hour in (HOURS if key in ['lane','near'] else ['day','moon']):
                for rgb,mask in render(hour,key,768 if test else 1600,2 if test else 3,1,1832 if test else 4480):
                    Image.fromarray(rgb).save(out/(key+'-'+hour+'.jpg'),quality=95,subsampling=0)
                    y=rgb @ np.array([.2126,.7152,.0722])
                    trees=y[mask>0]
                    pct=(trees<=32).mean()*100
                    row=[key,hour,len(trees),round(pct,4),*[round(y[mask==s].mean(),3) if (mask==s).any() else '' for s in (1,2,3)],int(((mask==3)&(y>122)).sum())]
                    print(*row,flush=True);w.writerow(row)
                    if hour=='moon' and key in ['lane','near']:assert pct<=30

def video(key,hour,width=768):
    dest=ROOT/'work'/(key+'-'+hour+'.mp4')
    cmd=['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size',f'{width}x{width*9//16}',
         '-framerate','24','-i','-','-an','-pix_fmt','yuv420p','-c:v','libx264','-crf','16','-preset','fast',
         '-threads','2','-movflags','+faststart',dest]
    writer=sp.Popen(cmd,stdin=sp.PIPE)
    for im,mask in render(hour,key,width,3,120,2688):
        writer.stdin.write(im.tobytes())
    writer.stdin.close()
    assert writer.wait()==0
    print(dest.name,dest.stat().st_size,flush=True)
if __name__=='__main__':
    if len(sys.argv)==3:video(sys.argv[1],sys.argv[2])
    else:stills('--test' in sys.argv)
