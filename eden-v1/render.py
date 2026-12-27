from views import *
import subprocess as sp
from PIL import Image
import sys,csv
def still(name,w,aa,out):
    p=sp.run(cmd(name,w,aa),stdout=sp.PIPE,stderr=sp.PIPE,check=True)
    _,setup,sec,rss=p.stderr.decode().split()
    im=Image.frombytes('RGB',(w,w*9//16),p.stdout)
    im.save(out/(name+'.jpg'),quality=94,subsampling=0)
    print(name,sec,flush=True)
    return [name,w,aa,setup,sec,round(int(rss)/1024,3)]

def movie(name,w=640):
    target=ROOT/'work'/(name+'.mp4')
    with (ROOT/'work'/(name+'.log')).open('w') as log:
        p=sp.Popen(cmd(name,w,2,120),stdout=sp.PIPE,stderr=log)
        args=['ffmpeg','-v','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size',f'{w}x{w*9//16}',
              '-framerate','24','-i','-','-an','-pix_fmt','yuv420p','-c:v','libx264','-crf','16','-preset','fast',
              '-threads','2','-movflags','+faststart',target]
        sp.run(args,stdin=p.stdout,check=True)
        p.stdout.close()
        assert p.wait()==0
    print(name,target.stat().st_size,flush=True)
if __name__=='__main__':
    draft='--draft' in sys.argv
    keys=[k for k in sys.argv[1:] if not k.startswith('--')]
    if '--motion' in sys.argv:
        for k in keys or ['first','fruit','cool','field']:movie(k)
    else:
        out=ROOT/'work'/('proof' if draft else 'stills')
        out.mkdir(exist_ok=True)
        rows=[still(k,768 if draft else 1536,1 if draft else 4,out) for k in keys or SHOTS]
        if not keys and not draft:
            with open(ROOT/'performance.csv','w') as f:
                w=csv.writer(f,lineterminator='\n')
                w.writerow('shot width samples setup_s frame_s max_rss_MiB'.split());w.writerows(rows)
