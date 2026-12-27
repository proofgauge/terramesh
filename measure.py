"""Rebuild the motion samples and test one-frame highlights in screen space."""
from probe import *
import sys
from hashlib import sha256
D=HERE/'work/show'
D.mkdir(parents=True,exist_ok=True)
VIEWS=['river','sea','wade','vessel','rain']
def movie(label,w,n,px,aa,write):
    name=D/(label+'.mp4')
    if write:
        ff=subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pix_fmt','rgb24','-s',f'{px}x{px*9//16}',
             '-r','24','-i','-','-an','-vcodec','libx264','-threads','2','-preset','fast','-crf','19',
             '-pix_fmt','yuv420p','-movflags','+faststart',str(name)],stdin=subprocess.PIPE)
    last=[];ratios=[];changes=[];area=[];seen=set()
    tic=time.perf_counter()
    for i in range(n):
        v=w.frame(i/24,px,aa)
        if write:ff.stdin.write(v[:,:,:3].tobytes())
        mask=v[:,:,3]>=128
        luma=((v[:,:,0].astype('i')*54+v[:,:,1].astype('i')*183+v[:,:,2].astype('i')*19+128)//256).astype('i2')
        area.append(int(mask.sum()))
        if last:
            changes.append(float(np.abs(luma-last[-1][0])[mask].mean()))
        if len(last)==2:
            b,m=last[-1]
            flash=m&(b>=192)&(b-np.maximum(last[0][0],luma)>=32)
            ratios.append(float(flash.sum()/m.sum()))
            last.pop(0)
        last.append((luma,mask))
        fingerprint=sha256((luma*mask).tobytes()).digest()
        assert fingerprint not in seen,'identical frame'
        seen.add(fingerprint)
        if i==23 or i==n-1:print(label,i+1,'peak %',round(100*max(ratios),4),'time',round(time.perf_counter()-tic,2),flush=True)
    if write:
        ff.stdin.close()
        assert ff.wait()==0
    data=dict(n=n,pixels=px,aa=aa,water_pixels_min=min(area),peak_percent=max(ratios)*100,
              minimum_step=min(changes),unique_frames=len(seen),peak_frame=int(np.argmax(ratios))+1)
    (HERE/'work'/(label+('-movie' if write else '-sample')+'.json')).write_text(json.dumps(data,indent=2))
    assert data['peak_percent']<=.5 and data['minimum_step']>0
def work(action,names):
    for label,extra in cases():
        if names and label not in names:continue
        if action=='sample':movie(label,get(label,extra),24,480,1,False)
        if action=='videos' and label in VIEWS:movie(label,get(label,extra),96,800,2,True)
        if action=='stills':
            for tag,opt in [('day',{}),('dusk',{'dusk':True}),('near',{'close':True})]:
                w=get(label,dict(**extra,**opt))
                im=w.frame(2.13 if label=='wade' else .518,1152,3)
                Image.fromarray(im[:,:,:3]).save(D/(label+'-'+tag+'.jpg'),quality=91,subsampling=0)
                print(label,tag,flush=True)
        if action=='bench':
            w=get(label,extra)
            tic=time.perf_counter();im=w.frame(.72,1920,1)
            dt=time.perf_counter()-tic
            assert im.shape==(1080,1920,4)
            (HERE/'work'/(label+'-time.json')).write_text(json.dumps(dict(seconds=dt)))
            print(label,dt,flush=True)
if __name__=='__main__':work(sys.argv[1],sys.argv[2:])
