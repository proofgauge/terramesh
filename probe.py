from water import *
def cases():
    return [('river',{}),('sea',{'wind':7}),('lake',{}),('vessel',{}),('rain',{}),('wade',{}),
        ('jar',dict(style='jar')),('cup',dict(style='cup')),('calm',dict(wind=.35))]
def get(label,opts):
    k=label if label in KINDS else 'sea' if label=='calm' else 'vessel'
    return Water(k,**opts)
if __name__=='__main__':
    import sys
    d=HERE/'work/probe';d.mkdir(exist_ok=True,parents=True)
    for label,extra in cases():
        if len(sys.argv)>1 and label not in sys.argv:continue
        for tag,args in [('day',{}),('dusk',dict(dusk=True)),('near',dict(close=True))]:
            w=get(label,dict(**extra,**args))
            start=time.perf_counter()
            v=w.frame(1.928 if label=='wade' else .68,576)
            print(label,tag,round(time.perf_counter()-start,2),round((v[:,:,3]>0).mean(),2),flush=True)
            Image.fromarray(v[:,:,:3]).save(d/f'{label}-{tag}.jpg',quality=95)
