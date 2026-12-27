"""Regenerate the botanical close-ups, full specimens and orchard plates."""
from pathlib import Path
from PIL import Image
from render import draw
from plant import HEIGHT

CLOSE={
'olive':('cutting',(.374,0,.245,.402,1.38,.44,.42)),
'fig':('cutting',(.204,-.17,.23,.43,1.46,.33,.86)),
'cypress':('cutting',(.03,.018,.34,.516,1.45,.27,.22)),
'palm':('branch',(-1.58,-1.4,6.98,3.33,7,.37,-.3)),
'acacia':('cutting',(.153,-.075,.207,.326,1.28,.23,.53)),
'poplar':('cutting',(.113,-.185,.245,.334,1.13,-.3,.64)),
'tamarisk':('cutting',(.009,.02,.199,.282,1.01,.69,-.1)),
'grape':('branch',(-.05,-.53,.87,.62,1.61,.31,-.149)),
'reed':('branch',(-.073,-.4,1.991,.574,1.96,.2,-.09)),
'thorn':('detail',(.27,-1.05,.466,.231,.591,-.24,-.53)),
'dry_grass':('detail',(.063,-.27,.3,.147,.46,.08,.11)),
'spring_grass':('detail',(-.052,-.12,.329,.167,.54,0,.24)),
'wheat':('branch',(.06,-.33,.725,.202,.75,0,-.233))}
MOVIES={
    'olive':dict(mode='branch',camera=(.02,-3.84,3.32,.56,1.58,.49,-.72),wind=3,crf=16),
    'palm':dict(mode='branch',camera=(-1.5,-1.41,7.85,4.25,7.5,.37,-.21),wind=5,light='dusk',crf=17),
    'wheat':dict(mode='wave',wind=3,direction=18,crf=18)}
OUT=Path('out/pack')


def contact(pics,dest,w,h,cols):
    combined=Image.new('RGB',(w*cols,h*((len(pics)+cols-1)//cols)),(202,198,185))
    for i,p in enumerate(pics):
        with Image.open(p) as im:
            combined.paste(im.resize((w,h),Image.Resampling.LANCZOS),(i%cols*w,i//cols*h))
    combined.save(dest,quality=94,subsampling=0)


def closeups(quick=False):
    paths=[]
    for kind,(mode,cam) in CLOSE.items():
        dest=OUT/'near'/(kind+'.webp')
        draw(kind,dest,mode=mode,width=640 if quick else 1440,height=480 if quick else 1080,
             ss=2 if quick else 3,atlas=1536 if quick else 3584,camera=cam)
        paths.append(dest)
    if quick:
        contact(paths,'out/cut.jpg',428,321,4)


def distant():
    for kind in HEIGHT:
        draw(kind,OUT/'far'/(kind+'.webp'),mode='solo',width=1280,height=960,
             ss=3,lod='far',atlas=3072)


def scale_proofs():
    for name,items in [('trees',list(HEIGHT)[:7]+['grape']),('herbs',list(HEIGHT)[7:])]:
        shots=[]
        for s in items:
            p=Path('out')/(s+'-scale.jpg')
            draw(s,p,mode='plate',width=960,height=800,ss=3,lod='medium')
            shots.append(p)
        contact(shots,OUT/(name+'.webp'),900,750,4 if name=='trees' else 3)
    black=[]
    ages=[]
    for n,s in enumerate(('palm','olive','cypress')):
        p=Path('out')/(s+'-black.jpg')
        draw(s,p,mode='silhouette',width=900,height=820,ss=3,lod='medium',wind=0)
        black.append(p)
        p=Path('out')/('age'+str(n)+'.jpg')
        draw('olive',p,age=[18,300,1000][n],width=900,height=820,ss=3,lod='medium')
        ages.append(p)
    contact(black,OUT/'shapes.webp',850,774,3)
    contact(ages,OUT/'ages.webp',850,774,3)
    draw('olive',OUT/'trunk.webp',mode='detail',width=1440,height=1080,ss=3,atlas=4096,
         camera=(0,-.6,1.34,2.23,5.96,-.42,.059),age=1000)


def orchard():
    for light in ('day','dusk','moon'):
        draw('olive',OUT/(light+'.jpg'),mode='grove',width=1920,height=1080,
             ss=2,atlas=4096,lod='auto',light=light)


def lights():
    paths=[]
    for s in list(HEIGHT)[:7]:
        for light in ('day','dusk','moon'):
            f=Path('out')/(s+'-'+light+'.jpg')
            draw(s,f,mode='landscape',light=light,lod='medium',ss=2,
                 width=640,height=496,atlas=2048)
            paths.append(f)
    contact(paths,OUT/'light.webp',580,450,3)


def movies():
    for kind,params in MOVIES.items():
        draw(kind,OUT/'wind'/(kind+'.mp4'),width=960,height=540,ss=4,atlas=3584,frames=96,**params)


if __name__=='__main__':
    closeups()
    distant()
    scale_proofs()
    orchard()
    lights()
    movies()
