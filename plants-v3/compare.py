"""Rebuild matched pairs using either set of plant headers with one lighting rig."""
from pathlib import Path
import os,subprocess,argparse
import render
from PIL import Image
from plant import HERE
CASES={
    '1_summer':('fig','detail',(0,0,2.361,5.53,18.5,.05,.001),'summer'),
    '1_reverse':('fig','cutting',(.134,-.151,.235,.502,1.36,.39,-.82),'spring'),
    '1_fig':('fig','cutting',(.197,-.16,.229,.473,1.46,.33,.86),'summer'),
    '1_fruit':('fig','cutting',(.276,-.275,.288,.253,.732,1.33,-.14),'summer'),
    '1_bark':('fig','detail',(-.053,0,.72,1.56,4.15,.159,.153),'summer'),
    '2_reed':('reed','branch',(.21,0,1.967,.948,3.56,.056,.033),'summer'),
    '2_bank':('reed','bank',(.081,0,1.04,2.774,5.43,.32,.133),'summer'),
    '3_olive':('olive','detail',(.08,0,2.52,6.91,19.55,.146,.068),'spring'),
    '3_leaf':('olive','cutting',(.349,.001,.013,.549,1.861,.44,.42),'spring'),
    '3_spray':('olive','cutting',(.331,.004,.069,.912,2.443,.34,.514),'spring'),
    '4_bark':('olive','branch',(-.148,-.021,.836,.698,2.35,-1.52,.121),'spring'),
    '4_base':('olive','branch',(-.079,0,.86,2.261,5.78,.681,.202),'spring'),
    '5_wheat':('wheat','branch',(.1,0,.54,1.113,2.84,.087,.104),'summer'),
    '5_field':('wheat','wave',(0,0,.85,1.02,2.86,.15,.042),'summer'),
    '5_ear':('wheat','branch',(.047,0,.791,.427,1.771,.269,.016),'summer'),
    '6_grass':('dry_grass','branch',(.0,-.023,.18,.532,1.21,.264,.087),'summer'),
    '7_cypress':('cypress','detail',(0,0,5.963,13.683,31,.15,.061),'spring'),
    '7_six':('cypress','detail',(0,0,2.997,6.71,19,.05,.017),'spring'),
    '7_nine':('cypress','detail',(0,0,4.53,10.114,25,.05,.017),'spring'),
    '7_tip':('cypress','branch',(0,0,10.86,2.982,6.91,.15,.03),'spring')}
def legacy_renderer(root):
    dest=HERE/'.build'/'old'
    dest.parent.mkdir(exist_ok=True)
    old=root/'src'
    cpp=old/'render.cpp'
    assert (old/'plant.hpp').exists()
    if not dest.exists() or max(p.stat().st_mtime for p in [cpp,*old.glob('*.hpp')])>dest.stat().st_mtime:
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off','-pthread',
                        '-I'+str(old),str(cpp),'-o',str(dest)],check=True)
    return dest
def compare(args):
    path=HERE/'out'/args.out
    dest=path/'pairs'
    dest.mkdir(parents=True,exist_ok=True)
    keys=args.cases or list(CASES)
    orig=render.binary
    for tag in (['v2','v3'] if not args.only else [args.only]):
        if tag=='v2':
            old=legacy_renderer(args.base)
            render.binary=lambda name:old
        else:render.binary=orig
        for key in keys:
            plant,mode,camera,season=CASES[key]
            w=round(args.height*({'1_bark':.91,'3_olive':1.61,'7_cypress':.45,'7_tip':.87,'7_six':.49,'7_nine':.49,'1_summer':1.609}.get(key,1.216)))
            render.draw(plant,path/tag/(key+'.png'),mode=mode,width=w,height=args.height,ss=args.ss,
                    size={'7_six':6,'7_nine':9}.get(key),seed={'7_six':15,'7_nine':93}.get(key,7),camera=camera,atlas=args.atlas,wind=0,light='day',season=season)
    for key in keys:
        both=[path/tag/(key+'.png') for tag in ('v2','v3')]
        if not all(p.exists() for p in both):continue
        a,b=map(Image.open,both)
        assert a.size==b.size
        im=Image.new('RGB',(a.width*2+4,a.height),'#fff')
        im.paste(a);im.paste(b,(a.width+4,0))
        im.save(dest/(key+'.jpg'),quality=93,subsampling=0,optimize=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--base',type=Path,default=HERE.parent/'base')
    p.add_argument('--only',choices=['v2','v3'])
    p.add_argument('--height',type=int,default=900)
    p.add_argument('--ss',type=int,default=3)
    p.add_argument('--atlas',type=int,default=3584)
    p.add_argument('--out',default='album')
    p.add_argument('cases',nargs='*')
    compare(p.parse_args())
