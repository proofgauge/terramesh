"""Render the seven plates and four short films into a local review directory."""
from pathlib import Path
from atlas import Atlas,get_spec,THEMES
import argparse
ROOT=Path(__file__).resolve().parent
FOLDER=ROOT/'review'
MOVIES={2:'relief',3:'aerial',5:'aerial',6:'parchment'}
ROUTES=sorted((ROOT/'routes').glob('*.json'))


def render(n):
    FOLDER.mkdir(parents=True,exist_ok=True)
    file=ROUTES[n-1]
    for style in THEMES:
        key=file.stem+'-'+style
        print(key,flush=True)
        a=Atlas(get_spec(file),style,1440)
        a.frame(1.).save(FOLDER/(key+'.jpg'),quality=93,subsampling=0,optimize=True)
        if MOVIES.get(n)==style:
            a.resize(1152)
            a.video(FOLDER/(key+'.mp4'),6,crf=18)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plates',nargs='*',type=int,choices=range(1,8))
    for number in p.parse_args().plates or range(1,8):render(number)
