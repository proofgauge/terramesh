"""Two five-second, 120-frame silent wind loops. Also audit unlit reverse areas."""
import os,sys,subprocess,json
from render import draw
from plant import HERE,binary
from compare import CASES
from statistics import mean

PACK=HERE/'out/album'
JOBS={
    'olive':('cutting',(.349,.001,.013,.549,1.861,.44,.42)),
    'reed':('branch',(.227,.01,1.904,1.101,2.94,.1,-.036))}
def movies():
    os.environ['MEASURE_REVERSE']='1'
    PACK.mkdir(parents=True,exist_ok=True)
    for kind,(mode,camera) in JOBS.items():
        # A child renderer writes one diagnostic for each frame.
        with (HERE/(kind+'-wind.log')).open('w') as log:
            saved=os.dup(2)
            try:
                os.dup2(log.fileno(),2)
                draw(kind,PACK/(kind+'.mp4'),mode=mode,camera=camera,width=960,height=540,
                     ss=3,atlas=2816,frames=120,step=4/120,crf=19)
            finally:
                os.dup2(saved,2)
                os.close(saved)

def values(text):
    return [[float(w.rstrip('%')) for w in (line.split()[3],line.split()[5])]
            for line in text.splitlines() if line.startswith('Laminal ')]

def audit():
    # Match the full-tree day view, taking 12 equally spaced samples over the cycle.
    _,mode,camera,_=CASES['3_olive']
    cmd=[binary('render'),'olive',300,5,'spring',7,0,3,0,0,0,mode,'day',757,470,2,2048,12,0,*camera,4/12]
    log=subprocess.run([str(x) for x in cmd],env=dict(os.environ,MEASURE_REVERSE='1'),check=True,
                       stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True).stderr
    tree=values(log)
    leaf=values((HERE/'olive-wind.log').read_text())
    assert len(tree)==12 and len(leaf)==120
    data={'columns':['back_percent','bright_back_percent'],'branch':leaf,'tree':tree}
    (HERE/'silver.json').write_text(json.dumps(data,indent=1)+'\n')
    for observations in (leaf,tree):
        for seq in zip(*observations):
            print(len(seq),'frames',round(min(seq),4),round(mean(seq),4),round(max(seq),4))
    assert all(5<=row[0]<=15 for row in leaf)
    assert all(5<=row[1]<=15 for row in tree)
if __name__=='__main__':
    if '--audit-only' not in sys.argv:movies()
    audit()
