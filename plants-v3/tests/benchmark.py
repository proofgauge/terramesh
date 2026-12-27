"""Compare fresh CLI invocations, including startup and animated GLB serialisation."""
from pathlib import Path
import os,sys,subprocess,tempfile,time,statistics,json

here=Path(__file__).resolve().parents[1]
models=['olive','fig','cypress','reed','dry_grass','wheat']
def run(other,n=7):
    assert other.resolve()!=here and (other/'plant.py').is_file()
    result={}
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def build(folder,name,target,season='spring'):
        start=time.perf_counter()
        subprocess.run([sys.executable,str(folder/'plant.py'),name,'--season',season,str(target)],
                        stdout=subprocess.DEVNULL,env=env,check=True)
        return time.perf_counter()-start
    with tempfile.TemporaryDirectory() as td:
        out=Path(td)/'test.glb'
        for root in (other,here):build(root,'olive',out)
        for name,season in [(m,'spring') for m in models]+[(m,'summer') for m in models]:
            samples=[[],[]]
            sizes=[0,0]
            for j in range(n):
                for i in ([0,1] if j%2==0 else [1,0]):
                    src=[other,here][i]
                    samples[i].append(build(src,name,out,season))
                    sizes[i]=out.stat().st_size
                    if j==0 and season=='spring':
                        assert out.read_bytes()==(src/'models'/(name+'.glb')).read_bytes(),(name,i)
            med=[statistics.median(s) for s in samples]
            row=dict(wall_seconds=samples,medians=med,bytes=sizes,time_ratio=med[1]/med[0],size_ratio=sizes[1]/sizes[0])
            result[name+'_'+season]=row
            print(name,season,*(round(k,5) for k in med),*sizes,round(row['time_ratio'],4),round(row['size_ratio'],4),flush=True)
    (here/'measurements.json').write_text(json.dumps(result,indent=2)+'\n')
    assert all(max(row['time_ratio'],row['size_ratio'])<=1.2 for row in result.values())
if __name__=='__main__':
    run(Path(sys.argv[1]).resolve())
