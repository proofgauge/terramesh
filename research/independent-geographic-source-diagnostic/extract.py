from pathlib import Path
import hashlib,json,subprocess,numpy as np
from PIL import Image
p=Path(__file__).resolve().parent
s=p.parent/'terramesh-judea-dem-reference-private-20261225';src=s/'source.tif'
assert hashlib.sha256(src.read_bytes()).hexdigest()=='5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21'
lat=31.3457222;lon=35.1227222;N=65;dx=8000/255.
res=subprocess.run(['gdaltransform','-s_srs','EPSG:4326','-t_srs','EPSG:32636'],input=f'{lon:.10f} {lat:.10f}\n',text=True,capture_output=True,check=True)
x,y,_=map(float,res.stdout.strip().split());half=N*dx/2;extent=[x-half,y-half,x+half,y+half]
old=json.loads((s/'crops.json').read_text());gaps=[]
for a in old:
 b=a['bounds_utm_m'];gapx=max(b[0]-extent[2],extent[0]-b[2],0);gapy=max(b[1]-extent[3],extent[1]-b[3],0);gap=float(np.hypot(gapx,gapy));assert gap>8000;gaps.append({'old':a['name'],'disjoint_bbox_gap_m':gap})
out=p/'independent-site-65.tif';assert not out.exists()
subprocess.run(['gdalwarp','-q','-s_srs','EPSG:4326','-t_srs','EPSG:32636','-te',*[f'{z:.9f}' for z in extent],'-ts','65','65','-r','bilinear','-srcnodata','-32768','-dstnodata','-32768','-ot','Float32','-of','GTiff',str(src),str(out)],check=True)
z=np.asarray(Image.open(out),dtype=np.float32);assert z.shape==(65,65) and np.isfinite(z).all() and np.all(z!=-32768)
np.save(p/'independent-site-65.npy',z)
m={'geo_source':'exact fixed primary field coordinates DOI10.1002/ece3.71265, access 2026-12-25','lat':lat,'lon':lon,'grid_pitch_m':dx,'extent_utm_36n':extent,'old_bbox_clearance_m':gaps,'actual_source_resolution':list(z.shape),'invalid':0,'source_npy_sha256':hashlib.sha256((p/'independent-site-65.npy').read_bytes()).hexdigest(),'source_tif_sha256':hashlib.sha256(src.read_bytes()).hexdigest()}
(p/'extraction-evidence.json').write_text(json.dumps(m,indent=2)+'\n');print(m)
