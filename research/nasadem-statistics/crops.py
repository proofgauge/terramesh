from pathlib import Path
import subprocess,json,hashlib,numpy as np
from PIL import Image
p=Path(__file__).resolve().parent
src=p/'source.tif';assert hashlib.sha256(src.read_bytes()).hexdigest()=='5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21'
lon=35+19/60+17.9/3600;lat=31+39/60+57.5/3600
dx=8000/255.;N=384
rows=[]
for name,y in [('central',lat),('south-holdout',lat-.10),('north-holdout',lat+.10)]:
 result=subprocess.run(['gdaltransform','-s_srs','EPSG:4326','-t_srs','EPSG:32636'],input=f'{lon:.12f} {y:.12f}\n',text=True,capture_output=True,check=True)
 x,yutm,_=map(float,result.stdout.strip().split());half=N*dx/2
 extent=[x-half,yutm-half,x+half,yutm+half]
 path=p/(name+'-384.tif');assert not path.exists()
 args=['gdalwarp','-q','-s_srs','EPSG:4326','-t_srs','EPSG:32636','-te',*[f'{z:.9f}' for z in extent],'-ts',str(N),str(N),'-r','bilinear','-srcnodata','-32768','-dstnodata','-32768','-ot','Float32','-of','GTiff','-co','COMPRESS=DEFLATE',str(src),str(path)]
 subprocess.run(args,check=True)
 z=np.asarray(Image.open(path),dtype=np.float32);assert z.shape==(N,N) and np.isfinite(z).all()
 center=z[64:320,64:320];np.save(p/(name+'-384.npy'),z);np.save(p/(name+'-256.npy'),center)
 d=dict(name=name,lon_deg=lon,lat_deg=y,center_utm_m=[x,yutm],bounds_utm_m=extent,pitch_m=dx,wide_shape=list(z.shape),inner_shape=list(center.shape),wide_invalid=int(np.sum(z==-32768)),inner_invalid=int(np.sum(center==-32768)),minmax_wide=[float(z[z!=-32768].min()),float(z[z!=-32768].max())],minmax_inner=[float(center[center!=-32768].min()),float(center[center!=-32768].max())],wide_sha256=hashlib.sha256((p/(name+'-384.npy')).read_bytes()).hexdigest(),inner_sha256=hashlib.sha256((p/(name+'-256.npy')).read_bytes()).hexdigest())
 rows.append(d); print(d)
(p/'crops.json').write_text(json.dumps(rows,indent=2))
