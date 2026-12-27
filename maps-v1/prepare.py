"""Recreate the local terrain subset from public-domain numeric data."""
import argparse,subprocess,hashlib,zipfile
from pathlib import Path
from PIL import Image
from controls import PEAKS
import numpy as np
ROOT=Path(__file__).resolve().parent
REMOTE='https://edcintl.cr.usgs.gov/downloads/sciweb1/shared/topo/downloads/GMTED/Global_tiles_GMTED'
COAST='https://naturalearth.s3.amazonaws.com/10m_physical/ne_10m_land.zip'
DATA=ROOT/'data'
Image.MAX_IMAGE_PIXELS=170_000_000
def main(folder):
    folder.mkdir(exist_ok=True,parents=True)
    DATA.mkdir(exist_ok=True)
    records=[]
    def get(url):
        path=folder/url.split('/')[-1]
        if not path.exists():
            temp=path.with_suffix('.part')
            subprocess.run(['curl','-fSL','--retry','3','-sS',url,'-o',str(temp)],check=True)
            temp.replace(path)
        with path.open('rb') as f:summary=hashlib.file_digest(f,'sha256').hexdigest()
        records.append(summary+'  '+path.name)
        print(path.name,summary[:12],flush=True)
        return path
    def window(s,w,res,extent):
        tag='E' if w>=0 else 'W'
        tif=get(f'{REMOTE}/{res}darcsec/mea/{tag}{abs(w):03d}/{s}N{abs(w):03d}{tag}_20101117_gmted_mea{res}.tif')
        k=36000//int(res)
        with Image.open(tif) as f:
            assert f.size==(30*k,20*k)
            assert abs(f.tag_v2[33922][3]-(w-1/7200))<1.e-7
            assert abs(f.tag_v2[33922][4]-(s+20-1/7200))<1.e-7
            x0,y0,x1,y1=extent
            b=((max(w,x0)-w)*k,(s+20-min(s+20,y1))*k,(min(w+30,x1)-w)*k,(s+20-max(s,y0))*k)
            return np.array(f.crop(b),dtype='<i2')
    base=(-12,17,60,50)
    small=(33,30,38,35)
    field=np.vstack([np.hstack([window(s,w,'300',base) for w in [-30,0,30]]) for s in [30,10]])
    fine=window(30,30,'075',small)
    for a,box,n,name in [(field,base,120,'region'),(fine,small,480,'valley')]:
        assert a.shape==((box[3]-box[1])*n,(box[2]-box[0])*n)
        assert a.min()>-500 and a.max()>1200
        np.savez_compressed(DATA/(name+'.npz'),z=a,box=box,density=n)
    # Keep equal-resolution windows for the summit comparisons.
    for w in (0,30):
        if w==0:
            tif=get(f'{REMOTE}/075darcsec/mea/E000/30N000E_20101117_gmted_mea075.tif')
        else:
            tif=folder/'30N030E_20101117_gmted_mea075.tif'
        with Image.open(tif) as f:
            assert f.size==(14400,9600)
            for _,key,x,y,_ in PEAKS:
                if not w<=x<w+30:continue
                i,j=int((50-1/7200-y)*480),int((x-w+1/7200)*480)
                z=np.array(f.crop((j-48,i-48,j+48,i+48)),dtype='<i2')
                box=w+(j-48)/480,50-(i+48)/480,w+(j+48)/480,50-(i-48)/480
                np.savez_compressed(DATA/(key+'.npz'),z=z,box=box,density=480)
    archive=get(COAST)
    raster=folder/'coast.tif'
    subprocess.run(['gdal_rasterize','-q','-burn','1','-ot','Byte','-of','GTiff',
                    '-te',*map(str,base),'-ts','17280','7920','/vsizip/'+str(archive.resolve())+'/ne_10m_land.shp',str(raster)],check=True)
    with Image.open(raster) as f:
        land=np.array(f)
    np.savez_compressed(DATA/'shore.npz',land=np.packbits(land,axis=1),box=base,density=240)
    detail=folder/'detail.tif'
    subprocess.run(['gdal_rasterize','-q','-burn','1','-ot','Byte','-of','GTiff',
                    '-te',*map(str,small),'-ts','9600','9600','/vsizip/'+str(archive.resolve())+'/ne_10m_land.shp',str(detail)],check=True)
    with Image.open(detail) as f:
        land=np.array(f)
    np.savez_compressed(DATA/'shorefine.npz',land=np.packbits(land,axis=1),box=small,density=1920)
    manifest=DATA/'SHA256SUMS'
    result='\n'.join(records)+'\n'
    if manifest.exists() and manifest.read_text()!=result:raise ValueError('Source data changed, check tile versions')
    manifest.write_text(result)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path,nargs='?',default=ROOT/'raw')
    main(p.parse_args().cache)
