"""Classify unseen binary masks by outline alone. No material or file-name input."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import numpy as np
from PIL import Image
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from render import draw


def identify(mask):
    y,x=np.nonzero(mask)
    aspect=(x.max()-x.min()+1)/(y.max()-y.min()+1)
    widths=mask.sum(axis=1)[y.min():y.max()+1]
    lower=np.median(widths[len(widths)//2:3*len(widths)//4])/widths.max()
    if aspect<.32:
        return 'cypress'
    if lower<.2:
        return 'palm'
    return 'olive'


if __name__=='__main__':
    total=0
    with TemporaryDirectory() as root:
        path=Path(root)/'mask.png'
        for seed in [11,17,23,41,79,109]:
            for name in ['olive','palm','cypress']:
                draw(name,path,mode='silhouette',width=480,height=384,ss=2,atlas=256,
                     lod='medium',wind=0,seed=seed)
                with Image.open(path) as img:
                    guess=identify(np.asarray(img.convert('L'))<128)
                assert guess==name,(name,seed,guess)
                total+=1
    print(f'{total} silhouettes identified. Geometric test only.')
