from pathlib import Path
import sys
from video import check
path=Path(sys.argv[1] if len(sys.argv)>1 else 'out/album')
for key in ['olive','reed']:
    check(path/(key+'.mp4'),5)
