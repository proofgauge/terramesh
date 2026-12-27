"""Rebuild all 13 default assets using the public command line."""
from pathlib import Path
import subprocess
import sys
from plant import HEIGHT, HERE

if __name__=='__main__':
    dest=Path('models')
    dest.mkdir(exist_ok=True)
    for name in HEIGHT:
        subprocess.run([sys.executable,HERE/'plant.py',name,dest/(name+'.glb')],check=True)
