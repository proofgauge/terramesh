"""Produce compact, static geometry for the three bank species from the plant generator."""
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,sys.argv[1])
import plant
store={}
for i,n in enumerate(('poplar','tamarisk','reed')):
    m,p,_=plant.generate(n,height=1,seed=14,lod='far',wind=0)
    mesh=[([],[]) for item in m]
    for j,(v,f) in enumerate(m):
        store[f'v{i}_{j}']=v[:,:9]
        store[f'f{i}_{j}']=f
    store['p'+str(i)]=np.asarray([[k,*o,a,z] for k,o,a,z,_ in p],dtype='f')
np.savez_compressed(Path(__file__).parent/'bank.npz',**store)
