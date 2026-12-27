"""Geometric checks in metres on exported triangles, independent of floor interpolation."""
import ast,csv,json,importlib,math,subprocess
import numpy as np
from build import ROOT,MODELS,MATS
from place import decode,mesh,paths

def rows(path):
    with open(ROOT/path) as f:return list(csv.DictReader(f))

def triangle_z(site,x,y):
    grid,faces=mesh(site)
    i=np.searchsorted(grid[0,:,0],x,side='right')-1
    j=np.searchsorted(grid[:,0,1],y,side='right')-1
    start=2*(j*(grid.shape[1]-1)+i)
    for tri in grid.reshape(-1,3)[faces[start:start+2]].astype(float):
        bc=np.linalg.solve(np.vstack((tri[:,:2].T,np.ones(3))),[x,y,1])
        if min(bc)>-1e-7:return bc @ tri[:,2]
    raise ValueError('Uncovered ground')

def test_place(site):
    card=json.loads((ROOT/(site+'.part.json')).read_text())
    m=importlib.import_module(card['module'].removesuffix('.py'))
    expr=ast.parse(card['call'],mode='eval').body
    g=getattr(m,expr.func.id)(*map(ast.literal_eval,expr.args))
    assert g['files']==paths(site)
    for k in ('size_m','stand','light','views'):assert g[k]==card[k]
    assert 'seat' not in card
    fn=getattr(m,card['ground'].split('(')[0])
    assert fn is g['ground']
    solids=[]
    for p in g['files']:
        assert p.stat().st_size<30000000
        for name,v,indices in decode(p):
            assert np.isfinite(v).all() and all(t.max()<len(v) for t in indices.values())
            if name not in ['Surface','Current']:solids.append(v)
    solid=np.vstack(solids)
    proxy=np.array([[i,j,0] for i in [-.078,.133] for j in [-.106,.106]]+[[0,0,.91],[0,0,1.70]])
    for x,y,angle in card['stand']:
        z=fn(x,y)
        a=math.radians(angle)
        c,s=math.cos(a),math.sin(a)
        body=proxy @ np.array([[c,s,0],[-s,c,0],[0,0,1]])+[x,y,z]
        assert np.isclose(body[-1,2]-z,1.7) and (site=='outer' or z>.21)
        delta=max(abs(triangle_z(site,u,v)-w) for u,v,w in body[:4])
        close=solid[((solid[:,0]-x)**2+(solid[:,1]-y)**2<.36**2)]
        assert not np.any((close[:,2]>z+.045)&(close[:,2]<z+1.795))
        assert delta<.01
        print(site,'stand',x,y,round(delta*1000,4),'mm')
    targets=[(3,'Soil')] if site=='outer' else [(0,'Water'),(1,'Water'),(1,'Fruit'),(1,'Serpent'),(2,'Water')]
    for (mode,target),cam in zip(targets,card['views'],strict=True):
        args=[mode,640,1,1,1,*cam['eye'],*cam['look'],cam['lens']]
        mat,dist=subprocess.check_output([ROOT/'work/view',*map(str,args)]).decode().split()
        assert int(mat)>=0 and MATS[int(mat)]==target and float(dist)>.1
        print(site,'view',target,dist)
    grass=rows('work/'+site+'-plants.csv')
    for cols in [('seed',),('x_m','y_m')]:
        assert len({tuple(r[c] for c in cols) for r in grass})==len(grass)>500
    print(site,len(grass),'clumps')

def measures():
    grid=mesh('inner')[0]
    for y,expected in [(9,1),(3,1),(0,1),(-10,4),(-16,4),(-20,4),(-24,4)]:
        line=grid[np.argmin(abs(grid[:,0,1]-y))]
        assert sum(np.diff(np.r_[0,line[:,2]<0,0])==1)==expected
    ts=rows('trees.csv')
    assert len(ts)==len({r['seed'] for r in ts})==52
    assert len({(r['x_m'],r['y_m']) for r in ts})==len(ts)
    kinds={r['species'] for r in ts}
    assert kinds==set('fig plane pomegranate date olive almond'.split())
    for kind in sorted(kinds):
        n,f=[np.mean([int(r['foliage_vertices']) for r in ts if r['species']==kind and r['lod']==level]) for level in ['near','far']]
        print(kind,'vertices',n,round(f,1))
        assert n>f
    limits={'fig':(100,250),'plane':(100,250,80,200),'pomegranate':(25.4,76.2,8.46,25.4),
        'almond':(76.2,127,19.05,38.1),'olive':(50,110,8,20),'frond':(3000,6000),
        'pinna':(150,1000,10,63),'grass':(60,200,1.5,5),'thistle':(200,600,100,300)}
    obs=rows('inner-leaves.csv')+rows('outer-leaves.csv')
    assert {r['kind'] for r in obs}==limits.keys()
    for r in obs:
        lim=limits[r['kind']]
        for i,axis in enumerate(['length','width'][:len(lim)//2]):
            assert lim[2*i]<=float(r['min_'+axis+'_mm'])<=float(r['max_'+axis+'_mm'])<=lim[2*i+1]

if __name__=='__main__':
    for site in MODELS:test_place(site)
    measures()
    print('OK')
