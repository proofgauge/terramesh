"""Actual exported water clipped to the triangulated terrain (not a hydrology solver)."""
from collections import Counter
import numpy as np
import warnings
import pytest

from terramesh import PRESETS, generate_terrain
from terramesh.generator import _clip_water_triangles


def _water_faces(t):
    n=t.resolution
    return t.indices[2*(n-1)**2:-12*(n-1)]


def _expected_area(t):
    n=t.resolution
    v=t.positions[t.indices[:2*(n-1)**2]].astype(np.float64)
    y=np.sort(v[:,:,1],axis=1)
    a=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])[:,1]/2
    level=float(np.float32(t.water_level*t.relief_scale))
    result=np.zeros(len(y))
    for i,(lo,mid,hi) in enumerate(y):
        if lo>=level:continue
        if hi<=level:result[i]=1
        elif mid>=level:
            result[i]=(level-lo)/(mid-lo)*(level-lo)/(hi-lo)
        else:
            result[i]=1-(hi-level)/(hi-lo)*(hi-level)/(hi-mid)
    return np.sum(a*result)


def _land_at(t, xz):
    n=t.resolution
    grid=t.positions[:n*n].astype(np.float64).reshape(n,n,3)
    xc=grid[0,:,0];zc=grid[:,0,2];h=grid[:,:,1]
    x=xz[:,0];z=xz[:,1]
    c=np.clip(np.searchsorted(xc,x,side="right")-1,0,n-2)
    r=np.clip(np.searchsorted(zc,z,side="right")-1,0,n-2)
    u=(x-xc[c])/(xc[c+1]-xc[c]);v=(z-zc[r])/(zc[r+1]-zc[r])
    a=h[r,c];b=h[r,c+1];d=h[r+1,c];e=h[r+1,c+1]
    return np.where(u+v<=1,a+u*(b-a)+v*(d-a),e+(1-u)*(d-e)+(1-v)*(b-e))


@pytest.mark.parametrize("preset",list(PRESETS))
def test_actual_export_water_area_and_boundary(preset):
    t=generate_terrain(preset,resolution=32)
    faces=_water_faces(t)
    if not t.preset.has_water:
        assert len(faces)==0
        return
    level=float(np.float32(t.water_level*t.relief_scale))
    v=t.positions[faces].astype(np.float64)
    assert np.all(v[:,:,1]==level)
    assert np.all(t.normals[faces]==[0.,1.,0.])
    area2=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])[:,1]
    assert np.all(area2>0)
    assert abs(float(area2.sum()/2)-_expected_area(t))<2e-7
    # Reproject actual exported vertices and centroids to the independent
    # piecewise-linear heightfield; f32 shoreline rounding is limited.
    pts=np.concatenate([v.reshape(-1,3),v.mean(axis=1)])
    dry=_land_at(t,pts[:,[0,2]])-level
    assert float(dry.max())<=2e-6
    assert np.array_equal(np.unique(faces),np.arange(t.resolution**2,t.vertex_count-(12*t.resolution-3)))
    directed=Counter()
    for a,b,c in faces.tolist():
        for x,y in ((a,b),(b,c),(c,a)):directed[x,y]+=1
    assert max(directed.values())==1
    boundary=[(a,b) for a,b in directed if (b,a) not in directed]
    xy=t.positions[np.asarray(boundary)].astype(np.float64).mean(axis=1)
    on_border=np.isclose(np.abs(xy[:,0]),1,atol=1e-7)|np.isclose(np.abs(xy[:,2]),1,atol=1e-7)
    # No internal open edge away from the true shoreline.
    assert np.all(on_border | (np.abs(_land_at(t,xy[:,[0,2]])-level)<=2e-6))


def test_water_disabled_and_zero_area_equality():
    t=generate_terrain("archipelago-atoll",resolution=48,water_level=0.)
    assert len(_water_faces(t))==0
    pos=np.array([[0,1,0],[0,1,1],[1,1,0]],np.float32);tri=np.array([[0,1,2]],np.uint32)
    color=np.ones((3,3),np.float32)
    p,c,f=_clip_water_triangles(pos,tri,1.,color,np.ones(3,np.float32))
    assert not len(p) and not len(c) and not len(f)


def test_shared_edges_equality_and_uniform_color_at_shore():
    pos=np.array([[0,-1,0],[0,1,1],[1,1,0],[1,-1,1]],np.float32)
    tri=np.array([[0,1,2],[2,1,3]],np.uint32)
    color=np.zeros((4,3),np.float32);shallow=np.array([.1,.5,.9],np.float32)
    p,c,f=_clip_water_triangles(pos,tri,0,color,shallow)
    # Two separate wet corners, neither occupies the dry shared diagonal.
    assert len(f)==2
    assert len(np.unique(p,axis=0))==len(p)
    assert np.count_nonzero(np.all(c==shallow,axis=1))==4
    # Now a shared wet/dry edge; both clipped triangles share identical intersection.
    pos[1,1]=-1;pos[3,1]=1
    p,c,f=_clip_water_triangles(pos,tri,0,color,shallow)
    j=np.flatnonzero(np.all(p==[.5,0,.5],axis=1))
    assert len(j)==1 and np.count_nonzero(f==j[0])>=2
    assert np.array_equal(c[j[0]],shallow)
    # An exact-level shared endpoint is a single logical grid vertex.
    pos[2,1]=0
    p,c,f=_clip_water_triangles(pos,tri,0,color,shallow)
    assert np.count_nonzero(np.all(p==[1.,0.,0.],axis=1))==1
    assert np.all(np.cross(p[f][:,1]-p[f][:,0],p[f][:,2]-p[f][:,0])[:,1]>0)

def test_water_clip_fails_closed_even_if_all_faces_wet_or_empty():
    p=np.array([[0,-1,0],[0,-1,1],[1,-1,0]],np.float32)
    f=np.array([[0,1,2]],np.uint32)
    c=np.full((3,3),.2,np.float32);sh=np.full(3,.5,np.float32)
    badpos=p.copy();badpos[0,0]=np.nan
    badcolor=c.copy();badcolor[0,0]=np.inf
    for args in (
        (p,np.array([[-1,1,2]]),0.,c,sh),
        (p,np.array([[0,2,1]]),0.,c,sh),
        (p,np.array([[0,1,1]]),0.,c,sh),
        (p,np.array([[0,1,3]]),0.,c,sh),
        (badpos,f,0.,c,sh),(p,f,float("nan"),c,sh),(p,f,float("inf"),c,sh),
        (p,f,0.,badcolor,sh),(p,f,0.,c,sh[:2]),(p,f,0.,c.astype(complex),sh),
        (p,f,float(np.finfo(np.float32).max)*2,c,sh),
        (np.ma.array(p,mask=False),f,0.,c,sh),
        (p,f,np.ma.array(0.,mask=True),c,sh),
        (p,f,0.,np.ma.array(c,mask=False),sh),
    ):
        with warnings.catch_warnings(record=True) as messages:
            warnings.simplefilter("always")
            with pytest.raises(ValueError):
                _clip_water_triangles(*args)
            assert not messages
