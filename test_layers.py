"""Verify transfer and deterministic sampling for all eight emitters."""
from fire import *

def compose(data):
    v=data.astype('f')
    clear=1-v[...,15:16]
    c=(v[...,:3]+v[...,3:6]+v[...,6:9])*clear+v[...,9:12]+v[...,12:15]
    y=c*(2.51*c+.03)/(c*(2.43*c+.59)+.14)
    return np.rint(255*np.clip(y,0,1)**(1/2.2)).astype('B')

def run():
    for kind in KINDS:
        f=Fire(kind=kind,width=384)
        img,_,d=f.image(1.607,True)
        e=np.max(abs(compose(d.astype('f2')).astype('i2')-img))
        assert e<=1 and np.isfinite(d).all() and (d[...,15]>=0).all() and (d[...,15]<=1).all()
        if kind in ['coals','dust','incense']:assert not d[...,6:9].any()
        if kind=='coals':assert d[...,3:6].any()
        if kind=='dust':assert d[...,12:15].any()
        if kind in ('incense','oil-lamp','campfire'):assert d[...,15].max()>.001
        for dt in (.5,1.,2.,3.):
            assert not np.array_equal(f.image(1.607+dt)[0],img)
        assert np.array_equal(f.image(1.607)[0],img)
        print(kind,'reconstruction error',int(e))
    left=Fire(kind='torch',wind=-.29,width=384).image(1.71)[1]
    right=Fire(kind='torch',wind=.61,width=384).image(1.71)[1]
    assert left[4]<right[4]

if __name__=='__main__':run()
