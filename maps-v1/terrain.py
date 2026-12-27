"""Geographic sampling, historical water masks, pigments and topographic light."""
from functools import lru_cache
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np
from scipy.ndimage import map_coordinates,distance_transform_edt
from controls import PEAKS
from history import RIVERS,zones,lakes
ROOT=Path(__file__).resolve().parent
F=np.float32

def soft(a,b,t):
    q=np.clip((t-a)/(b-a),0,1)
    return q*q*(3-2*q)
def blend(src,dst,q):
    return src+(dst-src)*q[...,None]
def color(t,stops):
    keys,values=zip(*stops)
    return np.stack([np.interp(t,keys,p).astype('f') for p in zip(*values)],2)
def distance(mask):
    if mask.all():return np.full(mask.shape,2000.,'f')
    return distance_transform_edt(mask).astype('f')

@lru_cache(None)
def layer(key):
    with np.load(ROOT/'data'/(key+'.npz')) as f:
        z=np.unpackbits(f['land'],axis=1) if key.startswith('shore') else f['z']
        return z,f['box'],int(f['density'])

def read(key,xx,yy,order=1):
    z,(l,b,r,t),density=layer(key)
    offset=0 if key.startswith('shore') else 1/7200
    x,y=np.broadcast_arrays((xx-l+offset)*density-.5,(t-offset-yy)*density-.5)
    assert x.min()>-1.05 and x.max()<z.shape[1]+.05 and y.min()>-1.05 and y.max()<z.shape[0]+.05
    if order>1:
        # Restrict cubic coefficient computation to the visible DEM plus a guard.
        l=max(int(x.min())-14,0)
        t=max(int(y.min())-14,0)
        z=z[t:int(y.max())+16,l:int(x.max())+16]
        x=x-l
        y=y-t
    return map_coordinates(z,[y,x],output=F,order=order,mode='nearest')

class Grid:
    def __init__(self,box,width,year):
        self.w=width
        self.year=year
        self.box=box
        l,b,r,t=box
        if not (-12<=l<r<=60 and 17<=b<t<=50):raise ValueError('data window is 12W to 60E, 17N to 50N')
        self.k=np.cos(np.deg2rad((b+t)*.5))
        self.km=(r-l)*self.k*111.195
        self.h=round(width*.5*(t-b)/((r-l)*self.k))*2
        if not .285<self.h/width<2.4:raise ValueError('choose a less elongated window')
        self.x=(l+(r-l)*(np.arange(width,dtype='f')+.5)/width)[None,:]
        self.y=(t-(t-b)*(np.arange(self.h,dtype='f')+.5)/self.h)[:,None]
        self.density=width/self.km
        self.key='valley' if 33<=l and 38>=r and 30<=b and 35>=t else 'region'
    def xy(self,lon,lat):
        l,b,r,t=self.box
        return ((lon-l)/(r-l)*self.w,(t-lat)/(t-b)*self.h)
    def inverse(self,u,v):
        l,b,r,t=self.box
        return l+u/self.w*(r-l),t-v/self.h*(t-b)
    def in_view(self,xy):
        x,y=self.xy(*xy)
        return 0<=x<=self.w and 0<=y<=self.h
    def heights(self):
        x,y=self.x,self.y
        z=read(self.key,x,y,order=3 if self.w>(self.box[2]-self.box[0])*layer(self.key)[2]*1.2 else 1)
        if self.density<.78:
            # Area quadrature for the wide overview. Keep the summit contribution.
            step=1/(self.density*111.195)
            q=[z]+[read(self.key,x+dx*step/self.k,y+dy*step) for dx in (-.32,.32) for dy in (-.32,.32)]
            z=.62*np.mean(q,0)+.38*np.max(q,0)
        if self.key=='region':
            # Use the same 7.5 arcsec observations as in the summit table.
            # Blend on the 4–6 km annulus. No survey heights are burned in.
            for _,key,cx,cy,_ in PEAKS:
                dx=(x.ravel()-cx)*111.195*np.cos(np.deg2rad(cy))
                dy=(y.ravel()-cy)*111.195
                sx,sy=np.abs(dx)<6,np.abs(dy)<6
                if not (sx.any() and sy.any()):continue
                r=np.hypot(dx[sx][None,:],dy[sy][:,None])
                ix=np.ix_(sy,sx)
                q=read(key,x[:,sx],y[sy,:],order=3 if self.density>6 else 1)
                z[ix]+=soft(6,4,r)*(q-z[ix])
        return z
    def polygon(self,pts):
        a=Image.new('L',(self.w,self.h))
        ImageDraw.Draw(a).polygon([self.xy(*p) for p in pts],fill=1)
        return np.asarray(a,dtype=bool)
    def water(self,z):
        x,y=self.x,self.y
        sea=read('shorefine' if self.key=='valley' else 'shore',x,y)<.5
        # Remove artificial cuts at the isthmus. Ancient Nile mouths are drawn below.
        sea[(x>32.1)&(x<32.72)&(y<31.085)&(y>29.986)]=False
        # Tiber mouth and Gulf of Latmus before alluviation. The coast is approximate.
        sea|=self.polygon([(12.16,41.84),(12.30,41.779),(12.273,41.746),(12.34,41.687),(12.19,41.706)])
        sea|=self.polygon([(27.16,37.625),(27.30,37.61),(27.48,37.534),(27.39,37.49),(27.246,37.522),(27.17,37.478)])
        if self.year<450:
            sea|=self.polygon([(27.226,37.969),(27.353,37.951),(27.30,37.93),(27.232,37.923)])
        if self.year<-100:
            # A shallow embayment with a ragged alluvial margin.
            X=x-48.11+.18*(y-30.32)
            Y=y-30.22
            tide=.09*np.sin(47*X-14*Y)+.12*np.cos(12*X+29*Y)+.08*np.sin(87*Y-39*X)+.026*np.cos(121*X+133*Y)
            sea|=(((X+.08)/.52)**2+(Y/.45)**2+tide<1)|(((X-.27)/.42)**2+((Y+.27)/.35)**2+tide<1)
        if self.year<-600:
            sea|=self.polygon([(30.4,31.6),(30.75,31.20),(31.07,31.242),(31.42,31.31),(31.82,31.53)])
        gal,dead=lakes(self.year)
        lake=(x>35.39)&(x<35.75)&(y>32.701)&(y<32.945)&(z<gal)
        salt=(x>35.2)&(x<35.71)&(y>30.92)&(y<31.81)&(z<dead)
        # A shallow southern basin and Lisan peninsula, before the salt works.
        salt&=~((y<31.328)&(x>35.452)&(z>-405))
        # Residual Hula marsh lake. Heights are too quantized to resolve its shore.
        lake|=((x-35.61)/.023)**2+((y-33.069)/.031)**2<1
        # Selected natural lakes only. Never load present-day inland hydrography.
        for poly in [[(30.34,29.47),(30.46,29.51),(30.63,29.53),(30.77,29.55),(30.83,29.51),(30.80,29.46),
                      (30.71,29.43),(30.61,29.44),(30.54,29.42),(30.48,29.43),(30.38,29.415)],
                     [(6.14,46.19),(6.2,46.39),(6.74,46.51),(6.90,46.39),(6.80,46.37),(6.38,46.37)],
                     [(10.50,45.53),(10.82,45.91),(10.72,45.45),(10.60,45.44)],
                     [(43.00,38.85),(43.38,38.98),(43.28,38.54),(42.94,38.42),(42.32,38.46),(42.49,38.70)],
                     [(45.12,38.32),(45.61,38.19),(45.87,37.43),(45.47,36.98),(45.22,37.52)]]:
            lake|=self.polygon(poly)
        return sea,lake,salt
    def rivers(self):
        water=Image.new('L',(self.w,self.h))
        d=ImageDraw.Draw(water)
        for i,line in enumerate(RIVERS):
            if i==6 and self.year>650:continue
            if i==0 or i==1 or i==2 or i==3 or self.km>72:
                trail=np.array([self.xy(*q) for q in line])
                weight=[2.4,1.75,1.6,1.12][i] if i<4 else 1.13
                width=max(1,int(round(self.w/1320*weight)))
                # Increase meandering detail progressively along long reaches.
                new=[]
                for j,(a,b) in enumerate(zip(trail,trail[1:])):
                    dx,dy=b-a
                    length=np.hypot(dx,dy)
                    step=np.linspace(0.,1.,max(3,min(280,int(length*.71))))[:,None]
                    f=(np.sin(15*step+i+j)+.61*np.cos(33*step-2*j))*np.sin(np.pi*step)
                    reach=min(.041*length,2.3*self.density,6.)
                    new.extend(map(tuple,(a+(b-a)*step+f*np.array([-dy,dx])/max(length,1)*reach).tolist()))
                d.line(new,fill=255 if i<4 else 204,width=width,joint='curve')
        return np.asarray(water).astype('f')/255

def texture(grid,style):
    h,w=grid.h,grid.w
    rng=np.random.default_rng(817)
    def grain(scale):
        a=rng.standard_normal((int(h/scale)+2,int(w/scale)+2),dtype=F)
        return np.array(Image.fromarray(a).resize((w,h),Image.Resampling.BICUBIC))
    high=grain(1)
    dust=grain(4)
    fine=.5*dust+.28*grain(13)+.18*grain(31)+.12*grain(112)
    large=grain(243)
    x,y=grid.x,grid.y
    z=grid.heights()
    sea,lake,salt=grid.water(z)
    wet=sea|lake|salt
    river=grid.rivers()
    dry=~wet
    coast=distance(dry)
    depth=distance(wet)
    reach=distance(river<.4)
    z[sea]=0
    z[lake&(x>35.45)&(x<35.75)&(y>32.7)&(y<32.95)]=lakes(grid.year)[0]
    z[salt]=lakes(grid.year)[1]
    # The model has no dam reservoirs. Diffuse tones on alluvial plains follow the river.
    rock=z.copy()
    scale=np.clip(grid.km/235,.27,4.8)
    if grid.key=='valley' and grid.km<130:
        # Small pigment and relief tool marks, independent of the height table.
        rock=rock+(fine*1.6+.52*dust)*dry
    if style=='relief':
        interval=50 if grid.km<165 else 125 if grid.km<730 else 245
        rock=rock-interval*.093*np.sin(2*np.pi*rock/interval)
    def shade(skip):
        left=np.maximum(0,np.arange(w)-skip)
        right=np.minimum(w-1,np.arange(w)+skip)
        down=np.minimum(h-1,np.arange(h)+skip)
        up=np.maximum(0,np.arange(h)-skip)
        factor=grid.density**.61*(.012 if style=='relief' else .0085)/skip**.84
        u=(rock[:,right]-rock[:,left])*factor
        v=(rock[down]-rock[up])*factor
        normal=np.sqrt(1+u*u+v*v)
        return (.61*u+.46*v+.714)/normal,1-1/normal
    a,slope=shade(1)
    b,_=shade(5)
    c,_=shade(14)
    sunlight=(.49*a+.31*b+.2*c)
    riverbelt=np.exp(-(reach/(2.+grid.density*5.6))**1.68)
    grove=soft(28.5,38.5,y+large*.7)+.16*fine+.053*high
    coastbelt=np.exp(-coast/(grid.density*49+2))
    arid=soft(34.,29.8,y+.5*large+.28*fine)
    east=soft(37,44,x)
    growth=(grove+.4*coastbelt+soft(150,690,z)*.17-.6*east*soft(41,30,y)
            -.52*arid+.17*fine+.11*large)
    # Narrow intensively vegetated valley and distributaries in an arid country.
    delta=soft(.27,-.19,abs(x-31.28)-(y-30.06)*1.17+.092*fine+.019*high+.05*large)
    delta*=soft(30.12,30.47,y)*soft(31.68,31.25,y)
    growth=np.maximum(growth,riverbelt*(.85+.08*fine)+delta*(.61+.21*fine))
    growth*=1-.83*soft(1880,3310,z)
    growth=np.clip(growth,0,1)
    if style=='aerial':
        base=color(growth,[(0,(213,171,112)),(.22,(180,151,98)),(.54,(125,132,76)),(.83,(87,113,70)),(1,(49,87,63))])
        base=blend(base,F([133,123,100]),np.clip(slope*.56+soft(1390,2400,z)*.58,0,.91))
        base=blend(base,F([245,246,246]),soft(2550,3900,z+fine*190))
        base*=np.clip(.489+.714*sunlight,.21,1.35)[...,None]
        base+=(fine*11+large*4+high*3.7)[...,None]
        water=color(depth,[(0,(111,185,163)),(4,(54,134,145)),(16,(30,94,115)),(57,(14,65,96)),(152,(8,48,81))])
        water+=((large*3.6+fine*2.4+high*.95))[...,None]
        channel=F([47,132,143])
    elif style=='relief':
        base=color(z,[(-440,(149,125,82)),(-120,(195,146,91)),(30,(202,166,102)),(430,(195,136,81)),(890,(182,108,64)),(1700,(152,83,49)),(2970,(205,162,113)),(4000,(240,221,188))])
        base=blend(base,F([104,132,84]),growth*.617)
        yshadow=np.zeros((h,w),'f')
        # Directional relief casts a descending shadow across lower terraces.
        for step in (2,4,8,13,21,32):
            q=rock[:-step,:-step]-rock[step:,step:]-step*52/grid.density**.47
            yshadow[step:,step:]=np.maximum(yshadow[step:,step:],soft(0,95*scale,q))
        base*=np.clip(.56+.66*sunlight-yshadow*.298,.27,1.33)[...,None]
        base+=((fine*6+high*3.5+large*2.5)+13*np.exp(-coast/2.5))[...,None]
        water=color(depth,[(0,(83,78,55)),(3,(70,114,110)),(8,(106,167,153)),(36,(66,137,137)),(100,(39,101,115))])
        water+=(fine*3.6+2.1*high)[...,None]
        # Clay edge visible above the recessed sea.
        side=wet.copy()
        bias=max(2,round(grid.w/370))
        side[:bias]=False
        side[bias:]=dry[:-bias]&wet[bias:]
        water[side]=F([105,64,35])+np.minimum(depth[side,None]*2,15)+fine[side,None]*6
        top=dry.copy()
        top[-bias:]=False
        top[:-bias]=wet[bias:]&dry[:-bias]
        base[top]+=14
        channel=F([52,122,125])
    else:
        # Relief is engraved in bands interrupted by the fibre. The paper is generated.
        contour=45 if grid.km<135 else 109 if grid.km<690 else 249
        step=(z+fine*.025*contour)/contour
        spacing=np.abs((step+.5)%1-.5)
        line=soft(.082,.015,spacing)*soft(.003,.107,slope)
        hatch=soft(.53,0,sunlight)*soft(.42,.95,np.cos((x*grid.density*98+y*grid.density*64)*1.47+fine*.89))
        base=F([235,212,162])+(-line*37-hatch*37+(sunlight-.72)*33+large*4.1+fine*7+high*4.1)[...,None]
        base=blend(base,F([136,135,76]),growth*.218)
        water=color(depth,[(0,(85,69,42)),(1.8,(150,128,82)),(3,(140,151,117)),(10,(148,168,147)),(36,(169,185,165)),(90,(180,190,172))])
        water+=(large*4+fine*5+high*3.9-15*soft(20,0,depth)*(np.cos(1.55*depth+fine*.5)>.41))[...,None]
        ink=soft(2.3,.2,coast+.54*dust)
        base=blend(base,F([67,45,26]),.78*ink)
        water-=((.5+.5*np.cos(.68*depth+fine*.43))**8*soft(42,11,depth)*24.)[...,None]
        channel=F([74,99,85])
    colors=[F([195,96,47]),F([182,153,55]),F([79,120,108])]
    for title,(cx,cy,rx,ry),idx in zones(grid.year):
        dist=((x-cx)/rx)**2+((y-cy)/ry)**2
        alpha=soft(1.2,.22,dist)*(.122 if style=='aerial' else .215)
        base=blend(base,colors[idx],alpha)
    rgb=np.where(wet[...,None],water,base)
    rgb=blend(rgb,channel,river*(~wet)*.92)
    if style=='parchment':
        a=np.minimum(np.arange(h),np.arange(h)[::-1])[:,None]
        b=np.minimum(np.arange(w),np.arange(w)[::-1])[None,:]
        stain=soft(.07,.001,np.minimum(a,b)/w+.003*fine+.003*large)
        rgb-=(stain*(21+fine*7))[...,None]
    return Image.fromarray(np.uint8(np.clip(rgb,0,255)))
