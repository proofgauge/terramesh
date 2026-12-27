"""Type, collision tests, wood, margins, scale and painted decoration."""
from functools import lru_cache
import math,os
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from history import CORRIDORS,cities,zones
from journey import rounded
from terrain import soft

THEMES={
    'relief':('#28201c','#fce9c4','#edb875','#972e10','#ffcf62','#ffffd9'),
    'parchment':('#e5cb98','#3e261a','#855121','#711d14','#b0401a','#fff2bd'),
    'aerial':('#10272d','#fff7df','#ecbd76','#5e1f0b','#ff9b30','#fffbe2')}
FONT_ROOT=Path(os.getenv('ATLAS_FONTS','/usr/share/fonts/truetype/noto'))


@lru_cache(maxsize=120)
def font(size,weight='Regular',family='Serif'):
    return ImageFont.truetype(str(FONT_ROOT/('Noto'+family+'-'+weight+'.ttf')),int(round(size)))


def intersects(a,b):
    return a[2]>b[0] and a[3]>b[1] and a[0]<b[2] and a[1]<b[3]


def margin(a,d):
    x,y,X,Y=a
    return x-d,y-d,X+d,Y+d


def roads(im,g,style):
    draw=ImageDraw.Draw(im,'RGBA')
    w=g.w/1440
    sea,lake,salt=g.water(g.heights())
    wet=sea|lake|salt
    # Take small steps along each route, so dashes retain phase around corners.
    for first,last,nodes in CORRIDORS:
        if not first<=g.year<=last:continue
        pts=rounded([g.xy(*p) for p in nodes],.19)
        lengths=np.r_[0,np.cumsum(np.linalg.norm(np.diff(pts,axis=0),axis=1))]
        if not all((pts[:,j].min()<=v and pts[:,j].max()>=0) for j,v in enumerate([g.w,g.h])):continue
        for s in np.arange(0,lengths[-1],12*w):
            p=np.array([np.interp([s,s+6.9*w],lengths,v) for v in pts.T]).T
            x,y=map(int,p.mean(axis=0))
            if not (0<=x<g.w and 0<=y<g.h) or wet[y,x]:continue
            draw.line(list(map(tuple,p)),(253,217,152,153),max(1,round(3.8*w)))
            draw.line(list(map(tuple,p)),(89,38,20,177),max(1,round(1.84*w)))


def names(g):
    seas=[('Mediterranean Sea',14.2,33.85,3100,5100),
          ('Black Sea',35.75,43.03,730,2700),('Mediterranean Sea',30.98,32.55,545,1120),
          ('Ligurian Sea',8.15,42.75,670,1320),('Persian Gulf',49.93,29.46,586,1600),
          ('Dead Sea',35.526,31.646,35,102),('Sea of Galilee',35.60,32.74,59,129)]
    for title,x,y,lo,hi in seas:
        if lo<g.km<hi and g.in_view((x,y)):yield title,g.xy(x,y),True
    shifts={'Judaea':(35.17,31.65),'Galilee':(35.29,32.96),'Egypt':(29.8,30.04),
            'Italia':(10.85,44.284),'Gaul':(5.65,45.126),'Eastern Rome':(33.35,39.2),
            'Canaan':(35.58,32.02),'Babylonia':(45.20,33.95),'Persia':(51.9,32.19)}
    for title,(x,y,rx,ry),_ in zones(g.year):
        if title in shifts and g.km<2100:x,y=shifts[title]
        if g.in_view((x,y)) and rx*111>g.km*.076:yield title,g.xy(x,y),False


class Typeset:
    def __init__(self,g,j,zoom):
        self.g=g
        self.j=j
        self.w=u=g.w/1440
        self.mark={}
        self.labels=[]
        t=1-1/zoom
        self.rim=(g.w*t/2+15*u,g.h*t/2+15*u,g.w*(1-t/2)-15*u,g.h*(1-t/2)-15*u)
        self.obstacles=[(0,0,self.rim[0]+103*u,self.rim[1]+109*u),
                        (0,self.rim[3]-64*u,self.rim[0]+293*u,g.h)]
        samples=np.linspace(0,j.distance[-1],max(500,g.w))
        self.route=np.array([np.interp(samples,j.distance,p) for p in j.points.T])
        self.pad=(34 if j.mode=='ship' else 12)*u
        self.essential=[j.names[0],j.names[-1]]
        places=[p for p in cities(g.year).values() if g.in_view(p.xy)]
        places.sort(key=lambda p:(p.name not in self.essential,p.name not in j.names,-p.priority,p.name))
        for p in places:
            if p.name not in j.names:continue
            key=p.name in self.essential
            station=p.name in j.names
            x,y=g.xy(*p.xy)
            rr=(15 if key else 8.3 if station else 6.3)*u
            marker=(x-rr,y-rr,x+rr,y+rr)
            if not self.inside(marker) or any(intersects(marker,b) for b in self.obstacles) or (not station and self.crosses(marker)):
                if key:raise ValueError('leave room for the endpoint dots and compass inside --box')
                continue
            self.mark[p.name]=(x,y,rr)
            self.obstacles.append(margin(marker,4*u))
        for p in places:
            if p.name not in j.names:
                if len(self.mark)>=13:continue
                x,y=g.xy(*p.xy)
                rr=6.3*u
                marker=(x-rr,y-rr,x+rr,y+rr)
                if not self.inside(marker) or self.crosses(marker) or any(intersects(marker,b) for b in self.obstacles):continue
                if any(np.hypot(x-i,y-k)<52*u for i,k,_ in self.mark.values()):continue
                self.mark[p.name]=(x,y,rr)
                self.obstacles.append(margin(marker,4*u))
            if p.name not in self.mark:continue
            x,y,r=self.mark[p.name]
            key=p.name in self.essential
            station=p.name in j.names
            size=(43 if key else 32 if station else 30 if p.priority>=7 else 27)*u
            gap=(36*u if station and j.mode=='ship' else r+9*u)
            if not self.place(p.name,x,y,gap,size,'end' if key else 'town',station):
                if key:raise ValueError('no room for the endpoint name '+p.name+', adjust --box')
                if not station:self.mark.pop(p.name)
        for n,(x,y),sea in names(g):
            self.place(n if sea else ' '.join(n.upper()),x,y,0,(29 if sea else 25)*u,'sea' if sea else 'region',False)

    def inside(self,b):
        l,t,r,d=self.rim
        return b[0]>=l and b[1]>=t and b[2]<=r and b[3]<=d

    def crosses(self,b):
        x,y,X,Y=margin(b,self.pad)
        u,v=self.route
        return ((u>x)&(u<X)&(v>y)&(v<Y)).any()

    def place(self,n,x,y,gap,size,kind,station):
        style='Italic' if kind=='sea' else 'Regular' if kind=='region' else 'Bold'
        choices=[(1,0),(-1,0),(0,-1),(0,1),(1,-1),(-1,-1),(1,1),(-1,1)] if gap else [(0,0)]
        for shrink in ([1,.88,.77] if station else [1]):
            f=font(size*shrink,style)
            stroke=round((3.9 if kind=='end' else 2.7 if kind=='town' else 1.2)*self.w)
            l,t,r,b=f.getbbox(n,anchor='mm',stroke_width=stroke)
            for dx,dy in choices:
                X=round(x+dx*((r-l)/2+gap*(.96 if dy else 1))-(l+r)/2)
                Y=round(y+dy*((b-t)/2+gap*(.96 if dx else 1))-(b+t)/2)
                rect=(l+X,t+Y,r+X,b+Y)
                if not self.inside(rect) or self.crosses(rect) or any(intersects(rect,v) for v in self.obstacles):continue
                self.labels.append((n,(X,Y),kind,f,stroke,rect))
                self.obstacles.append(margin(rect,self.w*7.5))
                return True
        return False

    def print(self,im,style):
        d=ImageDraw.Draw(im,'RGBA')
        for n,(x,y),kind,f,s,rect in self.labels:
            ink,paper='#301a12','#fff2d3'
            if style=='aerial':ink,paper='#fffbe9','#14231c'
            if kind=='end' and style!='aerial':ink='#661e11'
            if kind in ('region','sea'):
                if style=='parchment':ink,paper=(64,50,32,195),(235,219,178,90)
                else:ink,paper=(255,244,211,211),(39,34,18,111)
            d.text((x,y),n,font=f,anchor='mm',fill=ink,stroke_width=s,stroke_fill=paper)


def circle(draw,pos,r,fill,outline=None,width=1):
    x,y=pos
    draw.ellipse((x-r,y-r,x+r,y+r),fill,outline,width)


def compass(d,x,y,k,fg,gold,back):
    def pt(r,a):
        return (x+math.sin(a)*r*k,y-math.cos(a)*r*k)
    circle(d,(x,y),37*k,back,gold,round(2*k))
    circle(d,(x,y),29*k,None,fg,round(k))
    for j in range(32):
        t=j*math.pi/16
        d.line([pt(31,t),pt(34.5,t)],gold,max(1,round(k)))
    for j in range(8):
        a=j*math.pi/4
        r=42 if j==0 else 34 if j%2==0 else 22
        left,right=pt(8,a-.506),pt(8,a+.506)
        d.polygon([(x,y),left,pt(r,a)],fg)
        d.polygon([(x,y),right,pt(r,a)],gold)
    circle(d,(x,y),3.8*k,back,fg,round(k))
    d.text((x,y-52*k),'N',anchor='mm',font=font(19*k,'Bold'),fill=fg,stroke_width=round(k*1.6),stroke_fill=back)


def surround(size,style,j,year):
    w,h=size
    u=w/1440
    edge=round([34,22,10][['relief','parchment','aerial'].index(style)]*u)
    title=round(110*u)
    extra=round(16*u) if style=='relief' else 0
    W=w+edge*2
    H=(h+title+2*edge+extra+1)//2*2
    bg,fg,gold,_,_,_=THEMES[style]
    plate=Image.new('RGB',(W,H),bg)
    rng=np.random.default_rng(4817)
    a,b=np.indices((H,W),dtype='f')
    if style=='relief':
        phase=a/u+.45*np.cos(.008*b/u)+np.sin(a*.031+b*.003)*1.8
        pat=9*np.cos(phase*.13)+3*np.sin(phase*.91)+4*np.sin(phase*1.8)+rng.normal(size=(H,W))*4
        pat*=(1-.56*a/H)
        wood=np.array([96,58,37])+(pat-25*a/H)[...,None]
        plate=Image.fromarray(np.clip(wood,0,255).astype('uint8'))
    elif style=='parchment':
        pat=(np.sin(.036*a/u+.8*np.sin(b*.025))*1.8+np.sin(.009*b/u)*3+rng.normal(size=(H,W))*4)
        pat-=27*np.exp(-np.minimum.reduce([a,H-a,b,W-b])/(u*9))
        plate=Image.fromarray(np.clip(np.array([225,206,160])+pat[...,None],0,255).astype('uint8'))
    d=ImageDraw.Draw(plate)
    if style=='relief':
        d.rectangle((edge+7*u,edge+8*u,W-edge+9*u,H-edge+9*u),'#311b12')
        d.rectangle((edge,edge,W-edge,H-edge),'#965233')
        for i in range(extra):
            col=tuple(max(0,v+int(6*np.cos(i*.8))) for v in (132,73,45))
            d.line([edge,h+title+edge+i,W-edge,h+title+edge+i],col)
        d.rectangle((edge-4*u,edge-4*u,W-edge,H-edge-extra),'#e9ae74')
    if style!='parchment':
        d.rectangle((edge,edge,W-edge-1,edge+title),bg)
    for dist in (2,6):
        if style=='aerial' and dist==6:continue
        d.rectangle((edge-dist*u,edge-dist*u,W-edge+dist*u-1,edge+title+h+dist*u-1),
                    outline=gold,width=max(1,round(u*(1 if dist==2 else 1.6))))
    d.line([(edge,edge+title-1),(W-edge-1,edge+title-1)],gold,round(3*u))
    y=edge+title/2
    x=edge+30*u
    size=55*u
    f=font(size,'Bold')
    # Both endpoints remain visible for the full duration.
    first,last=j.names[0],j.names[-1]
    info=f'{j.duration:g} '+('day' if j.duration==1 else 'days')
    era=f'{abs(year)} '+('CE' if year>0 else 'BCE')
    ef=font(36*u,'Bold')
    ii=font(36*u,'Regular')
    space=max(184*u,ef.getlength(era)+27*u)
    while f.getlength(first)+f.getlength(last)>w-226*u-space-ii.getlength(info):
        size-=1
        f=font(size,'Bold')
    d.text((x,y),first,anchor='lm',fill=fg,font=f)
    x+=f.getlength(first)+53*u
    d.line([(x-28*u,y),(x+26*u,y)],gold,round(4*u))
    d.polygon([(x+29*u,y),(x+7*u,y-12*u),(x+12*u,y),(x+7*u,y+12*u)],gold)
    d.text((x+51*u,y),last,anchor='lm',fill=fg,font=f)
    r=W-edge-28*u
    d.text((r,y-u),era,anchor='rm',font=ef,fill=gold)
    d.line([(r-space,y-26*u),(r-space,y+26*u)],gold,max(1,round(u*1.6)))
    d.text((r-space-29*u,y),info,anchor='rm',font=ii,fill=fg)
    return plate,(edge,edge+title)


def furniture(width,height,style,density,zoom):
    u=width/1440
    bg,fg,gold,_,_,_=THEMES[style]
    k=2
    tile=Image.new('RGBA',(int(318*u*k),int(122*u*k)))
    d=ImageDraw.Draw(tile)
    compass(d,round(61*u*k),round(72*u*k),u*k,fg,gold,bg)
    scale=Image.new('RGBA',(int(296*u*k),int(55*u*k)))
    d=ImageDraw.Draw(scale)
    span=width*.104/density
    nice=max(p*10.**e for p in [1,2,5] for e in range(-5,6) if p*10.**e<=span)
    k*=u
    wide=nice*density*zoom/u
    d.rounded_rectangle((k*12,k*5,k*(wide+141),k*43),radius=4*k,fill=bg,outline=gold,width=max(1,round(k)))
    for i in range(4):
        d.rectangle((k*(26+i*wide/4),k*20,k*(26+(i+1)*wide/4),k*28),fg if i%2==0 else bg,fg,width=round(k))
    d.text(((wide+38)*k,23*k),f'{nice:g} km',font=font(23*k,'Bold'),anchor='lm',fill=fg)
    return tuple(im.resize((im.width//2,im.height//2),Image.Resampling.LANCZOS) for im in (tile,scale))
