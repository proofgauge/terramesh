#!/usr/bin/env python3
"""Render an offline historical route plate and a 24 fps journey."""
import argparse,math,subprocess,json
from pathlib import Path
from PIL import Image,ImageDraw
import numpy as np
from terrain import Grid,texture,soft
from journey import Journey,get_spec
from plate import THEMES,Typeset,roads,surround,furniture,circle

FPS=24
ZOOM=1.097


def light(draw,xy,u,on):
    x,y=xy
    # Concentric paint washes with bounded, monotonic intensity.
    for r,color,a in [(36,(255,153,18),25),(28,(255,150,16),39),(22,(255,206,55),61),(16,(255,230,74),85)]:
        circle(draw,xy,r*u,color+(round(a*on),))


def boat(d,xy,tangent,u):
    # A billowing square sail, mast, pennant, hull and two wake strokes.
    x,y=xy
    dx,dy=tangent
    flip=1 if dx>=0 else -1
    def p(i,k):return x+u*i*flip,y+k*u
    dark='#34241d'
    def poly(v,col):
        a=[p(*t) for t in v]
        d.polygon(a,col)
        d.line(a+[a[0]],dark,round(1.7*u),joint='curve')
    for side in (-1,1):
        d.line([(x-dx*3*u,y-dy*3*u),(x-(dx*29+side*dy*7)*u,y-(dy*29-side*dx*7)*u)],'#f6f4cd',round(u*2))
    poly([(-22,-8),(-13,-4),(12,-4),(25,-10),(15,0),(-15,0)],'#c77638')
    d.line([p(0,-5),p(0,-39)],dark,round(2.5*u))
    poly([(0,-39),(-14,-34),(0,-32)],'#e7762f')
    poly([(-14,-31),(12,-31),(17,-25),(19,-17),(16,-9),(-12,-10),(-9,-19),(-10,-26)],'#ffefc2')
    poly([(3,-32),(5,-18),(4,-10),(10,-10),(11,-20),(9,-31)],'#c36b3e')


def decorations(im,g,types,travel,day,style):
    d=ImageDraw.Draw(im,'RGBA')
    j=types.j
    u=g.w/1440
    bg,fg,gold,base,body,edge=THEMES[style]
    q=j.prefix(travel)
    for name,when in zip(j.names,j.days):
        if name not in types.mark:continue
        on=soft(when-.04*j.duration,when+.009*j.duration,day)
        light(d,types.mark[name][:2],u,on)
    if len(q)>1:
        pts=list(map(tuple,q))
        for w,col in [(13,edge),(10,base),(5,body)]:
            d.line(pts,col,round(w*u),joint='curve')
    # Direction markers tied to geography, with a gradual reveal.
    for at in np.linspace(.14,.86,max(2,round(j.distance[-1]*g.density/(u*235)))):
        distance=j.distance[-1]*at
        x,y=j.at(distance)
        if any(math.hypot(x-X,y-Y)<u*47 for X,Y,_ in types.mark.values()):continue
        cover=soft(distance,distance+24*u/g.density,travel)
        if cover<=0:continue
        direction=j.direction(distance,13*u/g.density)
        dx,dy=direction*u
        for length,col in [(15,edge),(12,base)]:
            r=length*cover
            d.polygon([(x+dx*.86*r,y+dy*.86*r),(x+r*(-dx+.81*dy),y+r*(-dy-.81*dx)),
                       (x-dx*.55*r,y-dy*.55*r),(x+r*(-dx-.81*dy),y+r*(-dy+.81*dx))],col)
    for n,(x,y,r) in types.mark.items():
        prop=(x,y)
        station=n in j.names
        if station:
            on=soft(j.days[j.names.index(n)]-.04*j.duration,j.days[j.names.index(n)]+.009*j.duration,day)
            color=tuple(np.rint([106+149*on,47+183*on,22+89*on]).astype(int))
            circle(d,prop,r,'#562114','#fff0bd',round(2.5*u))
            circle(d,prop,r*.56,color)
            if n==j.names[-1]:circle(d,prop,r*.225,'#7d3013')
        else:
            circle(d,prop,r,'#492b1d','#fff5cf',round(2*u))
    xy=q[-1]
    if j.mode=='ship':
        shrink=min(1,.17+.83*soft(0,.035*j.duration,min(day,j.duration-day)))
        if shrink>.17:
            boat(d,xy,j.direction(travel,25*u/g.density),u*shrink*1.08)
    elif 0<day<j.duration:
        r=10*u*soft(0,.021*j.duration,min(day,j.duration-day))
        circle(d,xy,r,'#ffe691',base,round(2*u))


class Atlas:
    def __init__(self,spec,style,width=1440):
        self.width=width
        year=spec['year']
        if year==0 or year<-2000 or year>900:raise ValueError('years from 2000 BCE to 900 CE, no year zero')
        if width<720 or width>1920 or width%2:raise ValueError('map width must be even, 720 to 1920')
        w=max(2160,round(width*1.5))
        g=Grid(spec['box'],w,year)
        if g.h*g.w>9300000:raise ValueError('lower --width for a tall box')
        self.g=g
        self.j=Journey(spec,g)
        self.style=style
        self.types=Typeset(g,self.j,ZOOM)
        self.resize(width)
        self.base=texture(g,style)
        roads(self.base,g,style)
        self.types.print(self.base,style)

    def resize(self,width):
        self.width=width
        self.height=round(width*self.g.h/self.g.w/2)*2
        self.plate,self.pos=surround((width,self.height),self.style,self.j,self.g.year)

    def frame(self,t):
        g=self.g
        day,travel=self.j.progress(t)
        image=self.base.copy()
        decorations(image,g,self.types,travel,day,self.style)
        step=soft(0,1,t)
        zoom=1+(ZOOM-1)*step
        dx=g.w*(1-1/zoom)/2
        dy=g.h*(1-1/zoom)/2
        # One transform, with fractional source coordinates throughout.
        view=image.resize((self.width,self.height),Image.Resampling.LANCZOS,
                          box=(dx,dy,g.w-dx,g.h-dy))
        compass,scale=furniture(self.width,self.height,self.style,self.width/g.km,zoom)
        view.paste(compass,(0,0),compass)
        view.paste(scale,(0,self.height-scale.height),scale)
        im=self.plate.copy()
        im.paste(view,self.pos)
        return im

    def video(self,target,seconds,crf=19):
        frames=round(FPS*seconds)
        if frames<2:raise ValueError('duration is too short')
        cmd=['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pixel_format','rgb24','-video_size',
             '%dx%d'%self.plate.size,'-framerate',str(FPS),'-i','pipe:0','-c:v','libx264','-threads','3',
             '-preset','medium','-crf',str(crf),'-pix_fmt','yuv420p','-movflags','+faststart',str(target)]
        with subprocess.Popen(cmd,stdin=subprocess.PIPE) as task:
            try:
                for i in range(frames):task.stdin.write(self.frame(i/(frames-1)).tobytes())
            finally:task.stdin.close()
            if task.wait():raise RuntimeError('ffmpeg encoding failed')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--box',nargs=4,type=float,metavar=('W','S','E','N'))
    p.add_argument('--year',type=int)
    p.add_argument('--route',required=True,type=Path)
    p.add_argument('--style',choices=THEMES,default='relief')
    p.add_argument('--seconds',type=float,default=6)
    p.add_argument('--width',type=int,default=1440)
    p.add_argument('--still',action='store_true')
    p.add_argument('directory',type=Path)
    a=p.parse_args()
    spec=get_spec(a.route)
    if a.box is not None:spec['box']=a.box
    if a.year is not None:spec['year']=a.year
    atlas=Atlas(spec,a.style,a.width)
    a.directory.mkdir(parents=True,exist_ok=True)
    atlas.frame(1).save(a.directory/'atlas.png')
    (a.directory/'spec.json').write_text(json.dumps(spec,indent=2)+'\n')
    if not a.still:atlas.video(a.directory/'atlas.mp4',a.seconds)


if __name__=='__main__':main()
