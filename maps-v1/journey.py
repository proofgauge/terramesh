"""Bounded turn rounding, spherical distances and journey-day clock."""
from pathlib import Path
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from history import cities
from terrain import soft


def km(a,b):
    dlon,dlat=np.radians(np.subtract(b,a)).T
    lat1=np.radians(np.asarray(a)[...,1])
    lat2=np.radians(np.asarray(b)[...,1])
    h=np.sin(dlat/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2)**2
    return 12742*np.arcsin(np.sqrt(h))


def rounded(line,weight=.145):
    if len(line)<3:return np.array(line)
    x=np.asarray(line)
    out=[x[0]]
    t=np.linspace(0,1,8)[:,None]
    for a,b,c in zip(x,x[1:],x[2:]):
        v=a-b
        u=c-b
        r=min(np.linalg.norm(u),np.linalg.norm(v))*weight
        q=b+v*r/max(1.e-9,np.linalg.norm(v))
        s=b+u*r/max(1.e-9,np.linalg.norm(u))
        out.extend((1-t)**2*q+2*(1-t)*t*b+t**2*s)
    return np.array(out+[x[-1]])


def get_spec(file):
    return json.loads(Path(file).read_text())


class Journey:
    def __init__(self,spec,grid):
        self.mode=spec['mode']
        assert self.mode in ('foot','ship')
        stations=cities(grid.year)
        stops=spec['stops']
        self.names=[s['city'] for s in stops]
        self.days=np.array([s['day'] for s in stops],float)
        if len(self.days)<2 or self.days[0]!=0 or not np.isfinite(self.days).all() or np.min(np.diff(self.days))<=0:
            raise ValueError('first day must be 0, then strictly increasing days')
        self.duration=float(self.days[-1])
        self.markers=[0]
        if not all(n in stations for n in self.names):
            raise ValueError(f'unknown or inactive city in {grid.year}: {set(self.names)-stations.keys()}')
        path=[stations[self.names[0]].xy]
        for s in stops[1:]:
            segment=[path[-1]]+s.get('via',[])+[stations[s['city']].xy]
            if not all(grid.in_view(p) for p in segment):raise ValueError('route outside box')
            if km(segment[1:],segment[:-1]).min()<.001:raise ValueError('duplicate waypoint')
            path.extend(rounded(segment)[1:])
            self.markers.append(len(path)-1)
        self.path=np.array(path)
        self.points=np.array([grid.xy(*p) for p in path])
        self.distance=np.r_[0,np.cumsum(km(self.path[:-1],self.path[1:]))]
        self.curve=PchipInterpolator(self.days,self.distance[self.markers])

    def progress(self,t):
        # Brief stationary endpoints, smooth ramp to a linear clock in the middle.
        u=np.clip((t-.045)/.86,0.,1.)
        a=.11
        r=min(u,1-u)
        q=(r*r/(2*a) if r<a else r-.5*a)/(1-a)
        day=(q if u<=.5 else 1-q)*self.duration
        travel=self.curve(day).item()
        return day,np.clip(travel,0,self.distance[-1])

    def prefix(self,length):
        pos=np.searchsorted(self.distance,length,side='left')
        return np.vstack([self.points[:pos],self.at(length)])

    def at(self,length):
        return np.array([np.interp(length,self.distance,p) for p in self.points.T])

    def direction(self,length,span):
        v=self.at(length+span)-self.at(length-span)
        return v/max(1.e-12,np.linalg.norm(v))
