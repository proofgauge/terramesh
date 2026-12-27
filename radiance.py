"""Photometric daylight, linear HDR output and fixed-noise display mapping."""
import ctypes as ct
import os
from pathlib import Path
import math

import numpy as np
from PIL import Image
from orbit import at, star_field, direction

WEATHER = ('mixed','cirrus','cumulus','overcast','rain')
Y = np.array([.2126, .7152, .0722], np.float32)
os.environ.setdefault('OMP_NUM_THREADS','4')
LIB = ct.CDLL(str(Path(__file__).resolve().with_name('daylight.so')))
P, I, F = ct.c_void_p, ct.c_int, ct.c_float
LIB.make_sky.argtypes = [P]
LIB.make_sky.restype = P
LIB.destroy_sky.argtypes = [P]
LIB.destroy_sky.restype = None
LIB.frame.argtypes = [P, I, I, F, F, F, I, I, I, P, P]
LIB.frame.restype = None
LIB.fetch_lights.argtypes = [P, P]
LIB.fetch_lights.restype = None


def unit_rgb(rgb):
    return (rgb/max(1.e-14,float(rgb.max()))).tolist()


def illuminate(dome):
    h,w = dome.shape[:2]
    el = np.pi*(.5-(np.arange(h//2)+.5)/h)
    weights = np.sin(el)*np.cos(el)*2*np.pi**2/h
    return (weights[:,None]*dome[:h//2].mean(axis=1)).sum(axis=0)


def smooth(a,b,x):
    t = np.clip((x-a)/(b-a),0,1)
    return t*t*(3-2*t)


def event_factor(hour, start):
    if start is None or not start < hour < start+3:
        return 1.
    return 2.**(-7.4*math.sin(math.pi*(hour-start)/3)**2)


class Sky:
    def __init__(self, jd, lat, lon, weather='mixed', cloud=.28, dust=.25, seed=5,
                 seconds=0., wind=11., attenuation=1.):
        self.info = at(jd,lat,lon)
        s,m = self.info['sun'],self.info['moon']
        normal = 126000 / s['distance_au']**2
        luna = 126000 * 10**(-.4*(m['magnitude']+26.74))
        cfg = np.array([*s['toward'],*m['toward'],s['diameter_deg'],m['diameter_deg'],
                        normal,luna,dust,seed,WEATHER.index(weather),cloud,
                        seconds,wind,attenuation],np.float64)
        if (not np.isfinite(cfg).all() or not 0<=cloud<=1 or not 0<=dust<=1
                or not 0<=seed<2**32 or not 0<attenuation<=1):
            raise ValueError("Invalid sky parameters")
        self.ptr = LIB.make_sky(cfg.ctypes.data)
        data = np.empty(11,np.float32)
        LIB.fetch_lights(self.ptr,data.ctypes.data)
        self.ambient = data[8:]
        self.cloud,self.dust,self.seed = cloud,dust,seed
        self.att = attenuation
        self.sun = data[:3]
        self.moon = data[4:7]
        self.stars = star_field(jd,lat,lon)
        for src,offset in [(s,0),(m,4)]:
            flux = data[offset:offset+3]
            src.update(beam_normal_lux=float(flux@Y),beam_rgb=unit_rgb(flux),
                       transmittance_cloud=float(data[offset+3]),
                       diameter_mrad=math.radians(src['diameter_deg'])*1000,
                       penumbra_mm_at_1m=1000*math.tan(math.radians(src['diameter_deg'])))
        self.info.update(lat=lat,lon=lon,dust=dust,cloud=cloud,weather=weather,seed=seed,
                         attenuation=attenuation,wind_m_s=wind,seconds=seconds)
        self.night = smooth(-5,-16,s['alt_deg'])
        self.adapt = max(.0002,float(self.ambient@Y))
        self.gain = .74 / (self.adapt**.90*2.25) * attenuation**.53
        self.gain *= (.25+.46*smooth(-12,16,s['alt_deg']))
        self.gain *= 1-.64*self.night
        self.gain *= 1+.64*smooth(.38,.96,self.dust)
        if weather=='overcast': self.gain *= .84

    def close(self):
        if getattr(self,'ptr',None):
            LIB.destroy_sky(self.ptr)
            self.ptr = None

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()

    def draw(self,w,h,view=None,samples=24,disks=True,terrain=False,trans=None):
        if not self.ptr or min(w,h,samples)<1:
            raise ValueError('Invalid render input')
        az,el,fov = view or (0,0,0)
        rgb = np.empty((h,w,3),np.float32)
        if trans is None:
            trans = np.empty((h,w),np.float32)
        elif (trans.shape!=(h,w) or trans.dtype!=np.float32 or not trans.flags.c_contiguous
              or not trans.flags.writeable):
            raise ValueError("Bad transmission buffer")
        LIB.frame(self.ptr,w,h,az,el,fov,samples,int(disks),int(terrain),rgb.ctypes.data,trans.ctypes.data)
        if self.info['sun']['alt_deg'] < -2:
            self.add_stars(rgb,trans,az,el,fov)
        if not np.isfinite(rgb).all() or rgb.min()<0:
            raise ValueError('Nonfinite or negative photometric output')
        return rgb

    def photo(self,w,h,view,samples=24,gain=None,terrain=True):
        """Resolve the outline and the terminator after exposure at 8x8 per pixel."""
        trans = np.empty((h,w),np.float32)
        bg = self.draw(w,h,view,samples,False,terrain,trans)
        frame = np.asarray(self.display(bg,gain)).copy()
        az,el,fov = view
        f = direction(az,el)
        r = direction(az+90,0)
        up = np.cross(f,r)
        px = w/(2*math.tan(math.radians(fov/2)))
        for name in ('sun','moon'):
            b = self.info[name]
            d = np.array(b['toward'])
            if b['alt_deg']<-.31 or d@f<.01:
                continue
            radius = math.radians(b['diameter_deg']*.5)
            u,v = w*.5+px*(d@r)/(d@f),h*.5-px*(d@up)/(d@f)
            margin = radius*px/(d@f)**2 + 2
            x1,x2 = max(0,int(u-margin)),min(w,math.ceil(u+margin))
            y1,y2 = max(0,int(v-margin)),min(h,math.ceil(v+margin))
            if x2<=x1 or y2<=y1:
                continue
            scale = 8
            xx = (np.arange((x2-x1)*scale)+.5)/scale+x1
            yy = (np.arange((y2-y1)*scale)+.5)/scale+y1
            q = f+r*(xx[None,:,None]-w*.5)/px-up*(yy[:,None,None]-h*.5)/px
            q /= np.linalg.norm(q,axis=2,keepdims=True)
            p = (q-d)/radius
            rr = np.sum(p*p,axis=2)
            mask = ((rr<=1)&(q[:,:,1]>0)).astype('f')
            if name=='moon':
                normal = p-d*np.sqrt(np.maximum(0,1-rr))[:,:,None]
                mask *= (normal @ self.info['sun']['toward'])>0
            flux = np.array(b['beam_rgb'])*b['beam_normal_lux']
            flux /= max(1.e-11,(flux@Y)/(b['beam_normal_lux']+1.e-12))
            flux /= max(b['transmittance_cloud'],1.e-10)*math.pi*radius**2
            if name=='moon':
                flux /= max(.01,b['lit_fraction'])
            sl = np.s_[y1:y2,x1:x2]
            color = self.display(bg[sl]+trans[sl][:,:,None]*flux,gain)
            cover = mask.reshape(y2-y1,scale,x2-x1,scale).mean(axis=(1,3))[:,:,None]
            frame[sl] = np.rint(frame[sl]*(1-cover)+np.asarray(color)*cover)
        return Image.fromarray(frame)

    def add_stars(self,rgb,trans,az,el,fov):
        # Integrate each point source over a pixel footprint with subpixel weights.
        # No white-noise stars. Clipping is performed after the camera transform.
        h,w = rgb.shape[:2]
        d,mag,bv = self.stars[:,:3],self.stars[:,3],self.stars[:,4]
        if fov:
            f = direction(az,el)
            r = direction(az+90,0)
            up = np.cross(f,r)
            dot = d@f
            px = w/(2*math.tan(math.radians(fov/2)))
            x = (w-1)*.5+px*(d@r)/np.maximum(dot,.01)
            y = (h-1)*.5-px*(d@up)/np.maximum(dot,.01)
            solid = np.maximum(.05,dot)**3/px**2
        else:
            x = w*(.5+np.arctan2(d[:,0],d[:,2])/(2*np.pi))-.5
            y = h*(.5-np.arcsin(d[:,1])/np.pi)-.5
            solid = 2*np.pi**2/(w*h)*np.maximum(.002,np.sqrt(1-d[:,1]**2))
            dot = np.ones(len(x))
        strength = 2.53e-6*10**(-.4*mag)/solid
        strength *= np.exp(-(.121+.29*self.dust)/np.maximum(d[:,1],.015))
        color = np.column_stack((.88+.38*bv, np.ones_like(bv), 1.18-.43*bv))
        color = np.clip(color,.32,1.55)
        color *= (strength/(color@Y))[:,None]
        xi,yi = np.floor(x).astype(int),np.floor(y).astype(int)
        for j in (0,1):
            for i in (0,1):
                xx,yy = xi+i,yi+j
                k = (1-abs(xx-x))*(1-abs(yy-y))
                if not fov: xx = xx%w
                ok = (dot>0)&(xx>=0)&(xx<w)&(yy>=0)&(yy<h)
                dest = (yy[ok],xx[ok])
                np.add.at(rgb,dest,color[ok]*(k[ok]*trans[dest])[:,None])

    def integrate(self,dome):
        skylight = illuminate(dome)
        sh = float(skylight@Y)
        lights = [self.info[k] for k in ('sun','moon')]
        horizontal = sum(a['beam_normal_lux']*max(0.,a['toward'][1]) for a in lights)+sh
        # Diffuse estimate for an 18 percent grey patch in the aperture's spill.
        room_lux = .048*sh+.007*(horizontal-sh)
        self.info.update(diffuse_horizontal_lux=sh,diffuse_rgb=unit_rgb(skylight),
                         total_horizontal_lux=horizontal,
                         outdoor_EV100=math.log2(max(1.e-12,horizontal)/2.5),
                         indoor_EV100=math.log2(max(1.e-12,room_lux)/2.5),
                         sky_exposure=self.gain,
                         interior_exposure=self.gain*(4.8+3.5*self.night),
                         stars_above_horizon=len(self.stars))
        return self.info

    def display(self,rgb,gain=None):
        x = rgb * np.float32(self.gain if gain is None else gain)
        if self.night:
            cool = (x@Y)[:,:,None]*np.array([.21,.62,1.55],np.float32)
            x = x*(1-.84*self.night)+cool*(.84*self.night)
        return develop(x)


def develop(x):
    # A monotone soft shoulder in linear light followed by sRGB and stable dither.
    x = np.maximum(x,0)
    luma = (x@Y)[:,:,None]
    x = np.maximum(0, luma+(x-luma)*1.18)
    blend = np.minimum(.95,.61+luma*.037)
    x = x/(.93+x*blend+luma*(1-blend))
    s = np.where(x<.0031308,12.92*x,1.055*x**(1/2.4)-.055)
    noise = np.random.default_rng(218573).uniform(-.5,.5,(*s.shape[:2],1)).astype('f')
    return Image.fromarray(np.clip(255*s+.5+noise,0,255).astype('uint8'))


def write_hdr(path,im):
    """Radiance RGBE, RLE scanlines, photometric Y in cd/m², north at u=.5."""
    h,w = im.shape[:2]
    if w<8 or w>32767 or not np.isfinite(im).all() or im.min()<0:
        raise ValueError('Bad HDR input')
    _,e = np.frexp(im.max(axis=2))
    raw = np.empty((h,w,4),np.uint8)
    raw[:,:,:3] = np.ldexp(im,8-e[:,:,None]).astype('uint8')
    raw[:,:,3] = np.where(im.max(axis=2)>1.e-30,e+128,0)
    with Path(path).open('wb') as f:
        f.write(f"#?RADIANCE\nFORMAT=32-bit_rle_rgbe\n\n-Y {h} +X {w}\n".encode())
        for row in raw:
            f.write(bytes([2,2,w//256,w%256]))
            for channel in row.T:
                buf = channel.tobytes()
                for i in range(0,w,128):
                    part = buf[i:i+128]
                    f.write(bytes([len(part)])+part)
