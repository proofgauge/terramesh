"""Tone mapping and masking for a single-window photometric test room."""
import numpy as np
from radiance import LIB,P,I,F,Y,smooth

LIB.room.argtypes = [P,P,I,I,F,I,I,P,P]
LIB.room.restype = None


def room_light(s,dome,w,h,heading=146):
    if not s.ptr or w<1 or h<1 or not 0<=heading<=360:
        raise ValueError('Room parameters')
    dome = np.ascontiguousarray(dome,np.float32)
    if dome.ndim!=3 or dome.shape[2]!=3 or min(dome.shape)<2:
        raise ValueError('Dome geometry')
    rgb = np.empty((h,w,3),np.float32)
    label = np.empty((h,w),np.uint8)
    LIB.room(s.ptr,dome.ctypes.data,dome.shape[1],dome.shape[0],heading,
             w,h,rgb.ctypes.data,label.ctypes.data)
    if not np.isfinite(rgb).all() or rgb.min()<0:
        raise ValueError('Nonfinite or negative light in room')
    return rgb,label


def render_room(s,dome,w,h,heading=146):
    raw,tag = room_light(s,dome,w,h,heading)
    inside = (tag==1)
    outside = (tag==0)
    lum = raw@Y
    wall = float(np.median(lum[inside]))
    window = float(np.median(lum[outside]))
    twilight = smooth(3.,-6.,s.info['sun']['alt_deg'])
    gain = s.gain*(17.+11.*s.night)
    gain *= max(1.,.029/max(1.e-12,gain*wall))**twilight
    glass = s.gain*2.16
    # Gradual local adaptation, referenced to the median limewashed wall.
    if s.night:
        def adapt(value,ref):
            return value*(ref/value)**s.night
        gain = adapt(gain,.018/max(1e-12,wall))
        glass = adapt(glass,.03/max(1e-12,window))
    frame = raw*np.where(outside,glass,gain).astype('f')[:,:,None]
    # Compress high photopic contrasts at scotopic display levels only.
    if s.night:
        cap = np.where(outside,.065,.123).astype('f')
        excess = np.maximum((frame@Y)-.032,0)
        frame /= (1+s.night*excess/cap)[:,:,None]
    image = s.display(frame,1.)
    output = np.asarray(image)@Y
    stats = dict(heading_deg=heading,wall_cd_m2=wall,exterior_cd_m2=window,
                 indoor_gain=float(gain),window_gain=float(glass),
                 wall_srgb_y_median=float(np.median(output[inside])),
                 view_srgb_y_median=float(np.median(output[outside])),
                 view_srgb_y_p95=float(np.percentile(output[outside],95)))
    s.info.update(room=stats,interior_exposure=float(gain))
    return image,stats
