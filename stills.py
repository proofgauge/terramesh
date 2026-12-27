"""Recreate the 1920-pixel plates, matching one room to eight daylight samples."""
import csv
import time
from pathlib import Path
from motion import BASE
from radiance import Sky,write_hdr
from room import render_room
from sky import save_json

ROOT = Path('build/preview')
HOURS = [
    ('00-00',0.,(186,42,84)),
    ('05-00',5.,(83,22,86)),
    ('06-16',6+16/60,(98,21,85)),
    ('08-56',8+56/60,(129,30,88)),
    ('12-00',12.,(222,25,87)),
    ('17-59',17+59/60,(267,21,84)),
    ('18-49',18+49/60,(270,23,90)),
    ('21-41',21+41/60,(137,23,84)),
]
TYPES = [
    ('cirrus',.34,11,(70,29,88),.22),
    ('cumulus',.475,11,(226,30,82),.19),
    ('overcast',.98,11,(73,25,83),.22),
    ('rain',.67,11,(73,25,87),.26),
    ('dust',0.,12,(222,25,87),.94),
    ('clear',0.,12,(222,25,87),.04),
    ('stars',0.,.2,(177,26,91),.09),
]


def jpg(im,path):
    im.save(path,quality=96,optimize=True,subsampling=0)


def one(stamp,hour,view,only_room=False):
    start = time.perf_counter()
    with Sky(BASE+hour/24,31.8,35.2,'mixed',.21,.22,5,hour*3600,6.) as s:
        if not only_room:
            photo = s.photo(1920,1080,view,32)
            elapsed = time.perf_counter()-start
            print(stamp,round(elapsed,3),'s',flush=True)
            jpg(photo,ROOT/'sky'/(stamp+'.jpg'))
        dome = s.draw(1024,512,None,28,False)
        write_hdr(ROOT/'lights'/(stamp+'.hdr'),dome)
        data = s.integrate(dome)
        data.update(axes=['east','up','north'],dome=stamp+'.hdr',dome_width=1024,
                    dome_disks=False,dome_primaries='linear sRGB, Y in cd/m^2')
        image,room = render_room(s,dome,1920,1248,146)
        jpg(image,ROOT/'room'/(stamp+'.jpg'))
        data.update(hour=hour,date='0030-04-07',offset_hours=35.2/15,view_deg=view)
        save_json(ROOT/'lights'/(stamp+'.json'),data)
        print('room',stamp,flush=True)
        row = dict(local=stamp)
        for body in ('sun','moon'):
            for field in ('alt_deg','az_deg','beam_normal_lux','penumbra_mm_at_1m'):
                row[body+'_'+field] = data[body][field]
            for ch,k in zip('rgb',data[body]['beam_rgb']):
                row[body+'_'+ch] = k
        row.update(lunar_lit_fraction=data['moon']['lit_fraction'])
        for field in ('diffuse_horizontal_lux','total_horizontal_lux','outdoor_EV100','indoor_EV100'):
            row[field]=data[field]
        row.update(room)
        return row


def samples():
    folder=ROOT/'weather'
    folder.mkdir(parents=True,exist_ok=True)
    for key,c,h,view,d in TYPES:
        weather = 'mixed' if key in ('dust','clear','stars') else key
        with Sky(BASE+(14 if key=='stars' else 0)+h/24,31.8,35.2,weather,c,d,5) as s:
            im = s.photo(1920,1080,view,32)
            jpg(im,folder/(key+'.jpg'))
            if key=='stars':
                assert s.info['moon']['alt_deg']<0
            print(key,flush=True)


def main(only_room=False):
    for name in ('sky','room','lights'):
        (ROOT/name).mkdir(exist_ok=True,parents=True)
    rows = [one(*args,only_room=only_room) for args in HOURS]
    with open('qa/eight.csv','w') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    if not only_room:
        samples()


if __name__=='__main__':
    main()
