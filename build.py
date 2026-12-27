"""Generate the 8 reference sets, measure every frame, validate and pack."""
from fire import *
import zipfile,shutil,sys

OUTPUT=HERE/'work'/'show'
CLIPS={'oil-lamp','torch','coals','campfire','incense','dust'}
def generate(kind,view):
    dest=OUTPUT
    movie=view=='close' and kind in CLIPS
    start=time.perf_counter()
    f=Fire(kind,view=view,width=768 if movie or view=='room' else 960,aa=2)
    setup=time.perf_counter()-start
    rows,report=stream(f,96,dest,movie)
    report.update(setup_sec=round(setup,4),movie=movie,width=f.w,source=f.metadata())
    print(kind,view,[(key,round(report[key]['range_pct'],3),report[key]['fastest_hz']) for key in ['wall_Y','scene_Y','code_Y']],
          round(report['max_return_pixels_pct'],4),round(report['max_shift_pct'],3),report['compute_sec'],flush=True)
    write_table(HERE/'work'/f'{kind}-{view}.csv',rows)
    (HERE/'work'/f'{kind}-{view}.json').write_text(json.dumps(report,indent=2)+'\n')
    guard(report)
    if view=='room' and report['code_Y']['fastest_hz']>3:raise ValueError('Display contrast unstable')
    views=[view]+(['detail'] if view=='close' and kind in ('oil-lamp','stand-lamp','candle','incense') else [])
    for v in views:
        f=Fire(kind,view=v,width=1280,aa=2)
        im=f.image(1.75)[0]
        Image.fromarray(im).save(dest/f'{kind}-{v}.jpg',quality=95,subsampling=0)
def pack():
    rows=[];data={}
    for k in KINDS:
        data[k]={}
        for view in ('room','close'):
            name=f'{k}-{view}'
            with (HERE/'work'/(name+'.csv')).open() as stream:
                table=list(csv.DictReader(stream))
            assert [int(row['frame']) for row in table]==list(range(96))
            rows.extend(table)
            v=json.loads((HERE/'work'/(name+'.json')).read_text())
            guard(v)
            if view=='room':assert v['code_Y']['fastest_hz']<=3
            if v['movie']:
                v['decoded']=verify(OUTPUT/(k+'.mp4'))
                assert v['decoded']['frames']==96 and v['decoded']['duration']==4
            data[k][view]=v
    write_table(OUTPUT/'light.csv',rows)
    (OUTPUT/'checks.json').write_text(json.dumps(data,indent=2)+'\n')
    for p in ['light.csv','checks.json']:shutil.copy(OUTPUT/p,HERE/p)
    preview=HERE/'preview';preview.mkdir(exist_ok=True)
    assert len(list(OUTPUT.glob('*.mp4')))==6 and len(list(OUTPUT.glob('*.jpg')))==20
    with zipfile.ZipFile(preview/'fire.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(OUTPUT.iterdir()):z.write(f,f.name)
    assert (preview/'fire.zip').stat().st_size<=25000000
if __name__=='__main__':
    OUTPUT.mkdir(parents=True,exist_ok=True)
    for kind in sys.argv[1:] or KINDS:
        if kind=='pack':continue
        for view in ['room','close']:generate(kind,view)
    if len(sys.argv)==1 or 'pack' in sys.argv:pack()
