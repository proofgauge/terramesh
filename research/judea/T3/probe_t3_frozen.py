"""T3 single synthetic chalk-hill numerical construction, research only.
No H0/DEM/photo/model, no erosion/priority fill/smoothing, no render.
Curved drainage tree -> causal positive-cost upwind terrain. One run only.
"""
from __future__ import annotations
import argparse, hashlib, heapq, json, math, pathlib, resource, sys, time
import numpy as np
from scipy.spatial import cKDTree
START=time.perf_counter()
N=256; SIDE=8000.; DX=SIDE/(N-1); SEED=20261225
CURVES=[
("M0",[(115,0),(116,18),(130,32),(130,48)],0.,37.),
("M1",[(130,48),(124,68),(115,86),(107,103)],37.,86.),
("M2",[(107,103),(115,124),(144,148),(145,171)],86.,136.),
("M3",[(145,171),(143,195),(123,217),(125,239)],136.,200.),
("B10",[(130,48),(148,55),(159,66),(173,78)],37.,80.),
("B11",[(173,78),(190,93),(210,89),(227,115)],80.,142.),
("B12",[(173,78),(168,96),(189,119),(181,135)],80.,126.),
("B2",[(107,103),(84,104),(55,132),(25,151)],86.,150.),
("B3R",[(145,171),(170,173),(200,192),(229,217)],136.,210.),
("B3L",[(145,171),(115,181),(95,206),(53,225)],136.,205.),
]
CAMERAS=[("low",95.23241362517157,-4.),("overlook",145.23241362517157,-8.)]
CFG=dict(n=N,side_m=SIDE,dx_m=DX,seed=SEED,curves_index_xy_bed_m=CURVES,
         bezier_samples_per_segment=1025,cost="(.018+.185*(1-exp(-(d/180)^2))*exp(-(d/1300)^2))*(1+.06*sin(2*pi*x/2300+phi0)*cos(2*pi*y/3100+phi1))",
         phases="first two uniform(0,2*pi) from numpy.default_rng(20261225)",
         causal_solver="four-neighbor upwind isotropic positive Eikonal cost, all seed bed cells fixed, strict lower frozen neighbor recorded",
         main_outlet_index_xy=[115,0],cameras_xyz_pitch=[(n,4000.,600.,z,p) for n,z,p in CAMERAS],
         camera_lens_sensor_mm=[36.,36.],render_size=[640,360],light="unchanged render_frozen.py; no rendering here",
         screens=dict(relief_m=[320,480],raw_d8_outlet_min=.95,raw_pits=0,clearance_min_m=1.,
                      junction=[130,48],main_visible_run_min_px=50.,tributary_from_junction_min_px=20.,
                      shoulder_offset_cells=5.,shoulder_height_min_m=5.,shoulder_projected_width_min_px=8.,
                      no_visible_perimeter_halfcell_samples=True,horizon_ray_count=55,horizon_min_boundary_distance_cells=4.,
                      gen_target_s=2.,rss_target_mib=256.,hard_wall_s=120.),
         no_H0=True,no_fill=True,no_retune=True,no_render=True,no_source_assets=True)
def fail(ok,msg):
    if not ok: raise ValueError(msg)
def ix(x,y):return int(y)*N+int(x)
def xy(i):return (int(i)%N,int(i)//N)
def Hsha(a):return hashlib.sha256(np.asarray(a,dtype="<f8").tobytes()).hexdigest()
def generate():
    t0=time.perf_counter();ts=np.linspace(0,1,1025)[:,None]
    h=np.full(N*N,np.inf);parent=np.full(N*N,-2,dtype=np.int64)
    chains={};samples=[];stats=[]
    for name,coords,z0,z1 in CURVES:
        c=np.asarray(coords,float)
        bez=(1-ts)**3*c[0]+3*(1-ts)**2*ts*c[1]+3*(1-ts)*ts**2*c[2]+ts**3*c[3]
        samples.append(bez*DX)
        rounded=np.rint(bez).astype(int)
        keep=np.r_[True,np.any(np.diff(rounded,axis=0),axis=1)]
        q=rounded[keep];ids=np.array([ix(x,y) for x,y in q],dtype=np.int64)
        fail(len(np.unique(ids))==len(ids),"curve self-repeat "+name)
        fail(np.all(np.max(abs(np.diff(q,axis=0)),axis=1)==1),"curve raster gap "+name)
        fail(np.all((q>=0)&(q<N)),"curve out of domain "+name)
        dist=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1)*DX)]
        bed=z0+(z1-z0)*dist/dist[-1];bed[0]=z0;bed[-1]=z1
        fail(np.all(np.diff(bed)>0),"nonascending bed "+name)
        i0=ids[0]
        if name=="M0":
            fail(i0==ix(115,0) and not np.isfinite(h[i0]),"outlet mismatch")
            h[i0]=z0;parent[i0]=-1
        else:fail(np.isfinite(h[i0]) and h[i0]==z0,"junction elevation mismatch "+name)
        for j in range(1,len(ids)):
            i=int(ids[j]); prev=int(ids[j-1])
            fail(not np.isfinite(h[i]),"non-junction raster intersection "+name+" "+str(xy(i)))
            h[i]=bed[j];parent[i]=prev
        chains[name]=ids
        stats.append(dict(name=name,seed_cells=len(ids),length_m=float(dist[-1]),bed_start_m=z0,bed_end_m=z1,
                          continuous_curve_length_m=float(np.linalg.norm(np.diff(bez,axis=0),axis=1).sum()*DX)))
    x,y=np.meshgrid(np.arange(N)*DX,np.arange(N)*DX)
    pts=np.stack([x.ravel(),y.ravel()],axis=1)
    d=cKDTree(np.concatenate(samples)).query(pts,workers=1)[0]
    phi=np.random.default_rng(SEED).uniform(0,2*np.pi,2)
    c=(.018+.185*(1-np.exp(-(d/180.)**2))*np.exp(-(d/1300.)**2))*(1+.06*np.sin(2*np.pi*pts[:,0]/2300.+phi[0])*np.cos(2*np.pi*pts[:,1]/3100.+phi[1]))
    fail(np.isfinite(c).all() and c.min()>0,"positive cost")
    cost=c*DX
    known=np.isfinite(h);seed_ids=np.flatnonzero(known)
    def neighbors(i):
        x=i%N;y=i//N
        return ((i-1 if x else -1),(i+1 if x<N-1 else -1),(i-N if y else -1),(i+N if y<N-1 else -1))
    heap=[]
    def update(i):
        if i<0 or known[i]:return
        a,b,e,f=neighbors(i)
        left=min((j for j in (a,b) if j>=0 and known[j]),key=lambda j:(h[j],j),default=-1)
        up=min((j for j in (e,f) if j>=0 and known[j]),key=lambda j:(h[j],j),default=-1)
        choices=[j for j in (left,up) if j>=0]
        if not choices:return
        p=min(choices,key=lambda j:(h[j],j))
        if len(choices)==1:new=h[p]+cost[i]
        else:
            av=float(h[left]);bv=float(h[up]);w=float(cost[i])
            new=min(av,bv)+w if abs(av-bv)>=w else .5*(av+bv+math.sqrt(2*w*w-(av-bv)**2))
        if new<h[i]:
            fail(new>h[p],"noncausal upwind value")
            h[i]=new;parent[i]=p;heapq.heappush(heap,(float(new),i))
    for i in seed_ids:
        for j in neighbors(int(i)):update(j)
    while heap:
        v,i=heapq.heappop(heap)
        if known[i] or v!=h[i]:continue
        known[i]=True
        for j in neighbors(i):update(j)
        fail(time.perf_counter()-START<110.,"internal wall cap")
    fail(known.all() and np.isfinite(h).all(),"incomplete field")
    root=ix(115,0);other=np.arange(N*N)!=root
    fail(parent[root]==-1 and np.all(parent[other]>=0),"missing parent")
    fail(np.all(h[parent[other]]<h[other]),"non-descending predecessor")
    fail(np.all(np.maximum(abs(parent[other]%N-np.flatnonzero(other)%N),abs(parent[other]//N-np.flatnonzero(other)//N))==1),"nonlocal parent")
    return h.reshape(N,N),chains,dict(generation_wall_s=time.perf_counter()-t0,seed_cells=len(seed_ids),curve_stats=stats,
                                    phases_rad=phi.tolist(),cost_min_max=c[[np.argmin(c),np.argmax(c)]].tolist(),
                                    parent_min_height_drop_m=float(np.min(h[other]-h[parent[other]])),all_strict_lower_parent_to_root=True)
def audit_d8(h):
    a=h.ravel();r=np.arange(N*N).reshape(N,N);best=np.zeros_like(h);dst=np.full(h.shape,-1,dtype=np.int64)
    for di,dj in ((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1)):
        src=(slice(max(-di,0),min(N,N-di)),slice(max(-dj,0),min(N,N-dj)))
        tar=(slice(max(di,0),min(N,N+di)),slice(max(dj,0),min(N,N+dj)))
        v=(h[src]-h[tar])/(DX*math.hypot(di,dj));m=v>best[src]
        best[src][m]=v[m];dst[src][m]=r[tar][m]
    edge=np.zeros_like(h,dtype=bool);edge[[0,-1],:]=True;edge[:,[0,-1]]=True;dst[edge]=-1
    dest=dst.ravel();edge=edge.ravel();order=np.argsort(a,kind="stable")
    terminal=np.full(N*N,-1,dtype=np.int64);terminal[edge]=np.flatnonzero(edge)
    for i in order:
        j=dest[i]
        if j>=0:
            fail(a[j]<a[i],"raw D8 non-descending")
            terminal[i]=terminal[j]
    weights=np.ones(N);weights[[0,-1]]=.5
    area=(weights[:,None]*weights[None,:]).ravel()*DX**2
    outlet_fraction=area[terminal>=0].sum()/area.sum()
    pits=int(np.sum((dest<0)&~edge))
    flow=area.copy()
    for i in order[::-1]:
        if dest[i]>=0:flow[dest[i]]+=flow[i]
    fail(abs(flow[dest<0].sum()-area.sum())/area.sum()<1e-12,"D8 flow accounting")
    slope=np.degrees(np.arctan(np.hypot(*np.gradient(h,DX,edge_order=2))))
    return dict(outlet_connected_area_fraction=float(outlet_fraction),outlet_connected_cell_fraction=float(np.mean(terminal>=0)),
                interior_pit_count=pits,designated_exact_outlet_area_fraction=float(area[terminal==ix(115,0)].sum()/area.sum()),
                largest_outlet_area_fraction=float(np.max(flow[edge])/area.sum()),relief_m=float(np.ptp(h)),height_quantiles_m=np.quantile(h,[0,.1,.5,.9,1]).tolist(),
                slope_deg_quantiles=np.quantile(slope,[.1,.5,.9,.99,1]).tolist(),finite_triangles=2*(N-1)**2,
                no_priority_fill=True,all_grid_triangles_nonzero_xy_area=True)
def ht(h,x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    u=np.clip(x/DX,0.,N-1.);v=np.clip(y/DX,0.,N-1.)
    i=np.minimum(u.astype(int),N-2);j=np.minimum(v.astype(int),N-2);fx=u-i;fy=v-j
    a=h[j,i];b=h[j,i+1];c=h[j+1,i+1];d=h[j+1,i]
    return np.where(fy<=fx, a+(b-a)*fx+(c-b)*fy, a+(c-d)*fx+(d-a)*fy)
def breaks(a,b):
    out=[np.array([0.,1.])]
    for u,v in ((a[0],b[0]),(a[1],b[1]),(a[0]-a[1],b[0]-b[1])):
        if abs(v-u)<1e-12:continue
        k=np.arange(math.ceil(min(u,v)/DX),math.floor(max(u,v)/DX)+1)
        t=(k*DX-u)/(v-u);out.append(t[(t>1e-12)&(t<1-1e-12)])
    return np.unique(np.concatenate(out))
def cam(frame):
    label,z,p=frame;theta=np.deg2rad(p)
    eye=np.array([4000.,600.,z]);forward=np.array([0.,np.cos(theta),np.sin(theta)]);up=np.array([0.,-np.sin(theta),np.cos(theta)])
    return eye,forward,up
def project(camera,p):
    eye,f,u=camera;r=p-eye;dep=float(r@f)
    if dep<=1.:return None
    q=np.array([320.+640.*r[0]/dep,180.-640.*(r@u)/dep])
    if not (0<=q[0]<640 and 0<=q[1]<360):return None
    return q
def sight(h,camera,p):
    q=project(camera,p)
    if q is None:return None
    eye=camera[0];t=breaks(eye,p)
    z=(eye[None]+t[:,None]*(p-eye)[None])
    ground=ht(h,z[:,0],z[:,1])
    if np.any(ground[:-1]-z[:-1,2]>1e-7):return None
    return q
def audit_view(h,chains,frame):
    camera=cam(frame);eye=camera[0];clear=float(eye[2]-ht(h,*eye[:2]))
    cache={}
    def p3(i):
        x,y=xy(i);return np.array([x*DX,y*DX,h[y,x]])
    def pix(i):
        i=int(i)
        if i not in cache:cache[i]=sight(h,camera,p3(i))
        return cache[i]
    main=np.concatenate([chains["M0"]]+[chains[k][1:] for k in ("M1","M2","M3")])
    branch=np.concatenate([chains["B10"],chains["B11"][1:]])
    j=ix(130,48);i=int(np.flatnonzero(main==j)[0]);jvis=pix(j) is not None
    def connected(arr,i):
        if pix(arr[i]) is None:return 0.,[]
        indices=[i];length=0.
        for step in [-1,1]:
            k=i+step;p=pix(arr[i])
            while 0<=k<len(arr):
                q=pix(arr[k])
                if q is None:break
                length+=float(np.linalg.norm(q-p));indices.append(k);k+=step;p=q
        return length,sorted(indices)
    ml,run=connected(main,i);bl,_=connected(branch,0)
    shoulders=[]
    for k in run:
        if k<1 or k==len(main)-1 or k==i:continue
        p=p3(main[k]);t=p3(main[k+1])[:2]-p3(main[k-1])[:2]
        if not np.linalg.norm(t)>0:continue
        normal=np.array([-t[1],t[0]])/np.linalg.norm(t)
        s=p[:2]+np.array([-1.,1.])[:,None]*normal[None,:]*5*DX
        if np.any(s<0.) or np.any(s>SIDE):continue
        heights=ht(h,s[:,0],s[:,1])
        if np.min(heights-p[2])<5.:continue
        q,r=[sight(h,camera,np.r_[pos,z]) for pos,z in zip(s,heights)]
        if q is not None and r is not None:
            shoulders.append((float(np.linalg.norm(q-r)),float(np.min(heights-p[2])),int(main[k])))
    # Verify the farthest surface skyline comes from interior for 55 horizontal azimuths.
    # Along each piecewise planar ray, elevation angle extrema are attained at interval ends.
    hfov=math.atan(.5);end_margin=[];boundary_visible=0
    for az in np.linspace(-hfov,hfov,55):
        direction=np.array([math.sin(az),math.cos(az)])
        rr=min((SIDE-eye[0])/direction[0] if direction[0]>0 else (0-eye[0])/direction[0] if direction[0]<0 else math.inf,
               (SIDE-eye[1])/direction[1])
        p=np.r_[eye[:2]+rr*direction,eye[2]]
        t=breaks(eye,p);t=t[t>1e-12]
        q=eye[:2]+(rr*t[:,None])*direction
        a=np.arctan2(ht(h,q[:,0],q[:,1])-eye[2],rr*t)
        end_margin.append(float(rr*(1-t[int(np.argmax(a))])))
    # Direct half-cell boundary point LOS, not a rendered-edge hide.
    for n in np.linspace(0.,SIDE,2*N-1):
        for x,y in ((0.,n),(SIDE,n),(n,0.),(n,SIDE)):
            p=np.array([x,y,float(ht(h,x,y))])
            if sight(h,camera,p) is not None:boundary_visible+=1
    width=max((a[0] for a in shoulders),default=0.)
    ok=bool(clear>1. and jvis and ml>=50. and bl>=20. and width>=8. and min(end_margin)>=4*DX and boundary_visible==0)
    return dict(view=frame[0],clearance_m=clear,junction_visible=bool(jvis),junction_pixel=pix(j).tolist() if jvis else None,
                junction_connected_main_length_px=float(ml),junction_connected_tributary_length_px=float(bl),
                visible_shoulder_sections_count=len(shoulders),max_visible_shoulder_width_px=float(width),
                best_shoulder_section=max(shoulders,default=None),minimum_horizon_margin_m=min(end_margin),
                visible_perimeter_halfcell_point_count_including_corner_duplicates=boundary_visible,passed=ok)
def run(out=None):
    report=dict(config=CFG,status="HOLD",failure=None,source_note="self-authored geometry only; no source assets or H0")
    print("PREDECLARED",json.dumps(CFG,allow_nan=False),flush=True)
    h=None
    try:
        h,chains,g=generate();report["generation"]=g
        report["height_data_sha256"]=Hsha(h);m=audit_d8(h);report["metrics"]=m
        # Actual visibility is calculated even when relief fails, but no changes.
        report["views"]=[audit_view(h,chains,f) for f in CAMERAS]
        report["geometry_gate"]=bool(320<=m["relief_m"]<=480 and m["outlet_connected_area_fraction"]>=.95 and m["interior_pit_count"]==0)
        report["visibility_gate"]=all(v["passed"] for v in report["views"])
    except (ValueError,RuntimeError,OverflowError) as e:report["failure"]=str(e)
    report["rss_KiB"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    report["wall_s"]=time.perf_counter()-START
    report["cpu_target_pass"]=bool(report.get("generation",{}).get("generation_wall_s",math.inf)<=2. and report["rss_KiB"]<=256*1024)
    report["hard_gate"]=bool(report.get("geometry_gate",False) and report.get("visibility_gate",False) and report["failure"] is None and report["wall_s"]<=120.)
    if report["hard_gate"]:report["status"]="numeric/visibility screen pass only; visual/production HOLD"
    if out is not None:
        out=pathlib.Path(out);out.mkdir(parents=True,exist_ok=True)
        fail(not (out/"H3.npy").exists() and not (out/"evidence.json").exists(),"refuse overwrite")
        if h is not None:
            np.save(out/"H3.npy",h,allow_pickle=False)
            report["height_npy_sha256"]=hashlib.sha256((out/"H3.npy").read_bytes()).hexdigest()
        (out/"evidence.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("RESULT",json.dumps({k:v for k,v in report.items() if k!="config"},allow_nan=False),flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--output",default=None);a=ap.parse_args()
    run(a.output)
