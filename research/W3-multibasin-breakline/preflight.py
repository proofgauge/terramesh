"""W3 one fixed graph+collar necessary-condition test; never produces full field."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict, Counter
import hashlib, json, math, time, resource
import numpy as np
T=time.monotonic(); OUT=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(OUT/'PLAN.md')=='11d17472529788b655785354b9a4a5986e1d6e56ccffe28058bd9d1d8c8ccf93'
assert sha(OUT/'spec.json')=='5d6c20421948ee1fa34c14f30ae68844126eeffe54597495bb997764344b9af1'
S=json.loads((OUT/'spec.json').read_text()); N=S['n']; D=S['dx']; MU=S['mu']; R=S['valley_radius_grid']
assert D==8000./255. and N==97 and R==2
NB=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1))
inside=lambda p:0<=p[0]<N and 0<=p[1]<N
outer=lambda p:p[0] in (0,N-1) or p[1] in (0,N-1)
edge=lambda a,b:tuple(sorted((a,b)))
length=lambda a,b:D*math.hypot(a[0]-b[0],a[1]-b[1])
orient=lambda a,b,c:(b[1]-a[1])*(c[0]-a[0])-(b[0]-a[0])*(c[1]-a[1])
neigh=lambda p:[(p[0]+r,p[1]+c) for r,c in NB if inside((p[0]+r,p[1]+c))]
def digit(a,b):
    dr=b[0]-a[0]; dc=b[1]-a[1]; n=max(abs(dr),abs(dc)); assert n>0
    pts=[tuple((2*(a[j]*n+k*(b[j]-a[j]))+n)//(2*n) for j in range(2)) for k in range(n+1)]
    assert pts[0]==a and pts[-1]==b and all(inside(p) for p in pts)
    assert all(max(abs(x[0]-y[0]),abs(x[1]-y[1]))==1 for x,y in zip(pts,pts[1:]))
    return pts
def polyline(w):
    w=list(map(tuple,w)); pts=[w[0]]
    for a,b in zip(w,w[1:]): pts.extend(digit(a,b)[1:])
    return pts
def inpoly(p,P):
    # Exact integer segment boundary and rational horizontal ray; no field.
    ans=False
    for a,b in zip(P,P[1:]+P[:1]):
        if orient(a,b,p)==0 and all(min(a[k],b[k])<=p[k]<=max(a[k],b[k]) for k in (0,1)): return True
        if (a[0]>p[0])!=(b[0]>p[0]):
            x=Q(a[1]) + Q(p[0]-a[0],b[0]-a[0])*(b[1]-a[1])
            if x>p[1]: ans=not ans
    return ans
roots={b:tuple(v[0]) for b,v in S['roots'].items()}; bed={tuple(v[0]):float(v[1]) for v in S['roots'].values()}
basin={p:b for b,p in roots.items()}; parent={}; reachof={}; Vseg=[]; vr={}; vfails=[]; vreaches=[]
for name,b,g,wl,wr,wps in S['valleys']:
    pts=polyline(wps); vr[name]=pts
    if pts[0] not in bed or basin.get(pts[0])!=b: vfails.append(['unlinked_reach',name,pts[0]]); continue
    h=bed[pts[0]]
    for p,q in zip(pts,pts[1:]):
        h2=h+g*length(p,q)
        Vseg.append(dict(name=name,basin=b,grade=g,left=wl,right=wr,a=p,b=q,hA=h,hB=h2))
        if q in bed: vfails.append(['duplicate_valley_vertex',name,q,basin.get(q),bed[q],h2])
        else: bed[q]=h2; parent[q]=p; reachof[q]=name; basin[q]=b
        h=h2
    arc=sum(length(a,z) for a,z in zip(pts,pts[1:])); chord=length(pts[0],pts[-1]); vreaches.append(dict(name=name,basin=b,vertices=pts,arc_m=arc,chord_m=chord,sinuosity=arc/chord))
vedges={edge(s['a'],s['b']) for s in Vseg}
if len(vedges)!=len(Vseg): vfails.append(['duplicate_valley_edge'])
# Every path, declared tree, actual five-edge incoming chords.
children=defaultdict(list)
for q,p in parent.items(): children[p].append(q)
pathbad=[]; junctions=[]; route_ends=Counter()
for p in bed:
    q=p; seen=set()
    while q in parent and q not in seen: seen.add(q); q=parent[q]
    if q in seen or q!=roots.get(basin[p]): pathbad.append([p,q,basin[p]])
    else: route_ends[basin[p]]+=1
for j,cs in sorted(children.items()):
    if len(cs)==1:continue
    arms=[]
    for c in sorted(cs):
        seq=[j,c]
        while len(seq)<6 and len(children.get(seq[-1],[]))==1:seq.append(children[seq[-1]][0])
        arms.append(seq)
    phi=None
    if len(arms)==2 and all(len(a)==6 for a in arms):
        u=np.array(arms[0][-1])-j; v=np.array(arms[1][-1])-j
        phi=math.degrees(math.acos(max(-1.,min(1.,float(u@v)/math.hypot(*u)/math.hypot(*v)))))
    junctions.append(dict(junction=j,basin=basin[j],arms=arms,angle_deg=phi,pass_angle=bool(phi is not None and 45<=phi<=114)))
angfail=[j for j in junctions if not j['pass_angle']]
# Protected ridge graph, independently fixed heights.
crest={}; rseg=[]; rr={}; rfails=[]; rnames=defaultdict(set); allow={tuple(p) for p in S['allowed_ridge_junctions']}
for name,w in S['primary_ridges']+S['secondary_ridges']:
    allp=[]
    for (r0,c0,h0),(r1,c1,h1) in zip(w,w[1:]):
        pts=digit((r0,c0),(r1,c1)); L=[length(a,b) for a,b in zip(pts,pts[1:])]; total=sum(L); edgearc=0.; hh=[float(h0)]
        for dl in L:edgearc+=dl;hh.append(h0+(h1-h0)*(edgearc/total))
        hh[-1]=float(h1)
        for p,h in zip(pts,hh):
            if p in crest and abs(crest[p]-h)>1e-10:rfails.append(['ridge_height_conflict',p,crest[p],h,name])
            else: crest[p]=h
            rnames[p].add(name)
        rseg.extend(dict(name=name,a=a,b=b) for a,b in zip(pts,pts[1:]))
        allp.extend(pts if not allp else pts[1:])
    if len(allp)!=len(set(allp)):rfails.append(['self_repeated_ridge_node',name])
    rr[name]=allp
for p,names in rnames.items():
    if len(names)>1 and p not in allow:rfails.append(['unintended_ridge_junction',p,sorted(names)])
redges={edge(s['a'],s['b']) for s in rseg}
if len(redges)!=len(rseg):rfails.append(['duplicate_ridge_edge'])
vrshared=sorted(set(bed)&set(crest)); shared_edges=sorted(vedges&redges)
# Divide polygons; every authored valley in correct geographic region only.
P=rr['AB'][0]; assert P==rr['BC'][0]==rr['CA'][0]
polys={'A':rr['AB']+[(0,0),(N-1,0),rr['CA'][-1]]+rr['CA'][-2:0:-1],
       'B':rr['BC']+[(0,N-1),rr['AB'][-1]]+rr['AB'][-2:0:-1],
       'C':rr['CA']+[(N-1,N-1),rr['BC'][-1]]+rr['BC'][-2:0:-1]}
# Polygon horizontal area is exact and partition covers square; arcs share only P from collision checks.
area2=lambda pp:abs(sum(a[1]*b[0]-a[0]*b[1] for a,b in zip(pp,pp[1:]+pp[:1])))
poly_area={b:area2(pp)/2 for b,pp in polys.items()}
poly_bad=[dict(point=p,owner=basin[p],matches=[b for b,pp in polys.items() if inpoly(p,pp)]) for p in bed if [b for b,pp in polys.items() if inpoly(p,pp)]!=[basin[p]]]
outer_bad=[p for p in bed if outer(p) and p not in roots.values()]
extraneigh=sorted({edge(p,q) for p in bed for q in neigh(p) if q in bed}-vedges)
internear=[e for e in extraneigh if basin[e[0]]!=basin[e[1]]]
# Direction counts/lengths authored only. Non-intersection for lattice edges reduces to shared endpoints or opposite diag.
def direction(a,b):
    dr=b[0]-a[0];dc=b[1]-a[1]
    return 'NS' if dc==0 else 'EW' if dr==0 else 'diag_same' if dr*dc>0 else 'diag_opposite'
def dirsum(es):
    m=defaultdict(float)
    for a,b in sorted(es):m[direction(a,b)]+=length(a,b)
    t=sum(m.values());return {k:{'m':m[k],'pct':100*m[k]/t} for k in ('NS','EW','diag_same','diag_opposite')}
prot=vedges|redges
ccell=lambda r,c:((r,c),(r,c+1),(r+1,c+1),(r+1,c))
diagreq=defaultdict(set)
for a,b in sorted(prot):
    if direction(a,b).startswith('diag'):
        diagreq[(min(a[0],b[0]),min(a[1],b[1]))].add(direction(a,b))
conflicts=sorted([k for k,v in diagreq.items() if len(v)>1]); flip=sorted([k for k,v in diagreq.items() if v=={'diag_opposite'}]); flips=set(flip)
def faces(r,c):
    a,b,z,d=ccell(r,c)
    if (r,c) in conflicts:return []
    return [(a,b,d),(b,z,d)] if (r,c) in flips else [(a,b,z),(a,z,d)]
def plneigh(a):
    for b in neigh(a):
        k=(min(a[0],b[0]),min(a[1],b[1])); typ=direction(a,b)
        if typ in ('NS','EW') or (k not in conflicts and ((typ=='diag_opposite')==(k in flips))):yield b
local_cells=set(); local_F=set(); side=[]; facebad=[]
for typ,es in [('valley',vedges),('ridge',redges)]:
    for e in sorted(es):
        a,b=e
        if typ=='valley' and parent.get(a)!=b:a,b=b,a
        incident=[]
        for r in range(min(a[0],b[0])-1,max(a[0],b[0])+1):
            for c in range(min(a[1],b[1])-1,max(a[1],b[1])+1):
                if not(0<=r<N-1 and 0<=c<N-1):continue
                if not (a in ccell(r,c) and b in ccell(r,c)):continue
                local_cells.add((r,c))
                for f in faces(r,c):
                    local_F.add(f)
                    if a in f and b in f:incident.append(((r,c),f,next(q for q in f if q not in (a,b))))
        if len(incident)!=2 or orient(a,b,incident[0][2])*orient(a,b,incident[1][2])>=0:facebad.append(dict(kind=typ,edge=(a,b),incident=incident));continue
        for cell,f,q in incident:
            u=(b[0]-a[0],b[1]-a[1]);w=(q[0]-a[0],q[1]-a[1]); t=Q(u[0]*w[0]+u[1]*w[1],u[0]*u[0]+u[1]*u[1]); d=D*abs(orient(a,b,q))/math.hypot(*u)
            side.append(dict(kind=typ,edge=(a,b),q=q,cell=cell,face=f,t_nominal=str(t),d_nominal_m=d,geometry_pass=bool(0<=t<=1 and orient(*f)>0)))
base=dict(plan_sha256=sha(OUT/'PLAN.md'),spec_sha256=sha(OUT/'spec.json'),source_sha256=sha(__file__),source_stats_sha256=sha(OUT.parent/S['source_diagnostic']/'evidence.json'),grid_concept=[N,N],dx_m=D,seed_unused=S['seed_unused'],full_field_generated=False,solved=False,rendered=False,changed_existing=False,valley_graph=dict(nodes=len(bed),edges=len(vedges),roots=roots,root_path_counts=dict(route_ends),reach_table=vreaches,designed_junctions=junctions,direction_length=dirsum(vedges),authored_length_km=sum(length(*e) for e in vedges)/1000,failures=vfails,path_bad=pathbad,angle_failures=angfail,outer_bad=outer_bad,extra_samebasin_D8_neighbors=extraneigh,extra_interbasin_D8_neighbors=internear,basin_polygon_failures=poly_bad),ridge_graph=dict(nodes=len(crest),edges=len(redges),direction_length=dirsum(redges),chains=rr,failures=rfails,allowed_junctions=sorted(allow),polygon_areas_grid2=poly_area,poly_area_matches_square=sum(poly_area.values())==(N-1)**2),geometry=dict(shared_valley_ridge_vertices=vrshared,shared_edges=shared_edges,conflicting_diag_cells=conflicts,flipped_cells=flip,local_cells=sorted(local_cells),local_faces=sorted(local_F),nonpositive_local_faces=[f for f in local_F if orient(*f)<=0],face_incidence_or_side_failure=facebad,side_geometry_failure=[s for s in side if not s['geometry_pass']]))
structural=bool(vfails or rfails or vrshared or shared_edges or conflicts or pathbad or poly_bad or outer_bad or internear or facebad or not base['ridge_graph']['poly_area_matches_square'] or base['geometry']['nonpositive_local_faces'] or base['geometry']['side_geometry_failure'])
if structural:
    # Geometry undefined or conflicting; preserve all actual graph/cell checks, no arbitrary height repair. For valid subgraphs still document fixed height anchors, but do not evaluate candidate collar where graph invalid.
    base.update(status='HOLD_STRUCTURAL_GRAPH_OR_F_CONFLICT_NO_COLLAR_FIELD',pass_preflight=False,fixed_bed_vertices=[(p,h) for p,h in sorted(bed.items())],fixed_crest_vertices=[(p,h) for p,h in sorted(crest.items())],local_side_geometry=side,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    (OUT/'evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:base[k] for k in ('status','wall_s','peak_rss_mib')},indent=2)); print('STRUCTURAL COUNTS',dict(vfails=len(vfails),rfails=len(rfails),shared_v=len(vrshared),shared_e=len(shared_edges),diag=len(conflicts),path=len(pathbad),poly=len(poly_bad),outer=len(outer_bad),internear=len(internear),face=len(facebad),angle=len(angfail))); raise SystemExit(0)
# Collar points only; no full lattice allocation.
pts=sorted({(r,c) for p in bed for r in range(max(0,p[0]-R),min(N,p[0]+R+1)) for c in range(max(0,p[1]-R),min(N,p[1]+R+1))}); assert len(pts)<N*N
coords=np.asarray(pts,dtype=np.float64)*D; A=np.array([s['a'] for s in Vseg],dtype=np.float64)*D; B=np.array([s['b'] for s in Vseg],dtype=np.float64)*D; E=B-A; L2=np.einsum('ki,ki->k',E,E)
hA=np.array([s['hA'] for s in Vseg]); hB=np.array([s['hB'] for s in Vseg]); WL=np.array([s['left'] for s in Vseg]); WR=np.array([s['right'] for s in Vseg]); F64={}; vowner={}; minrec={}; mix=[]; minbad=[]
for b0 in range(0,len(pts),256):
    Pxy=coords[b0:b0+256];V=Pxy[:,None,:]-A[None,:,:];t=np.clip(np.einsum('nki,ki->nk',V,E)/L2[None,:],0.,1.);d=np.linalg.norm(V-t[:,:,None]*E[None,:,:],axis=2); sign=E[None,:,1]*V[:,:,0]-E[None,:,0]*V[:,:,1]; u=d/np.where(sign>=0,WL[None,:],WR[None,:]); Z=hA[None,:]+(hB-hA)[None,:]*t+1.4*(-np.expm1(-(u/25.)**2))+.14*(np.sqrt(u*u+35.**2)-35.); eligible=d<=R*D+1e-10;Z=np.where(eligible,Z,np.inf)
    for ix,p in enumerate(pts[b0:b0+len(Pxy)]):
        if not eligible[ix].any():continue
        ids=np.flatnonzero(eligible[ix]); bs=sorted({Vseg[int(k)]['basin'] for k in ids}); k=int(np.argmin(Z[ix])); val=float(Z[ix,k]); owner=Vseg[k]['basin']
        if len(bs)>1:mix.append(dict(point=p,basins=bs))
        vowner[p]=owner; minrec[p]=dict(point=p,owner=owner,covering_basins=bs,height_min_m=val,segment=k,t=float(t[ix,k]),distance_m=float(d[ix,k]),reach=Vseg[k]['name'])
        if p in bed:
            h=bed[p]; er=val-h; same32=np.float32(val).tobytes()==np.float32(h).tobytes()
            minrec[p].update(protected_bed_m=h,bed_error_m=er,bed_f32_bit_equal=same32)
            if abs(er)>1e-10 or not same32:minbad.append(minrec[p])
            F64[p]=h;vowner[p]=basin[p]
        else:F64[p]=val
# Ridge collar minimum fixed lower crest side; no fitting; record overlap conflict.
rcandidates=defaultdict(list)
for r in side:
    if r['kind']!='ridge' or r['q'] in crest:continue
    a,b=r['edge'];q=r['q'];t=Q(r['t_nominal']);h=(1-float(t))*crest[a]+float(t)*crest[b];delta=S['ridge_delta_scale_m']*(r['d_nominal_m']/D)**2;rcandidates[q].append(dict(edge=(a,b),crest_proj_m=h,delta_m=delta,candidate_m=h-delta))
rcollar={p:min(x['candidate_m'] for x in v) for p,v in rcandidates.items()}; overlap=sorted(set(F64)&(set(crest)|set(rcollar))); missing_valley=sorted(set(bed)-set(F64)); fixed={**rcollar,**crest,**F64}; assert len(fixed)<N*N
H={'f64':{p:float(h) for p,h in fixed.items()},'f32':{p:float(np.float32(h)) for p,h in fixed.items()}}
coord={k:{p:(Q.from_float(float(np.float32(p[0]*D) if k=='f32' else p[0]*D)),Q.from_float(float(np.float32(p[1]*D) if k=='f32' else p[1]*D))) for p in fixed} for k in H}
# Bound accounting. All D8 neighbor points must be in valley collar; all face q fixed.
bounds={k:defaultdict(lambda:[-math.inf,math.inf,[],[]]) for k in H}; routes={}; route_summary={}; missing_h=[]
def bound(k,p,lo,v,origin):
    a=bounds[k][p]
    if lo:
        if v>a[0]:a[0]=v
        a[2].append([float(v),origin])
    else:
        if v<a[1]:a[1]=v
        a[3].append([float(v),origin])
def wl(k,a,b):
    x=coord[k][a]; y=coord[k][b];return math.hypot(float(x[0]-y[0]),float(x[1]-y[1]))
for k,h in H.items():
    rrout=[]
    for i,p in sorted(parent.items()):
        for j in [i,p]+neigh(i):
            if j not in h:missing_h.append(['route',i,j]);continue
        if any(j not in h for j in [i,p]+neigh(i)):continue
        rows=[]; s=(h[i]-h[p])/length(i,p); sw=(h[i]-h[p])/wl(k,i,p); pn=set(plneigh(i))
        for q in neigh(i):
            if q==p:continue
            z=(h[i]-h[q])/length(i,q); low=h[i]-(s-MU)*length(i,q); m=s-z;ok=m>MU and abs(m-MU)>1e-12;bound(k,q,True,low,['D8',i,p]); row=dict(neighbor=q,margin=m,slack_m=h[q]-low,lower_m=low,pass_D8=bool(ok),true_PL=q in pn)
            if q in pn:
                zz=(h[i]-h[q])/wl(k,i,q);lw=h[i]-(sw-MU)*wl(k,i,q);mw=sw-zz;pok=mw>MU and abs(mw-MU)>1e-12;row.update(PL_margin=mw,PL_slack_m=h[q]-lw,PL_lower_m=lw,pass_PL=bool(pok));bound(k,q,True,lw,['PL_world',i,p])
            rows.append(row)
        ok=s>0 and sw>0 and p in pn and all(r['pass_D8'] and r.get('pass_PL',True) for r in rows)
        rrout.append(dict(donor=i,receiver=p,grade_D8=s,grade_PL_world=sw,PL_edge=p in pn,pass_route=bool(ok),neighbors=rows))
    routes[k]=rrout; route_summary[k]=dict(donors=len(rrout),failed=sum(not r['pass_route'] for r in rrout),failed_D8_neighbors=sum(not x['pass_D8'] for r in rrout for x in r['neighbors']),failed_PL_neighbors=sum(not x.get('pass_PL',True) for r in rrout for x in r['neighbors']),min_D8_margin=min(x['margin'] for r in rrout for x in r['neighbors']),min_PL_margin=min(x['PL_margin'] for r in rrout for x in r['neighbors'] if x['true_PL']))
for r in side:
    a,b=r['edge'];q=r['q'];t=Q(r['t_nominal']); flag=True
    for k,h in H.items():
        if any(p not in h for p in (a,b,q)):missing_h.append(['side',r['kind'],a,b,q]);flag=False;continue
        x,y,z=coord[k][a],coord[k][b],coord[k][q];u=[y[j]-x[j] for j in (0,1)];w=[z[j]-x[j] for j in (0,1)];tw=sum(u[j]*w[j] for j in (0,1))/sum(uu*uu for uu in u);ha,hb,hq=map(Q.from_float,(h[a],h[b],h[q])); hn=(1-t)*ha+t*hb;hw=(1-tw)*ha+tw*hb;vn=hq-hn;vw=hq-hw;valley=r['kind']=='valley'
        good=0<=tw<=1 and ((vn>0 and vw>0 and ha>hb) if valley else (vn<0 and vw<0));flag=flag and good
        bound(k,q,valley,float(hn),['face_nominal',r['kind'],a,b]);bound(k,q,valley,float(hw),['face_world',r['kind'],a,b]);r[k]=dict(t_world_exact=str(tw),Hq=h[q],projection_nominal_exact=str(hn),projection_world_exact=str(hw),delta_nominal_exact=str(vn),delta_world_exact=str(vw),delta_nominal_m=float(vn),delta_world_m=float(vw),pass_side=bool(good))
    r['pass_side']=bool(flag)
interval_rows={}; interval_summary={}; anchor_reach={}; ridge_lower={}
for k,h in H.items():
    rows=[]
    for p,(lo,hi,lows,highs) in sorted(bounds[k].items()):
        hp=h.get(p); good=lo<hi and hp is not None and lo<hp<hi
        rows.append(dict(point=p,lo_m=lo if math.isfinite(lo) else None,hi_m=hi if math.isfinite(hi) else None,value_m=hp,empty=bool(not lo<hi),pass_fixed=bool(good),lower_rows=lows,upper_rows=highs))
    interval_rows[k]=rows; interval_summary[k]=dict(checked=len(rows),empty=sum(r['empty'] for r in rows),fixed_outside=sum(not r['pass_fixed'] for r in rows),both_bounded=sum(r['lo_m'] is not None and r['hi_m'] is not None for r in rows))
    reachable=set(roots.values()); bad=[]
    for p in sorted(F64,key=lambda p:(h[p],p)):
        if p in reachable:continue
        if any(q in reachable and q in F64 and vowner[q]==vowner[p] and h[q]<h[p] for q in plneigh(p)):reachable.add(p)
        elif not outer(p):bad.append(p)
    anchor_reach[k]=dict(points=len(F64),reachable=len(reachable),interior_without_own_root_path=bad)
    crestbad=[];rcbad=[];rpotential=[];rlow=[];hmin=min(h.values())
    for p in sorted(set(crest)|set(rcollar)):
        if outer(p):continue
        if any(q in h and h[q]<h[p] for q in plneigh(p)):rlow.append(p);continue
        if p in crest:crestbad.append(p);continue
        available=[]
        for q in plneigh(p):
            if q in h:continue
            lo,hi,*_=bounds[k].get(q,[-math.inf,math.inf]);lo=max(lo,hmin);hi=min(hi,h[p])
            if lo<hi:available.append(q)
        if available:rpotential.append(dict(point=p,possible_free_lower=available))
        else:rcbad.append(p)
    ridge_lower[k]=dict(crest_without_fixed_lower=crestbad,ridge_collar_without_possible_lower=rcbad,ridge_collar_only_necessary_free_lower=rpotential,with_fixed_lower_count=len(rlow))
side_summary={k:{typ:dict(checked=sum(r['kind']==typ for r in side),failed=sum(r['kind']==typ and not r.get(k,{}).get('pass_side',False) for r in side),min_required_signed_delta_m=min((1 if typ=='valley' else -1)*r[k]['delta_world_m'] for r in side if r['kind']==typ and k in r)) for typ in ('valley','ridge')} for k in H}
good=not(angfail or mix or minbad or overlap or missing_valley or missing_h or any(x['failed'] for x in route_summary.values()) or any(not s['pass_side'] for s in side) or any(x['fixed_outside'] for x in interval_summary.values()) or any(x['interior_without_own_root_path'] for x in anchor_reach.values()) or any(x['crest_without_fixed_lower'] or x['ridge_collar_without_possible_lower'] for x in ridge_lower.values()))
base.update(status='W3_PREFLIGHT_PASS_FIELD_NOT_AUTHORIZED' if good else 'HOLD_W3_PREFLIGHT_NO_FIELD_NO_REPAIR',pass_preflight=bool(good),valley_collar=dict(candidate_points_examined=len(pts),fixed_points=len(F64),multi_basin_footprints=mix,min_bed_failures=minbad,missing_bed=missing_valley,all_anchor_rows=[minrec[p] for p in sorted(minrec)]),ridge_collar=dict(fixed_points=len(rcollar),overlap_with_valley=overlap,all_rows=[dict(point=p,chosen_height_m=rcollar[p],candidates=rcandidates[p]) for p in sorted(rcollar)]),fixed_anchor_summary=dict(count=len(fixed),min_m=min(fixed.values()),max_m=max(fixed.values()),fraction_of_concept_grid=len(fixed)/(N*N)),fixed_anchor_table=[dict(point=p,kind='valley_bed' if p in bed else 'valley_collar' if p in F64 else 'crest' if p in crest else 'ridge_collar',height_f64_m=H['f64'][p],height_f32_m=H['f32'][p]) for p in sorted(fixed)],missing_fixed_neighbor=missing_h,route_summary=route_summary,all_route_checks=routes,side_summary=side_summary,all_side_checks=side,interval_summary=interval_summary,all_interval_checks=interval_rows,valley_fixed_PL_reachability=anchor_reach,ridge_fixed_or_necessary_lower=ridge_lower,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
(OUT/'evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n')
print(json.dumps({k:base[k] for k in ('status','fixed_anchor_summary','route_summary','side_summary','interval_summary','wall_s','peak_rss_mib')},indent=2));print('other failures',dict(angle=len(angfail),mix=len(mix),bed=len(minbad),overlap=len(overlap),missing=len(missing_h),anchor_paths={k:len(x['interior_without_own_root_path']) for k,x in anchor_reach.items()},crest_lower={k:len(x['crest_without_fixed_lower']) for k,x in ridge_lower.items()},ridge_lower={k:len(x['ridge_collar_without_possible_lower']) for k,x in ridge_lower.items()}))
