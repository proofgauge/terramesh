# W9 independent saved-record verifier; no original solver/generation.
from pathlib import Path
from fractions import Fraction as Q
import math,json,hashlib,time
import numpy as np
base=Path("terramesh-w9-mfd-implicit-unit-private-20261225")
t0=time.perf_counter()
pins={"PLAN.md":"2b09819d3218378f66781081a4b8acb5915eea54a3d4b3856d456e0f37c7d0e3","probe.py":"ead59495b23ca74bc43824e4e6b03c31f6339663635c65cc44a17fbb3e97b227","evidence.json":"ba79d6e9b79d777cdb1cf4ab0e8437c957c42e606b78a7fad2943123ca1f6aff","preflight.json":"5434d4f1c5e45a23abec67eb58f54a77c93a649f92a0c5c04021913da4b110c1","run.log":"00e587c5a677cf8c84d653812722ccc4a16e96b42eb014029e62fed84461f3f4"}
assert all(hashlib.sha256((base/k).read_bytes()).hexdigest()==v for k,v in pins.items())
E=json.loads((base/"evidence.json").read_text()); pre=json.loads((base/"preflight.json").read_text())
assert E["status"]=="HOLD" and E["algebra_ledger_all_pass"] and E["hard_time_all_pass"] and E["grid_nondegenerate_continuity_pass"] and not E["MFD_all_time_metrics_no_worse"]
assert pre["status"]=="PASS" and pre["invalid_count"]==10 and pre["one_link_W8_bit_equal"]
close=lambda a,b,atol=1e-10,rtol=1e-12:np.testing.assert_allclose(a,b,atol=atol,rtol=rtol)
DX=31.25;K=.0007;M=.4;P=1.1
NB=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1))
count={"graphs":0,"links":0,"scalar_rows":0,"steps":0,"active":0,"inactive":0,"stale":0}
err={"weight":0.,"mass_row":0.,"terminal_area":0.,"solid_route":0.,"implicit_exact":0.,"oracle_position":0.}
def update(k,x):err[k]=max(err[k],abs(float(x)))
# Verify actual stored XY/F first, and derive exact incidence dual sites independent of graph.
def grid(n,g=None):
    xy=[(DX*c,DX*r) for r in range(n) for c in range(n)]
    if g is None: faces=[z for r in range(n-1) for c in range(n-1) for a in [r*n+c] for z in [(a,a+1,a+n+1),(a,a+n+1,a+n)]]
    else:assert g["xy"]==[list(p) for p in xy];faces=g["F"]
    assert len(faces)==2*(n-1)**2
    inc=set();mm=[Q(0)]*(n*n);area=Q(0);shape={}
    for a,b,c in faces:
        x,y=xy[a];u,v=xy[b];s,t=xy[c]
        D=(Q(u)-Q(x))*(Q(t)-Q(y))-(Q(v)-Q(y))*(Q(s)-Q(x));assert D==Q(DX)**2
        ar=D/2;area+=ar
        for j in (a,b,c):mm[j]+=ar/3
        for j,k in ((a,b),(b,c),(c,a)):inc.add(tuple(sorted((j,k))))
        key=tuple(sorted((a,b,c))); assert key not in shape;shape[key]=1
    exp={tuple(sorted(z)) for r in range(n-1) for c in range(n-1) for a in [r*n+c] for z in [(a,a+1,a+n+1),(a,a+n+1,a+n)]}
    assert set(shape)==exp and area==Q(DX*(n-1))**2
    adj=[];adjpl=[];bd=[];dual=[]
    for i in range(n*n):
        r,c=divmod(i,n);a=[];p=[]
        for dr,dc in NB:
            u,v=r+dr,c+dc
            if 0<=u<n and 0<=v<n:
                j=u*n+v; L=DX*math.sqrt(dr*dr+dc*dc);a.append([j,L])
                if tuple(sorted((i,j))) in inc:p.append([j,L])
        adj.append(a);adjpl.append(p);bd.append(r in (0,n-1) or c in (0,n-1));dual.append(DX**2*(.5 if r in(0,n-1) else 1)*(.5 if c in(0,n-1) else 1))
    pl=list(map(float,mm));assert sum(mm)==area and sum(map(Q,dual))==area
    if g:
        assert adj==g["adj"] and adjpl==g["adj_pl"] and dual==g["dual"] and bd==g["boundary"]
        close(pl,g["dual_pl"],1e-12)
    return adj,adjpl,dual,pl,bd
adj,adjpl,dual,pl,bd=grid(5,E["actual_grid_geometry"])
# No recalculation of solver trajectories; every graph checked from stored H/links/A via
# independent incoming-row recurrence and terminal absorption. Power law independently normalized.
def check_graph(g,H,adj,mass,bd,method,extra=None):
    n=len(H);extra=[0.]*n if extra is None else extra
    assert g["H"]==H and len(g["A"])==n and len(g["links"])==n
    assert all(math.isfinite(h) for h in H) and all(a>0 and math.isfinite(a) for a in g["A"])
    order=sorted(range(n),key=lambda i:(H[i],i));assert g["order"]==order
    A=g["A"];ls=g["links"];incoming=[[] for i in range(n)]; count["graphs"]+=1
    for i in range(n):
        # Strict sign from exact represented height; compare D8 squared grades via exact
        # rational distance squared (Pythagorean DX for stored XY, fork cardinal).
        cand=[(j,L,(Q(H[i])-Q(H[j]))**2/(Q(DX)**2*(1 if L==DX else 2))) for j,L in adj[i] if not bd[i] and Q(H[i])>Q(H[j])]
        if not cand: assert not ls[i];continue
        if method=="D8":
            j,L,_=max(cand,key=lambda z:z[2]);assert ls[i]==[[j,L,1.]]
        else:
            pw=[float(sq)**(.5*P) for j,L,sq in cand];su=math.fsum(pw)
            want=[[j,L,v/su] for (j,L,sq),v in zip(cand,pw)]
            assert [(j,L) for j,L,w in ls[i]]==[(j,L) for j,L,w in want]
            for a,b in zip(ls[i],want):
                update("weight",a[2]-b[2]);assert abs(a[2]-b[2])<=1e-14 and a[2]>0
        assert abs(math.fsum(w for j,L,w in ls[i])-1)<=1e-14
        for j,L,w in ls[i]:
            assert H[j]<H[i]
            incoming[j].append((i,w));count["links"]+=1
    for i in range(n):
        want=math.fsum([mass[i],extra[i]]+[A[j]*w for j,w in incoming[i]])
        update("mass_row",A[i]-want);close(A[i],want,1e-10)
    # Terminal absorption probabilities independent of accumulated areas.
    p=[0.]*n
    for i in order:
        p[i]=float(bd[i]) if not ls[i] else math.fsum(w*p[j] for j,L,w in ls[i])
    total=math.fsum(a+b for a,b in zip(mass,extra));exp=math.fsum((a+b)*v for a,b,v in zip(mass,extra,p));ret=total-exp
    close(total,g["area_input"]);close(exp,g["area_export"]);close(ret,g["area_retained"])
    update("terminal_area",exp-g["area_export"]);update("terminal_area",ret-g["area_retained"])
    assert abs(g["area_export"]+g["area_retained"]-total)<=1e-10*max(total,1)
    return p
def check_step(st,H,g,mass,bd,prob,dt):
    assert st["dt"]==dt
    z=st["H"];A=g["A"];ls=g["links"];assert len(H)==len(z)
    count["steps"]+=1;clips=stale=0
    for i in range(len(H)):
        q=Q(H[i]);v=Q(z[i])
        assert 0<=v<=q and math.isfinite(z[i])
        if bd[i] or not ls[i]:
            assert v==q;continue
        count["scalar_rows"]+=1
        # Evaluate the actual residual and active set with exact dyadic stored
        # q,z,r and independently correctly formed f64 alpha.
        params=[(Q(z[j]),Q(K*dt*A[i]**M*w/L)) for j,L,w in ls[i]]
        active=[(r,a) for r,a in params if v>r];inactive=len(params)-len(active)
        clips+=inactive;stale+=sum(H[i]<=H[j] for j,L,w in ls[i])
        count["active"]+=len(active);count["inactive"]+=inactive
        F=v-q+sum((a*(v-r) for r,a in active),Q(0))
        update("implicit_exact",F);assert abs(F)<=Q(1,10**10)
        # Exact fixed active-set algebra is a readback of stored z, not alternate stepping.
        x=(q+sum((r*a for r,a in active),Q(0)))/(1+sum((a for r,a in active),Q(0)))
        update("oracle_position",x-v);assert abs(x-v)<=Q(1,10**10)
        assert all(x>=r-Q(1,10**10) for r,a in active)
        assert all(x<=r+Q(1,10**10) for r,a in params if v<=r)
    assert clips==st["active_clip_count"] and stale==st["stale_original_edges"];count["stale"]+=stale
    solid=[a*(h-v) for a,h,v in zip(mass,H,z)];rem=math.fsum(solid)
    vb=math.fsum(a*h for a,h in zip(mass,H));va=math.fsum(a*v for a,v in zip(mass,z))
    exported=math.fsum(s*p for s,p in zip(solid,prob));retained=rem-exported
    close([rem,vb,va,exported,retained],[st[k] for k in ("removed","volume_before","volume_after","solid_export_bookkeeping","solid_retained_bookkeeping")])
    update("solid_route",exported-st["solid_export_bookkeeping"]);update("solid_route",retained-st["solid_retained_bookkeeping"])
    assert abs(va-vb+rem)<=1e-10*max(abs(vb)+rem,1)
def raw_check(raw,H,adj,adjpl,mass,masspl,bd):
    for typ,a,m in [("D8",adj,mass),("PL",adjpl,masspl)]:
        for prec in ("f64","f32"):
            h=H if prec=="f64" else np.array(H,dtype=np.float32).astype(float).tolist()
            g=raw[prec+"_"+typ];check_graph(g,h,a,m,bd,"D8")
            assert g["interior_stops"]==sum(not bd[i] and not row for i,row in enumerate(g["links"]))
            close(g["outlet_fraction"],g["area_export"]/g["area_input"],1e-15)
            assert g["active_025_count"]==sum(a>=250000 for a in g["A"])==0
# Scalar preflight exact known root residual.
for row in pre["scalar"]:
    q=Q(row["q"]);z=Q(row["z"]);p=[(Q(r),Q(a)) for r,a in zip(row["r"],row["alpha"])]
    assert abs(z-q+sum((a*max(z-r,0) for r,a in p),Q(0)))<=Q(1,10**13)
    close(row["z"],row["fraction"],1e-14);close(row["z"],row["bisection"],1e-14)
aa,ap,ma,mp,b=grid(3)
for item in pre["flat_pit"]:
    H=item["H"];g=item["flow"];p=check_graph(g,H,aa,ma,b,item["method"])
    check_step(item["erode"],H,g,ma,b,p,80.)
    assert g["area_retained"]==DX**2 and item["erode"]["H"]==H
    raw_check(item["raw"],H,aa,ap,ma,mp,b)
fork=E["analytic_fork_definition"];fa=fork["adj"];fm=fork["mass"];fb=fork["boundary"];fe=fork["external_area"]
assert fa==[[[1,DX],[2,DX]],[[3,DX]],[[3,DX]],[]] and fm==[DX**2]*4 and fb==[False,False,False,True] and fe==[100*DX**2,0,0,0]
def metric(z,w,removed,removed_ref):
    delta=np.array(z)-w
    return dict(rms_m=float(np.sqrt(np.mean(delta*delta))),max_m=float(np.max(abs(delta))),removed_relative=abs(removed-removed_ref)/max(1,abs(removed_ref)))
computed={}
for group,a,m,b,x in [("fork",fa,fm,fb,fe),("grid",adj,dual,bd,None)]:
    for key,row in E[group].items():
        eps=float(key);H=[20.,10-eps,10+eps,0.] if group=="fork" else [0]*5+[0,11.7,11.3,11.1,0]+[0,9-eps,10,9+eps,0]+[0,11.2,11.6,11.4,0]+[0]*5
        if group=="grid":raw_check(row["raw_initial"],H,adj,adjpl,dual,pl,bd)
        for method in ("D8","MFD"):
            r=row[method];g=r["initial"];p=check_graph(g,H,a,m,b,method,x)
            check_step(r["coarse"],H,g,m,b,p,80.);check_step(r["half1"],H,g,m,b,p,40.)
            h=r["half1"]["H"];g2=r["half2_graph"];p2=check_graph(g2,h,a,m,b,method,x)
            check_step(r["fine"],h,g2,m,b,p2,40.);check_step(r["frozen_second"],h,g,m,b,p,40.)
            v=r["half1"]["removed"];b2=r["fine"]["removed"];f=r["frozen_second"]
            met=metric(r["coarse"]["H"],r["fine"]["H"],r["coarse"]["removed"],v+b2)
            fr=metric(r["fine"]["H"],f["H"],v+b2,v+f["removed"])
            for vals,orig in [(met,r["timestep_metrics"]),(fr,r["recomputed_vs_frozen"])]:
                for k in vals:close(vals[k],orig[k],1e-13)
            assert met["rms_m"]<=2 and met["max_m"]<=10 and met["removed_relative"]<=.05 and r["hard_time_pass"]
            computed[(group,eps,method)]=met
            if group=="grid":
                raw_check(r["raw_coarse"],r["coarse"]["H"],adj,adjpl,dual,pl,bd)
                raw_check(r["raw_fine"],r["fine"]["H"],adj,adjpl,dual,pl,bd)
# Zero-gradient negative and one-positive vanish fixtures: check explicit retention/switch.
for group in ("negative_singular","zero_crossing"):
    for key,row in E[group].items():
        eps=float(key);H=[20.,20-eps,20+eps,0.] if group=="negative_singular" else [20.,10.,20+eps,0.]
        for method in ("D8","MFD"):
            r=row[method];g=r["flow"];p=check_graph(g,H,fa,fm,fb,method,fe);check_step(r["step"],H,g,fm,fb,p,80.)
            if group=="negative_singular":
                if eps==0:assert g["links"][0]==[] and g["area_retained"]==101*DX**2 and g["area_export"]==3*DX**2
                else:assert g["links"][0]==[[1 if eps>0 else 2,DX,1.]] and g["area_retained"]==0
for eps in (1e-6,1e-4,.01):
    g=E["fork"][str(eps)]["MFD"]["initial"];h=E["fork"][str(-eps)]["MFD"]["initial"]
    w=g["links"][0][0][2];z=h["links"][0][0][2]
    analytic=(10+eps)**P/((10+eps)**P+(10-eps)**P)
    assert abs(w-analytic)<=1e-14 and abs(w-z)<=.111*eps and abs(w+z-1)<=1e-14
    weak=E["zero_crossing"][str(-eps)]["MFD"]["flow"]["links"][0][1][2]
    assert math.isclose(weak,eps**P/(10**P+eps**P),abs_tol=1e-14)
    assert len(E["zero_crossing"][str(eps)]["MFD"]["flow"]["links"][0])==1
    print("tie",eps,"weight_jump",abs(w-z),"weak_link",weak)
cc={}
for method in ("D8","MFD"):
    rows=[]
    for eps in (.01,.0001,.000001):
        p=E["grid"][str(eps)][method];n=E["grid"][str(-eps)][method]
        a=max(abs(a-b) for a,b in zip(p["initial"]["A"],n["initial"]["A"]))/p["initial"]["area_input"]
        z=max(abs(a-b) for a,b in zip(p["coarse"]["H"],n["coarse"]["H"]))
        rows.append([a,z])
    cc[method]=rows
    for a,b in zip(rows,E["grid_continuity"][method]):close(a,[b["Amax_over_total"],b["zmax"]],1e-15)
assert all(all(b<=.1*a+1e-14 for a,b in zip(cc["MFD"][i-1],cc["MFD"][i])) for i in (1,2))
worse=[]
for row in E["all_time_rows"]:
    key=(row["fixture"],row["eps"]);d=computed[key+("D8",)];m=computed[key+("MFD",)]
    w=[k for k in d if m[k]>d[k]+1e-12]
    assert row["MFD_worse"]==w and row["hard_both"]
    if w:worse.append((key,w))
assert len(worse)==7 and all(group=="fork" and w==["removed_relative"] for (group,eps),w in worse)
single=E["scalar_timestep"];q,r=20.,10.;la=K*80*(101*DX**2)**M/DX
close([la,r+(q-r)/(1+la),r+(q-r)/(1+la/2)**2],[single["lambda80"],single["full"],single["half_twice"]],1e-14)
print("counts",count,"maxerrors",err,"wall",time.perf_counter()-t0)
print("grid continuity",cc)
print("eps0 fork",computed[("fork",0.,"D8")],computed[("fork",0.,"MFD")])
print("eps0 grid",computed[("grid",0.,"D8")],computed[("grid",0.,"MFD")])
print("time comparative failure",worse,"original status",E["status"])
