# W10 independent stored finite-water audit. No import/runner/time stepping.
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,math,json,struct,time
p=Path("terramesh-w10-finite-water-unit-private-20261225")
t0=time.perf_counter()
pins={"PLAN.md":"8ea53f1804ed4e6615d89eeecf34b614c0bfdbe51ff82f3b0b12b0e583ae2876","probe.py":"5e73d762386f96ce1d7d58da2c33cc9adb8582eb4dac13c2a2f2f26dc84835dd","preflight.json":"0c87ad0577075cd604bd37c345a9c2e65bff91981b017731a176c1766b7bb615","evidence.json":"eedd7d36190b9067250a9eb7c6551e5a849dbe1a0cafb46f6d015d6bcc503047","run.log":"60d68083d6e5ece53e3921aa7d634189f435a5efc1d93b84e7d2b7326db2b1d1"}
assert all(hashlib.sha256((p/k).read_bytes()).hexdigest()==v for k,v in pins.items())
E=json.loads((p/"evidence.json").read_text());P=json.loads((p/"preflight.json").read_text())
assert E["status"]=="HOLD" and E["hard_conservation_Fr_positive_pass"] and not E["numerical_convergence_all_pass"] and E["delta_abs_all_pass"]
assert P["status"]=="PASS" and P["invalid_rejections"]==13
DX=31.25;A=DX*DX;N=.05;G=9.81
def close(a,b,abs_tol=1e-13,rel_tol=1e-12):assert math.isclose(a,b,abs_tol=abs_tol,rel_tol=rel_tol),(a,b)
def vec(a,b,abs_tol=1e-13,rel_tol=1e-12):
    assert len(a)==len(b)
    for x,y in zip(a,b):close(x,y,abs_tol,rel_tol)
def bits(a,b):return struct.pack("<"+"d"*len(a),*a)==struct.pack("<"+"d"*len(b),*b)
def en(b,a,V):return math.fsum(v*(bb+v/(2*aa)) for v,bb,aa in zip(V,b,a))
def exact_en(b,a,V):return sum((Q(v)*Q(bb)+Q(v)**2/(2*Q(aa)) for v,bb,aa in zip(V,b,a)),Q(0))
stats=Counter();limits=Counter()
maxima=Counter()
def m(k,v):maxima[k]=max(maxima[k],abs(float(v)))
def hydro(b,a,edges,V,delta,flux,dt,theta):
    # Independent direct Manning-style signed-gradient expression.
    eta=[bb+v/aa for bb,aa,v in zip(b,a,V)];h=[v/aa for v,aa in zip(V,a)]
    ce=[[] for _ in V];out=[[] for _ in V];net=[Q(0) for _ in V];diss=[];Fr=[]
    neighbors=[[v] for v in eta]
    assert len(flux["faces"])==len(edges)
    for edge,fc in zip(edges,flux["faces"]):
        i,j,l,d=edge;assert fc[:4]==list(edge) and 0<=i<j<len(V) and l>0 and d>0
        de=eta[i]-eta[j];s=de/d;hf=max(0,max(eta[i],eta[j])-max(b[i],b[j]))
        # ((s²+δ²)^.25) rather than nested hypot sqrt.
        q=l/N*hf**(5/3)*s/(s*s+delta*delta)**.25 if hf>0 else 0.
        c=l/N/d*hf**(5/3)/(s*s+delta*delta)**.25 if hf>0 else 0.
        f=abs(q)/(l*hf*math.sqrt(G*hf)) if hf>0 else 0.
        vec(fc[4:],[hf,s,c,q,f],1e-14);m("f_exact_formula",q-fc[7]);m("c_formula",c-fc[6]);m("Fr",f)
        assert (fc[7]==0 if hf==0 else fc[6]>0) and fc[7]*de>=0 and f<=.5
        if fc[7]!=0:
            k=i if fc[7]>0 else j;assert V[k]>0 and hf<=h[k]+1e-12
        c0,q0=fc[6],fc[7]
        ce[i].append(c0);ce[j].append(c0);neighbors[i].append(eta[j]);neighbors[j].append(eta[i])
        if q0>0:out[i].append(q0)
        elif q0<0:out[j].append(-q0)
        # Exact binary represented antisymmetric transfer and actual signed balance.
        dq=Q(dt)*Q(q0);net[i]-=dq;net[j]+=dq
        diss.append(Q(dt)*Q(c0)*(Q(eta[i])-Q(eta[j]))**2);Fr.append(f)
        stats["faces"]+=1
        if q0==0:stats["zero_flux_faces"]+=1
        if hf==0:stats["dry_faces"]+=1
    assert sum(net)==0
    dV=flux["dV"];vf=flux["V"];vec(dV,list(map(float,net)),1e-13)
    # Readback compare represented state addition rather than evolving an alternate trajectory.
    for i,(v,d,u) in enumerate(zip(V,dV,vf)):
        close(v+d,u,1e-13);m("antisymmetric_update_m3",Q(u)-Q(v)-net[i])
        assert u>=0 and u>=v*(1-theta)-1e-12*max(1.,v)
    cs=list(map(math.fsum,ce));os=list(map(math.fsum,out))
    cz=[dt*c/aa for c,aa in zip(cs,a)];oz=[dt*o/v if v>0 else 0. for o,v in zip(os,V)]
    assert all(v>0 or o==0 for v,o in zip(V,os))
    assert max(cz)<=theta+1e-12 and max(oz)<=theta+1e-12
    close(max(cz),flux["max_CFL"]);close(max(oz),flux["max_out_fraction"]);close(max(Fr,default=0),flux["max_Fr"],1e-14)
    m("CFL",max(cz));m("out_fraction",max(oz))
    for i,cc in enumerate(cs):
        # Old-Eta convex coefficient; includes endpoints on dry crest even if C=0.
        val=b[i]+vf[i]/a[i];assert min(neighbors[i])-1e-12<=val<=max(neighbors[i])+1e-12
        close(val,flux["eta_flux"][i],1e-14)
    vec(eta,flux["eta_before"],1e-14)
    qterm=sum((v*v/(2*Q(aa)) for v,aa in zip(net,a)),Q(0));dterm=sum(diss,Q(0))
    e0,ef=exact_en(b,a,V),exact_en(b,a,vf)
    mr=abs(sum(map(Q,vf))-sum(map(Q,V)))/max(Q(1),sum(map(Q,V)))
    resid=abs(ef-e0+dterm-qterm)/max(Q(1),abs(e0)+abs(ef)+dterm+qterm)
    bound=max(Q(0),ef-e0+(1-Q(theta))*dterm)/max(Q(1),abs(e0)+dterm)
    assert mr<=Q(1,10**10) and resid<=Q(1,10**10) and bound<=Q(1,10**10)
    assert qterm<=Q(theta)*dterm+Q(1,10**12)
    m("flux_mass_rel",mr);m("flux_E_id_rel",resid);m("flux_E_bound_rel",bound)
    vec([float(e0),float(ef),float(dterm),float(qterm)],[flux[k] for k in ("E_before","E_flux","dissipation_linear","energy_quadratic")],1e-12)
    assert all(flux[k]<=1e-10 for k in ("mass_residual","energy_identity_residual","energy_bound_excess"))
    return cs,os,float(-dterm+qterm)
def source(b,a,V,t,tn,events,src):
    allsrc={k:[Q(0)]*len(V) for k in ("rain","inflow","outflow")}
    for k,i,l,r,rate in events:
        dur=max(Q(0),min(Q(tn),Q(r))-max(Q(t),Q(l)))
        allsrc[{"rain":"rain","in":"inflow","out":"outflow"}[k]][i]+=dur*Q(rate)
    for k in allsrc:vec(src[k],list(map(float,allsrc[k])),1e-13)
    dv=[rr+si-so for rr,si,so in zip(*[allsrc[k] for k in ("rain","inflow","outflow")])]
    vn=src["V"];vec(src["source_dV"],list(map(float,dv)),1e-13)
    for v,d,u in zip(V,dv,vn):
        assert Q(v)+d>=0 and u>=0;close(u,float(Q(v)+d),1e-13)
    E0=exact_en(b,a,V);En=exact_en(b,a,vn)
    predicted=sum(((Q(bb)+Q(v)/Q(aa))*d+d*d/(2*Q(aa)) for bb,v,aa,d in zip(b,V,a,dv)),Q(0))
    sd={k:sum(v,Q(0)) for k,v in allsrc.items()}
    mr=abs(sum(map(Q,vn))-sum(map(Q,V))-sum(dv))/max(Q(1),sum(map(Q,V))+sum(sd.values()))
    er=abs(En-E0-predicted)/max(Q(1),abs(En)+abs(E0)+abs(predicted))
    assert mr<=Q(1,10**10) and er<=Q(1,10**10)
    m("source_mass_rel",mr);m("source_E_rel",er)
    close(src["E_after"],float(En),1e-12);close(src["source_energy_predicted"],float(predicted),1e-12)
    assert src["source_mass_residual"]<=1e-10 and src["source_energy_residual"]<=1e-10
    return sd,predicted
def runcheck(R,b,h0,events,times,theta,delta,tag):
    a=[A]*len(b);ed=[[i,i+1,DX,DX] for i in range(len(b)-1)]
    assert R["b"]==b and R["area"]==a and R["edges"]==ed and R["events"]==events and R["theta"]==theta and R["delta"]==delta
    assert R["bed_sha256"]==hashlib.sha256(struct.pack("<"+"d"*len(b),*b)).hexdigest()
    assert R["initial_h"]==h0 and bits(R["initial_V"],[A*x for x in h0])
    assert R["step_count"]==len(R["steps"])
    V=R["initial_V"];cum={k:Q(0) for k in ("rain","inflow","outflow","flux_energy","source_energy")};V0=sum(map(Q,V));E0=exact_en(b,a,V)
    t=0.;milestones=sorted(set(times)|{v for event in events for v in event[2:4] if 0<v<times[-1]})
    snap={e["t"]:e for e in R["snaps"]};assert list(snap)==times
    def checksnap(s,V):
        assert bits(s["V"],V);vec(s["h"],[v/aa for v,aa in zip(V,a)],1e-15)
        vec(s["eta"],[bb+v/aa for bb,aa,v in zip(b,a,V)],1e-15)
    checksnap(snap[0.],V)
    for st in R["steps"]:
        assert st["t"]==t
        tn=st["tn"];dt=st["dt"];assert dt==tn-t and dt>0
        target=next(v for v in milestones if v>t);assert tn<=target
        ce,oe,ef=hydro(b,a,ed,V,delta,st["flux"],dt,theta)
        candidates=[(theta*20.,"fixed_cap"),(target-t,"event_or_snapshot")]
        candidates.extend((theta*aa/c,"conductance") for c,aa in zip(ce,a) if c>0)
        candidates.extend((theta*v/o,"donor") for v,o in zip(V,oe) if o>0)
        dd,why=min(candidates,key=lambda x:x[0]);tn0=target if dd==target-t else t+dd
        # Exact min schedule from stored coefficients and prescribed clocks; ties are labeled first.
        assert tn0==tn,(tag,t,tn,tn0,why)
        limits[why]+=1;stats["steps"]+=1
        cum["flux_energy"]+=Q(ef)
        sd,es=source(b,a,st["flux"]["V"],t,tn,events,st["source"])
        cum["source_energy"]+=es
        for k in sd:cum[k]+=sd[k]
        V=st["source"]["V"]
        for k,v in cum.items():close(float(v),st["cumulative"][k],1e-11)
        vm=sum(map(Q,V));ee=exact_en(b,a,V)
        mr=abs(vm-V0-cum["rain"]-cum["inflow"]+cum["outflow"])/max(Q(1),V0+cum["rain"]+cum["inflow"]+cum["outflow"])
        er=abs(ee-E0-cum["flux_energy"]-cum["source_energy"])/max(Q(1),abs(E0)+abs(cum["flux_energy"])+abs(cum["source_energy"]))
        assert mr<=Q(1,10**10) and er<=Q(1,10**10)
        assert st["cumulative_mass_residual"]<=1e-10 and st["cumulative_energy_residual"]<=1e-10
        m("cum_mass_rel",mr);m("cum_E_rel",er)
        t=tn
        if t in snap:checksnap(snap[t],V)
    assert t==times[-1]
    for k in ("rain","inflow","outflow"):
        close(R["source_expected"][k],float(cum[k]),1e-12);close(R["source_actual"][k],float(cum[k]),1e-12)
    assert R["source_exact_residual"]<=1e-10
    # Verify source totals independent closed form; no implicit export.
    for k in ("rain","inflow","outflow"):
        want=sum((Q(rate)*max(Q(0),min(Q(times[-1]),Q(r))-max(Q(0),Q(l))) for tag,i,l,r,rate in events if {"rain":"rain","in":"inflow","out":"outflow"}[tag]==k),Q(0))
        close(float(want),float(cum[k]),1e-12)
    stats["runs"]+=1
    return V
# Preflight source-only events and scalar/datum/mirror controls stored.
runcheck(P["source_boundary"],[0.],[.0625],[["rain",0,0.,16.,A/32768],["in",0,0.,8.,.0625],["out",0,8.,16.,.03125]],[0.,8.,16.],.4,1e-6,"preflight-source")
assert P["source_boundary"]["snaps"][-1]["V"]==[P["source_expected_V"]] and P["source_expected_V"]==A*.0625+A*16/32768+.5-.25
V=[A*.125,A*.0625];a=[A,A];ed=[[0,1,DX,DX]]
hydro([0.,0.],a,ed,V,1e-6,P["scalar_actual"],.25,.4);hydro([8.,8.],a,ed,V,1e-6,P["datum_shift"],.25,.4)
assert bits(P["scalar_actual"]["V"],P["datum_shift"]["V"]) and P["mirror_flux"]==-P["scalar_actual"]["faces"][0][7] and P["tiny_flux"]>0 and P["dry_crest_flux"]==0
# 9 named fixtures × 4 fixed time/regularization settings.
defs={"lake":([0,1/32,1/8,1/16,1/64],[3/32,1/16,0.,1/32,5/64],[],[0.,10.,30.,60.])}
for eps in (0.,-1e-6,1e-6,-1e-4,1e-4,-1e-2,1e-2):defs["mirror_"+str(eps)]=([0.,0.],[.0625+eps/2,.0625-eps/2],[],[0.,2.,5.,10.])
defs["rain_crest"]=([0.,1/32,0.],[1/64,0.,0.],[["rain",0,0.,1024.,A/32768]],[0.,256.,512.,640.,768.,1024.,1536.])
configs={"coarse":(.4,1e-6),"mid":(.2,1e-6),"fine":(.1,1e-6),"delta_half":(.1,5e-7)}
assert set(E["result"])==set(defs) and all(set(rows)==set(configs) for rows in E["result"].values())
begin=dict(stats)
for name,definition in defs.items():
    for tag,(theta,delta) in configs.items():
        R=E["result"][name][tag];runcheck(R,*definition,theta,delta,name+tag)
        if name in ("lake","mirror_0.0"):
            assert all(bits(st["source"]["V"],R["initial_V"]) and all(fc[7]==0 for fc in st["flux"]["faces"]) for st in R["steps"])
assert stats["runs"]-begin["runs"]==36
for tag,(theta,delta) in configs.items():
    last=0
    for eps in (1e-6,1e-4,.01):
        a=E["result"]["mirror_"+str(eps)][tag];b=E["result"]["mirror_"+str(-eps)][tag]
        pa=a["steps"][0]["flux"]["faces"][0];pb=b["steps"][0]["flux"]["faces"][0]
        assert pa[7]>last and pa[7]==-pb[7];last=pa[7]
        for s,t in zip(a["snaps"],b["snaps"]):vec(s["h"],t["h"][::-1],1e-14,0.)
        ss=pa[5];ratio=(ss*ss/(ss*ss+delta*delta))**.25
        row=next(i for i in E["mirror_attenuation"] if i["tag"]==tag)
        match=next(i for i in row["mirror"] if i["eps"]==eps)
        close(ratio,match["attenuation"],1e-14);close(pa[7],match["flux"],1e-14)
    R=E["result"]["rain_crest"][tag];early=[st for st in R["steps"] if st["tn"]<=512]
    assert all(st["source"]["V"][1:]==[0.,0.] for st in early)
    assert early[-1]["tn"]==512 and early[-1]["source"]["V"]==[A/32,0.,0.]
    first=next(st["t"] for st in R["steps"] if st["flux"]["faces"][0][7]>0)
    final=R["snaps"][-1]["V"]
    assert 512<first<=512+theta*20 and final[2]>0 and R["source_actual"]["rain"]==A/32
    row=E["fixture_gates"][tag];assert first==row["first_flux_time_s"] and final[2]==row["downstream_V_end"] and R["step_count"]==row["rain_step_count"]
    print("rain",tag,"steps",R["step_count"],"cross",first,"water_end",final)
def error(x,y):
    pairs=[(abs(a-b),s["t"],i,a,b) for s,t in zip(x["snaps"],y["snaps"]) for i,(a,b) in enumerate(zip(s["h"],t["h"]))]
    return max(pairs)
fails=[]
for name,rows in E["result"].items():
    ec=error(rows["coarse"],rows["mid"]);ef=error(rows["mid"],rows["fine"]);de=error(rows["fine"],rows["delta_half"])
    conv=ef[0]<=.75*ec[0]+1e-12 and ef[0]<=.0005
    row=E["scores"][name];vec([ec[0],ef[0],de[0]],[row[k] for k in ("coarse_mid_sup_m","mid_fine_sup_m","fine_delta_half_sup_m")],1e-15,0)
    assert conv==row["convergence_pass"] and ((de[0]<=.0001)==row["delta_abs_pass"])
    if not conv:fails.append(name);print("convergence HOLD",name,"coarse-mid",ec,"mid-fine",ef,"ratio",ef[0]/ec[0],"step_counts",{k:v["step_count"] for k,v in rows.items()})
assert sorted(fails)==["mirror_-0.01","mirror_0.01"]
for eps in (1e-6,1e-4,.01):
    r=E["result"]["mirror_"+str(eps)]
    a=r["fine"]["steps"][0]["flux"]["faces"][0];b=r["delta_half"]["steps"][0]["flux"]["faces"][0];ss=a[5];ratio=b[7]/a[7]
    close(ratio,((ss*ss+1e-12)/(ss*ss+2.5e-13))**.25,1e-14)
    if abs(ss)>=1e-5:assert ratio<=1.0019
    print("delta",eps,"F",a[7],"ratio",ratio,"attenuation",(ss*ss/(ss*ss+1e-12))**.25)
print("counts including one source and two flux preflight controls",dict(stats), "matrix_only",dict(Counter(stats)-Counter(begin)), "adaptive",dict(limits),"maxima",dict(maxima),"time",time.perf_counter()-t0)
print("HOLD retained. No sediment/terrain/real hydraulic calibration, or original runner.")
