# Independent stored-only W10-Nested audit. No original runner/time stepping.
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D,localcontext
from collections import Counter
import hashlib,math,json,struct,time
import numpy as np
p=Path("terramesh-w10-nested-time-unit-private-20261225")
t0=time.perf_counter()
pins={"PLAN.md":"4ac47c5261de58d7146e1f2d43fd570a0f648290367957bf57ee1d589dd02c23","probe.py":"5ccd498266d7d693f7f9e6ab66535a3b977060367fab5be729bd8281c50c6318","preflight.json":"e9830abb9fa33ac30ad7544baac0d3039f5bb5c16b0a165300527a89a901aa81","evidence.json":"25d97d1b824418eaeed99e70eda75f8126816429d100dd06d17b9b486fe20def","run.log":"1eb8e7aab6109e100a97650fbf112db7480d24bc24fb5a6a6b97e87ca2891f28"}
sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
assert all(sha(p/k)==v for k,v in pins.items())
E=json.loads((p/"evidence.json").read_text());P=json.loads((p/"preflight.json").read_text())
oldbase=p.parent/"terramesh-w10-finite-water-unit-private-20261225"
assert sha(oldbase/"probe.py")=="5e73d762386f96ce1d7d58da2c33cc9adb8582eb4dac13c2a2f2f26dc84835dd"
assert sha(oldbase/"evidence.json")=="eedd7d36190b9067250a9eb7c6551e5a849dbe1a0cafb46f6d015d6bcc503047"
old=json.loads((oldbase/"evidence.json").read_text())
assert old["status"]=="HOLD" and not old["numerical_convergence_all_pass"] and E["original_W10_status"]=="HOLD" and E["status"]=="LIMITED_NESTED_TIME_CONTROL_PASS"
assert P["status"]=="PASS" and E["config_count"]==8 and E["actual_step_count"]==220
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

# Exact conservative preflight bounds independently reconstructed.
H=Q(1,16);x0=Q(1,100);Cmax=Q(126,10000)/(Q(1,20)*Q(7,10000));assert Cmax==360
assert Q(7,100)**2<Q(18,100)**3 and Q(7,10000)**2<Q(5e-7) and Q(.05)>=Q(1,20)
assert 2*Cmax*10/Q(A)<8
fr2=x0/Q(DX)/(Q(1,20)**2*Q(G));assert fr2<Q(115,1000)**2
close(math.sqrt(float(fr2)),P["Fr_upper"])
times=[0.,2.,5.,10.]
configs={"coarse":(10,.4,1e-6),"mid":(20,.2,1e-6),"fine":(40,.1,1e-6),"delta_half":(40,.1,5e-7)}
for row,(k,(n,theta,delta)) in zip(P["prior_bounds"],configs.items()):
    dt=Q(10,n);cfl=dt*Cmax/Q(A);o=dt*Cmax*x0/(Q(A)*H)
    assert cfl<Q(theta) and o<Q(theta) and 1-2*cfl>0 and row["tag"]==k and row["steps"]==n
    vec([float(dt),float(cfl),float(o),float(1-2*cfl)],[row[k] for k in ("dt_s","CFL_upper","outgoing_fraction_upper","x_multiplier_lower")],1e-15)
    assert all((Q(t)/dt).denominator==1 for t in times)
# Independent direct continuous scalar oracle: evaluate integral using Gauss-Legendre
# 48 and 96 point quadrature (different from stored Simpson) with bisection.
# Also validate both stored Decimal Simpson roots via independently evaluated same fixed grids.
# Neither reference method calls actual W10 code or advances candidate.
def gauss_reference(V0,delta,order):
    xg,wg=np.polynomial.legendre.leggauss(order);xg=(xg+1)/2;wg=wg/2
    hbar=(V0[0]+V0[1])/(2*A);x0=abs(V0[0]-V0[1])/A
    def f(y):
        x=x0*np.exp(-y);return A*N*((x/DX)**2+delta**2)**.25/(2*(hbar+x/2)**(5/3))
    out=[]
    for t in times:
        if t==0:out.append([hbar+x0/2,hbar-x0/2]);continue
        a=0.;b=8.
        for dummy in range(64):
            y=(a+b)/2
            if y*np.dot(f(y*xg),wg)>t:b=y
            else:a=y
        y=(a+b)/2;x=x0*math.exp(-y);out.append([hbar+x/2,hbar-x/2])
    return np.array(out)
v0=old["result"]["mirror_0.01"]["coarse"]["initial_V"];assert v0==[65.91796875,56.15234375]
refs={};refread={}
for delta in (1e-6,5e-7):
    R=P["refs"][str(delta)]
    with localcontext() as ctx:
        ctx.prec=70;DD=D.from_float
        ax=DD(A);n=DD(N);dx=DD(DX);de=DD(delta);hbar=(DD(v0[0])+DD(v0[1]))/(2*ax);x0=(DD(v0[0])-DD(v0[1]))/ax
        assert hbar==D(".0625") and x0==D(".01") and D(R["delta_decimal"])==de and D(R["H"])==hbar and D(R["x0"])==x0
        def fun(y):
            x=x0*(-y).exp();h=hbar+x/2;s=x/dx
            return ax*n*((s*s+de*de).sqrt().sqrt())/(2*(h**(D(5)/3)))
        def simp(y,number):
            step=y/number; vals=[fun(step*i) for i in range(number+1)]
            return step*(vals[0]+vals[-1]+4*sum(vals[1:-1:2])+2*sum(vals[2:-1:2]))/3
        mx=D(0);both=[]
        for number in (64,128):
            rows=R["quadrature"][str(number)];assert [r["t"] for r in rows]==times
            hh=[]
            for row in rows:
                y=D(row["y"]);t=D(str(row["t"]));x=x0*(-y).exp()
                hs=[hbar+x/2,hbar-x/2];stored=list(map(D,row["h"]))
                assert max(abs(a-b) for a,b in zip(hs,stored))<D("1e-58")
                tr=abs(simp(y,number)-t);mx=max(mx,tr)
                assert tr<=D("1e-18") and abs(tr-D(row["time_residual"]))<D("1e-55")
                hh.append(stored)
            both.append(hh)
        qerr=max(abs(a-b) for s,t in zip(*both) for a,b in zip(s,t))
        assert qerr<=D("1e-12") and abs(qerr-D(R["h_quadrature_sup_m"]))<D("1e-58")
        assert R["reference_128"]==R["quadrature"]["128"]
    g1=gauss_reference(v0,delta,48);g2=gauss_reference(v0,delta,96)
    sdiff=np.max(abs(g1-g2));err=np.max(abs(g2-np.array([[float(v) for v in row["h"]] for row in R["reference_128"]])))
    assert sdiff<1e-13 and err<1e-12
    refs[delta]=g2;refread[str(delta)]={"Simpson64_128_m":float(qerr),"stored_simpson_time_residual_s":float(mx),"Gauss48_96_m":float(sdiff),"Gauss96_vs_stored128_m":float(err)}
# Actual stored safety and schedule, independently checked using exact binary transport identities
# inherited from the previous independent W10 audit code above, not original implementation.
ed=[[0,1,DX,DX]];b=[0.,0.];a=[A,A]
assert set(E["result"])=={"1","-1"}
snapshots={}
for sign in (1,-1):
    key="mirror_0.01" if sign==1 else "mirror_-0.01"
    original=old["result"][key]["coarse"];initial=original["initial_V"];assert bits(initial,v0 if sign==1 else v0[::-1])
    assert original["b"]==b and original["area"]==a and original["edges"]==ed and original["events"]==[]
    assert set(E["result"][str(sign)])==set(configs)
    for tag,(n,theta,delta) in configs.items():
        R=E["result"][str(sign)][tag];dt=10/n
        assert R["tag"]==tag and R["theta"]==theta and R["delta"]==delta and R["dt"]==dt and R["step_count"]==n and len(R["steps"])==n
        assert bits(R["initial_V"],initial) and R["bed_sha256"]==original["bed_sha256"]
        snap={x["t"]:x for x in R["snaps"]};assert list(snap)==times
        V=initial;V0=sum(map(Q,V));E0=exact_en(b,a,V);cum=Q(0);xlast=sign*(V[0]-V[1])/A
        assert bits(snap[0.]["V"],V);vec(snap[0.]["h"],[v/A for v in V],1e-15)
        for i,st in enumerate(R["steps"]):
            assert st["t"]==i*dt and st["tn"]==(i+1)*dt and st["dt"]==dt
            _,_,work=hydro(b,a,ed,V,delta,st["flux"],dt,theta)
            _,swork=source(b,a,st["flux"]["V"],st["t"],st["tn"],[],st["source"])
            assert swork==0 and bits(st["source"]["V"],st["flux"]["V"])
            V=st["source"]["V"];cum+=Q(work)
            xx=sign*(V[0]-V[1])/A;assert 0<xx<=xlast+1e-15;xlast=xx
            vec(st["h"],[v/A for v in V],1e-15)
            mr=abs(sum(map(Q,V))-V0)/max(Q(1),V0);er=abs(exact_en(b,a,V)-E0-cum)/max(Q(1),abs(E0)+abs(cum))
            assert mr<=Q(1,10**10) and er<=Q(1,10**10) and st["cumulative_mass_residual"]<=1e-10 and st["cumulative_energy_residual"]<=1e-10
            m("cum_mass_rel",mr);m("cum_E_rel",er)
            if st["tn"] in snap:
                sn=snap[st["tn"]];assert bits(sn["V"],V);vec(sn["h"],st["h"],1e-15)
            stats["steps"]+=1
        stats["runs"]+=1
        snapshots[(sign,tag)]=np.array([s["h"] for s in R["snaps"]])
assert stats["runs"]==8 and stats["steps"]==220
for tag,(n,theta,delta) in configs.items():
    rp=E["result"]["1"][tag];rm=E["result"]["-1"][tag]
    assert all(bits(s["source"]["V"],t["source"]["V"][::-1]) and s["flux"]["faces"][0][7]==-t["flux"]["faces"][0][7] for s,t in zip(rp["steps"],rm["steps"]))
    assert np.array_equal(snapshots[(1,tag)],snapshots[(-1,tag)][:,::-1])
for sign in (1,-1):
    v={k:snapshots[(sign,k)] for k in configs};r=E["scores"][str(sign)]
    dc=float(np.max(abs(v["coarse"]-v["mid"])));df=float(np.max(abs(v["mid"]-v["fine"])));dd=float(np.max(abs(v["fine"]-v["delta_half"])))
    vec([dc,df,dd],[r[k] for k in ("D_coarse_mid","D_mid_fine","delta_half_diff")],1e-15,0)
    assert df<=.75*dc+1e-12 and df<=.0005 and dd<=.0001
    errors={}
    for k,(_,_,delta) in configs.items():
        ref=refs[delta] if sign==1 else refs[delta][:,::-1]
        err=np.max(abs(v[k]-ref),axis=1);errors[k]=float(np.max(err))
        vec(err,r["ref_error_snapshots"][k],1e-12,0)
        close(errors[k],r["ref_error_sup"][k],1e-12,0)
    assert errors["mid"]<=.75*errors["coarse"]+1e-12 and errors["fine"]<=.75*errors["mid"]+1e-12 and errors["fine"]<=.0005
    print(sign,"snapshot diffs",dc,df,df/dc,dd,"independent reference error",errors,"orders",[math.log2(errors["coarse"]/errors["mid"]),math.log2(errors["mid"]/errors["fine"])])
close(float(np.max(abs(refs[1e-6]-refs[5e-7]))),E["reference_delta_half_diff_m"],1e-12,0)
print("reference",json.dumps(refread),"stats",dict(stats),"maxima",dict(maxima),"wall",time.perf_counter()-t0)
print("LIMITED_NESTED_TIME_CONTROL_PASS; original W10 HOLD, no new physical model or terrain acceptance.")
