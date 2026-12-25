# W12 finite exchange independent stored only; no source import, no candidate stepping.
from pathlib import Path
from decimal import Decimal as D,localcontext
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,math,struct,time
p=Path("terramesh-w12-finite-exchange-unit-private-20261225");t0=time.perf_counter()
pins={"PLAN.md":"fce3cab1df91a95fdd1d1b79124174a61a4d5041a4056cb50799995b854c8a50","probe.py":"e5a68a72b573f287bfe68d3a28e80b50ef0e27aad2ac891afc0e39a1e9a3d1e4","preflight.json":"e709467c145a6d5dce2a9f59b81f2afcacb530307f5189446e2cb2be9810ee36","raw.json":"c775fb68cc0eef851cfb11fac88fc79bff0314279eaa60c6faa416253344205a","RAW-RECEIPT.json":"b532731a9527b7acb817cf6c68e580926303e2d1919d41e5b19e8a670de0dd2a","evidence.json":"fb54e27186406be995dd22a3aa45647214261ac16eaf2c032e61943977db2107","run.log":"99b4a9896d82845f561e312dd11a32783214ae8b7035e64ec3c88b94f0ce3026"}
sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest();assert all(sha(p/k)==v for k,v in pins.items())
assert sha(p.parent/"terramesh-w11-passive-tracer-private-20261225/probe.py")=="36802f7d22fb15086e6a7d749c16e8eb5ec2349a3b80e5ee6bdf129ab52d7a01"
assert sha(p.parent/"terramesh-w11-passive-tracer-private-20261225/evidence.json")=="c9c6a0e4a4dd00e2090c427ec0cf6b79e953b4c76e01bc8a9c069f52705b122d"
E=json.loads((p/"evidence.json").read_text());P=json.loads((p/"preflight.json").read_text());R=json.loads((p/"raw.json").read_text());receipt=json.loads((p/"RAW-RECEIPT.json").read_text())
assert receipt=={"raw_sha":pins["raw.json"],"case_count":9,"steps":63,"receipt_before_comparison":True}
assert E["raw_receipt_sha"]==pins["RAW-RECEIPT.json"] and E["status"]=="LIMITED_FINITE_EXCHANGE_UNIT_PASS" and E["all_exchange_ledgers_pass"]
assert P["status"]=="PASS" and P["invalid_rejections"]==16
RHO=D(2650);PHI=D.from_float(.4);AREA=D(1);KE=D(1)/4;TAUC=D(1)/8
fields=("S","P","M","V")
def q(s,p,m,v):return dict(zip(fields,(s,p,m,v)))
defs=[
("settle",q(.5,.25,1.,.125),.125,.01,10.),
("finite_no_settle",q(.125,.25,.25,.125),1.125,0.,2.),
("simultaneous_finite",q(.2,.2,.3,.125),2.125,.01,3.),
("nondeplete",q(1.,.25,.3,.125),.625,.01,2.),
("exhausted",q(0.,.2,.5,.125),2.125,.01,3.),
("equilibrium",q(1.,.25,.5,.125),.375,1/64,2.),
("dry",q(.2,.1,0.,0.),2.125,.01,2.),
("stiff_settle",q(.001,.1,1e-6,1e-6),.125,.01,1.),
("tiny_lambda",q(.8,.1,.2,.125),.625,1e-12,2.)]
assert [x[0] for x in defs]==list(R["cases"])
DD=lambda x:D.from_float(x) if isinstance(x,float) else D(x)
def binary(x):return struct.pack("<d",x)
def close(a,b,atol=1e-12):assert abs(DD(a)-DD(b))<=DD(atol),(a,b)
maxerr=Counter();count=Counter()
def update(k,x):maxerr[k]=max(maxerr[k],abs(float(x)))
# Independent high precision closed solution via equilibrium-plus-decay formula.
# Per-step checks evaluate the known starting state from saved row, not advancing candidate.
def model(q0,tau,ws,dt):
    S,P,M,V=map(DD,[q0[k] for k in fields]);dt=DD(dt);e=AREA*KE*max(D(0),DD(tau)-TAUC)
    lam=D(0) if V==0 else DD(ws)*AREA/V
    t=min(dt,S/e) if e>0 and S>0 and V>0 else D(0)
    E=e*t
    if V==0:Me=M;M1=M
    elif lam==0:Me=M+E;M1=Me
    elif t==0:Me=M;M1=M*(-lam*dt).exp()
    else:
        eq=e/lam
        Me=eq+(M-eq)*(-lam*t).exp()
        M1=Me*(-lam*(dt-t)).exp()
    Da=M+E-Me;Dr=Me-M1;D0=Da+Dr
    # Monotonic active solution between starting value and active endpoint, then nonincreasing.
    assert min(Me,M1)>=0 and min(Da,Dr)>=D("-1e-70")
    dilute=max(M,Me,M1)/(RHO*V) if V>0 else D(0);assert dilute<=D(".01")
    return dict(S=S-E,P=P+D0,M=M1,V=V,E=E,D=D0,te=t,lam=lam,Epot=e,D_active=Da,D_rest=Dr,intermediate_M=Me,dilute=dilute)
def geom(q,phi):
    S,P=DD(q["S"]),DD(q["P"]);B=S+P;phi=DD(phi)
    grain=B/RHO;bulk=grain/(1-phi);pore=bulk-grain
    return dict(B=B,grain_m3=grain,pore_m3=pore,bulk_m3=bulk,z_m=bulk/AREA)
def checkgeom(actual,q,phi):
    want=geom(q,phi)
    for k,v in want.items():
        update("geom_"+k,DD(actual[k])-v)
        close(actual[k],v,1e-12)
    assert abs(DD(actual["bulk_m3"])-DD(actual["grain_m3"])-DD(actual["pore_m3"]))<=D("1e-15")
def actual_end(row):
    a=dict(row["q"]);a.update(E=row["E"],D=row["D"],z=row["z"]["z_m"],grain=row["z"]["grain_m3"],pore=row["z"]["pore_m3"]);return a
def analytic_end(model):
    a={k:model[k] for k in (*fields,"E","D")};z=geom(model,.4);a.update(z=z["z_m"],grain=z["grain_m3"],pore=z["pore_m3"]);return a
with localcontext() as ctx:
    ctx.prec=85
    for name,q0,tau,ws,dt in defs:
        v0=model(q0,tau,ws,dt);aref=analytic_end(v0);pref=P["references"][name]
        for k,v in aref.items():
            # Previous Decimal60 reference and independent different algebraic expression.
            update("saved_decimal_ref",DD(pref[k])-v);assert abs(DD(pref[k])-v)<=D("1e-45")
        close(pref["te"],v0["te"],1e-16);close(pref["lam"],v0["lam"],1e-14)
        rows=R["cases"][name];assert set(rows)=={"1","2","4"}
        ends={}
        for key in ("1","2","4"):
            n=int(key);raw=rows[key];assert len(raw["steps"])==n
            last=q0;grossE=Q(0);grossD=Q(0)
            for r in raw["steps"]:
                count["steps"]+=1
                assert r["q0"]==last and r["tau"]==tau and r["ws"]==ws and r["dt"]==dt/n and r["A"]==1 and r["rho"]==2650 and r["phi"]==.4
                q1=r["q1"];assert all(binary(q1["V"])==binary(x["V"]) for x in (last,q0))
                assert all(math.isfinite(q1[k]) and q1[k]>=0 for k in fields)
                s=model(last,tau,ws,r["dt"]);update("max_dilute_fraction",s["dilute"])
                for k in fields:
                    update("perstep_state_kg_or_m3",DD(q1[k])-s[k]);close(q1[k],s[k])
                for k,kk in [("Epot","Epot"),("lambda_per_s","lam"),("te","te"),("E","E"),("D","D"),("D_active","D_active"),("D_rest","D_rest"),("intermediate_M","intermediate_M")]:
                    update("perstep_"+k,DD(r[k])-s[kk]);close(r[k],s[kk])
                # Actual event exact stored finite supply semantics.
                assert 0<=r["E"]<=last["S"] and r["D"]>=0 and r["D_active"]>=0 and r["D_rest"]>=0 and 0<=r["te"]<=r["dt"]
                if last["V"]==0 or last["S"]==0 or s["Epot"]==0:assert r["depletion_time_s"] is None and r["E"]==0
                else:
                    tdep=DD(last["S"])/s["Epot"];close(r["depletion_time_s"],tdep)
                    if DD(r["dt"])>=tdep:assert r["E"]==last["S"] and q1["S"]==0
                assert r["exhausted_before_or_at_end"]==(q1["S"]==0) and q1["S"]<=last["S"] and q1["P"]>=last["P"]
                if last["V"]==0:assert q1==last and r["E"]==r["D"]==0
                if s["lam"]==0:assert r["D"]==0
                # Exact binary conservation ledger, no hidden water and no mass deletion.
                q0e={k:Q(last[k]) for k in fields};q1e={k:Q(q1[k]) for k in fields};EE=Q(r["E"]);D0=Q(r["D"])
                rr=[q1e["S"]-q0e["S"]+EE,q1e["P"]-q0e["P"]-D0,q1e["M"]-q0e["M"]-EE+D0,sum(q1e[k]-q0e[k] for k in ("S","P","M"))]
                update("perstep_binary_solid_abs_kg",max(map(abs,rr)));assert max(map(abs,rr))<=Q(1,10**10)
                assert set(r["residual"])=={"total_solid","erodible","fixed_deposit","suspended","bulk_solid","z","pore","grain"} and max(r["residual"].values())<=1e-10
                checkgeom(r["z0"],last,.4);checkgeom(r["z1"],q1,.4)
                change=DD(r["D"])-DD(r["E"])
                close(DD(r["z1"]["z_m"])-DD(r["z0"]["z_m"]),change/(RHO*(1-PHI)*AREA),1e-14)
                grossE+=EE;grossD+=D0;last=q1
            end=raw["end"];assert end["q"]==last
            close(end["E"],D(grossE.numerator)/D(grossE.denominator),1e-15);close(end["D"],D(grossD.numerator)/D(grossD.denominator),1e-15)
            assert grossE<=Q(q0["S"])+Q(1,10**14)
            checkgeom(end["z"],last,.4)
            aend=actual_end(end)
            err=max(abs(DD(aend[k])-aref[k]) for k in aend);update("endpoint_reference",err);assert err<=D("1e-12")
            evidence=E["rows"][name]["values"][key];assert evidence["end"]==end and E["rows"][name]["pass_all"]
            archived_err=max(abs(DD(v)-DD(pref[k])) for k,v in aend.items());close(evidence["max_reference_abs"],archived_err,1e-18)
            ends[key]=end;count["arms"]+=1
        coarse=ends["1"]
        for n in ("2","4"):
            fine=ends[n];diff=max([abs(coarse["q"][k]-fine["q"][k]) for k in fields]+[abs(coarse[k]-fine[k]) for k in ("E","D")])
            update("semigroup_abs_kg",diff);assert diff<=1e-12
            close(diff,E["rows"][name]["semigroup_abs_kg"][n],1e-18)
        print(name,"te",float(v0["te"]),"lambda",float(v0["lam"]),"erosion",coarse["E"],"deposit",coarse["D"],"mobile",coarse["q"]["M"],"z_m",coarse["z"]["z_m"])
    assert count=={"steps":63,"arms":27}
    # Prescribed dry, then pure rewet: exact accounting using binary inputs.
    dr=R["drying"];rw=R["rewet"];assert dr["q0"]==q(.2,.1,.3,.125) and rw["q0"]==dr["q1"]
    for x in (dr,rw):
        a=x["q0"];b=x["q1"]
        assert Q(a["V"])+Q(x["water_in"])-Q(x["water_out"])==Q(b["V"]) and binary(a["S"])==binary(b["S"])
        assert x["D_dry"]==(a["M"] if b["V"]==0 else 0)
        close(DD(b["P"])-DD(a["P"]),x["D_dry"],1e-15);close(DD(a["M"])-DD(b["M"]),x["D_dry"],1e-15)
        checkgeom(x["z0"],a,.4);checkgeom(x["z1"],b,.4)
        assert max(x["residual"].values())<=1e-10
    assert dr["q1"]["V"]==0 and dr["q1"]["M"]==rw["q1"]["M"]==0 and dr["D_dry"]==.3 and rw["q1"]["P"]==dr["q1"]["P"] and rw["q1"]["V"]==.125
    assert E["dry_mass_kg"]==.3 and E["dry_water_out_m3"]==E["rewet_water_in_m3"]==.125
    deltas=[]
    for key,z in R["porosity_conversion_only"].items():
        assert z==E["porosity_conversion_only"][key]
        initial=defs[0][1];final=R["cases"]["settle"]["1"]["end"]["q"]
        phi=float(key);checkgeom(z["initial"],initial,phi);checkgeom(z["final"],final,phi)
        d=(DD(final["S"])+DD(final["P"])-DD(initial["S"])-DD(initial["P"]))/(RHO*(1-DD(phi))*AREA)
        close(z["delta_z_m"],d,1e-15);deltas.append(z["delta_z_m"])
    assert deltas==sorted(deltas)
print("counts",dict(count),"maxerrors",dict(maxerr),"porosity_delta_mm",[v*1000 for v in deltas],"dry_deposit_kg",dr["D_dry"],"wall",time.perf_counter()-t0)
print("LIMITED_FINITE_EXCHANGE_UNIT_PASS; scalar well-mixed prescribed τ, no coupled motion or actual sediment law.")
