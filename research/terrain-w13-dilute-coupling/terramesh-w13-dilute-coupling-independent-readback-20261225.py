# W13 independent saved water/solid/geometry ledger audit. No solver or trajectory replay.
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,time,math
import numpy as np
p=Path("terramesh-w13-dilute-coupling-private-20261225");t0=time.perf_counter()
pins={"PLAN.md":"98816dc7df100e41b7a848ac225054876c601eeedbed4878d9badbe7cdbefd41","PLAN-pre-run-hash-transcription.md":"98816dc7df100e41b7a848ac225054876c601eeedbed4878d9badbe7cdbefd41","probe.py":"a605972ef9b3e02c774da29af8235e640456c67e8abdad757aef209768a41b3e","preflight.json":"563780970a50c243beea89b80ff53060e1d327bd8971c6e4927fe7fef5e7de86","RAW-RECEIPT.json":"421e219cd5e1ab191afeab0c3d1462b5c1b6e006821b10bb9cc43bfbc403b316","evidence.json":"7cc6d77973f4e498bbff485517e674c246bc368d25c5579381a723907e2ec95e","run.log":"da5cd3dbc61125d4610b941c542aaed0321b9531ff37d47b5f7814135caf4b35","coarse.npz":"e9a1f1782d21d55afcb3e224496274a19cfdc9aedb485c30d841c56bf0464d29","mid.npz":"e1d28488ac979196b87bdd68c6dcea6a79e2f20491adb1b1e755b8c223d526c3","fine.npz":"d5e4ff28d9a4994c60c9507067dcd1ae03eae4d7dc5935769ea1e50230dae242","delta_half.npz":"05b7698931d66f3a8241dd1fd13ecf213a4ef786f10684679850638ac480ec9a"}
sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
assert all(sha(p/k)==v for k,v in pins.items())
for k,h in {"terramesh-w11-passive-tracer-private-20261225/probe.py":"36802f7d22fb15086e6a7d749c16e8eb5ec2349a3b80e5ee6bdf129ab52d7a01","terramesh-w11-passive-tracer-private-20261225/evidence.json":"c9c6a0e4a4dd00e2090c427ec0cf6b79e953b4c76e01bc8a9c069f52705b122d","terramesh-w11-passive-tracer-private-20261225/fine.npz":"41ce320192a08ebd4db0a622e2e0808976b4eeb24e907bdcf9f260bc64dee9bf","terramesh-w12-finite-exchange-unit-private-20261225/probe.py":"e5a68a72b573f287bfe68d3a28e80b50ef0e27aad2ac891afc0e39a1e9a3d1e4","terramesh-w12-finite-exchange-unit-private-20261225/evidence.json":"fb54e27186406be995dd22a3aa45647214261ac16eaf2c032e61943977db2107"}.items():assert sha(p.parent/k)==h
E=json.loads((p/"evidence.json").read_text());pf=json.loads((p/"preflight.json").read_text());rec=json.loads((p/"RAW-RECEIPT.json").read_text())
assert E["status"]=="LIMITED_DILUTE_COUPLED_UNIT_PASS" and E["hard_water_solid_geometry_pass"] and E["raw_receipt_sha"]==pins["RAW-RECEIPT.json"]
assert pf["status"]=="PASS" and pf["invalid_rejections"]==9 and len(pf["prior_case_parity"])==11 and max(v["max_abs_kg"] for v in pf["prior_case_parity"])<=1e-12
A=31.25**2;DX=31.25;RHO=2650.;PHI=.4;BULK=RHO*(1-PHI);N=.05;G=9.81
BOUND=8/(BULK*A);SRC=(13*17+7,13*17+9)
close=lambda a,b,atol=1e-12,rtol=1e-12:np.testing.assert_allclose(a,b,atol=atol,rtol=rtol)
bits=lambda a,b:a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
w11=np.load(p.parent/"terramesh-w11-passive-tracer-private-20261225/fine.npz",allow_pickle=False)
bed=[];xy=[];edges=[]
for r in range(17):
    for c in range(17):
        s=max(0.,(15.-r)/3.);x=c-8.;bed.append(.001*(16.-r)+.00025*min((x-s)**2,(x+s)**2));xy.append((DX*c,DX*r));i=r*17+c
        if c<16:edges.append((i,i+1))
        if r<16:edges.append((i,i+17))
edges.append((16*17+8,289));br=np.array(bed);xy=np.array(xy);ed=np.array(edges,dtype=np.int64);i,j=ed.T
assert len(edges)==len(set(edges))==545 and max(np.bincount(ed.ravel())[:289])<=4
for k,v in [("b",br),("xy",xy),("edges",ed)]:assert bits(v,w11[k])
S0=np.zeros((289,2));S0[SRC[0],0]=4;S0[SRC[1],1]=4;B0=S0.sum(1);inert=br-B0/(BULK*A);assert np.min(inert)>=0
assert hashlib.sha256(br.tobytes()).hexdigest()==pf["bed_sha"] and hashlib.sha256(inert.tobytes()).hexdigest()==pf["inert_sha"]
close(BOUND,pf["bound_m"],1e-15)
configs={"coarse":(.25,.4,1e-6),"mid":(.125,.2,1e-6),"fine":(.0625,.1,1e-6),"delta_half":(.0625,.1,5e-7)}
times=np.array([0.,16.,32.,64.,96.,128.])
names=['t','tn','dt','maxFr','maxCFL','maxOutFrac','flux_water_res','flux_tracer_res','flux_E_identity','flux_E_bound','rain_water_res','rain_tracer_res','rain_E_res','exchange_res','bed_res','pore_bulk_res','morph_E_res','cum_water_res','cum_solid_res','cum_water_E_res','max_tau','max_dilute','max_eta','min_V','min_S','min_P','min_M','gross_E_A','gross_E_B','gross_D_A','gross_D_B','cum_E_A','cum_E_B','cum_D_A','cum_D_B','out_water','out_A','out_B','cum_out_water','cum_out_A','cum_out_B','rain','cum_rain','morph_E_delta','morph_E_pred','cum_positive_b','max_abs_b_delta','grain_volume','pore_volume','bulk_volume','flux_diss','flux_quad','source_E_pred']
stats={"steps":0,"snapshots":0,"intervals":0,"snap_face_rows":0};errs={};arms={}
def upd(k,v):errs[k]=max(errs.get(k,0),abs(float(v)))
def dvg(q):
    out=[Q(0)]*290
    for (i,j),v in zip(edges,q):
        x=Q(float(v));out[i]-=x;out[j]+=x
    assert sum(out)==0
    return out
def en(b,V):return math.fsum(float(v)*(float(z)+float(v)/(2*A)) for z,v in zip(b,V))
def faces(b,v,m,dt,delta):
    # Given saved snapshot only: water/face-stress formulas independent.
    h=v/A;eta=b+h;ee=np.r_[eta,0.];bb=np.r_[b,0.];gap=ee[i]-ee[j];s=gap/DX
    hf=np.maximum(0,np.maximum(ee[i],ee[j])-np.maximum(bb[i],bb[j]))
    C=hf**(5/3)/(N*(s*s+delta*delta)**.25)
    f=DX/N*hf**(5/3)*s/(s*s+delta*delta)**.25
    fr=np.divide(abs(f),DX*hf*np.sqrt(G*hf),out=np.zeros_like(f),where=hf>0)
    csum=(np.bincount(i,weights=C,minlength=290)+np.bincount(j,weights=C,minlength=290))[:289]
    donor=np.where(f>0,i,j);out=np.bincount(donor,weights=dt*abs(f),minlength=290)[:289]
    dv=(np.bincount(j,weights=dt*f,minlength=290)-np.bincount(i,weights=dt*f,minlength=290))[:289]
    tau=np.zeros(290);np.maximum.at(tau,donor,np.where(f!=0,1000*G*hf*abs(s),0.));assert tau[-1]==0
    conc=np.r_[m/v[:,None],np.zeros((1,2))]
    tq=f[:,None]*dt*conc[donor]
    return {"maxFr":float(fr.max()),"maxCFL":float(np.max(dt*csum/A)),"maxOutFrac":float(np.max(out/v)),"max_tau":float(tau.max()),"flux_diss":float(dt*np.sum(C*gap**2)),"flux_quad":float(np.sum(dv*dv)/(2*A)),"out_water":float(f[-1]*dt),"out_A":float(tq[-1,0]),"out_B":float(tq[-1,1])}
for tag,(dt,theta,delta) in configs.items():
    row=rec["arms"][tag];assert row["file"]==tag+".npz" and row["sha256"]==pins[row["file"]] and row["b_ref_sha"]==pf["bed_sha"]
    with np.load(p/row["file"],allow_pickle=False) as z:a={k:z[k] for k in z.files}
    for k,v in [("b_ref",br),("b_inert",inert),("B0",B0),("edges",ed),("xy",xy),("S0",S0),("V0",np.full(289,A/32))]:assert bits(v,a[k])
    assert np.all(a["P0"]==0) and np.all(a["M0"]==0) and np.array_equal(a["a"],np.full(289,A))
    assert str(a["tag"])==tag and float(a["dt"])==dt and float(a["theta"])==theta and float(a["delta"])==delta
    assert np.array_equal(a["snap_t"],times) and a["metric_names"].tolist()==names
    V,S,P,M,b,cw,ct,CE,CD,B=a["V"],a["S"],a["P"],a["M"],a["b"],a["cum_face_water"],a["cum_face_tracer"],a["cum_cell_E"],a["cum_cell_D"],a["snap_budget"]
    grain,pore,bulk=a["grain_m3"],a["pore_m3"],a["bulk_m3"];x=a["step_metrics"];n=int(128/dt)
    assert row["step_count"]==n and x.shape==(n,53)
    for v in (V,S,P,M,b,cw,ct,CE,CD,B,grain,pore,bulk,x):assert np.isfinite(v).all() and v.dtype.kind=="f"
    assert V.shape==b.shape==grain.shape==pore.shape==bulk.shape==(6,289) and S.shape==P.shape==M.shape==CE.shape==CD.shape==(6,289,2)
    assert cw.shape==(6,545) and ct.shape==(6,545,2) and B.shape==(6,5)
    for k,q in [("V",a["V0"]),("S",a["S0"]),("P",a["P0"]),("M",a["M0"]),("b",br)]:assert bits(a[k][0],q)
    assert np.all(cw[0]==0) and np.all(ct[0]==0) and np.all(CE[0]==0) and np.all(CD[0]==0) and np.all(B[0]==0)
    for k,z in [("V","last_V"),("S","last_S"),("P","last_P"),("M","last_M"),("b","last_b"),("cum_face_water","last_face_water"),("cum_face_tracer","last_face_tracer"),("cum_cell_E","last_E"),("cum_cell_D","last_D")]:assert bits(a[k][-1],a[z])
    assert np.min(V)>0 and np.min(S)>=0 and np.min(P)>=0 and np.min(M)>=0
    assert np.all(S<=S0) and np.all(np.diff(S,axis=0)<=0) and np.all(np.diff(P,axis=0)>=0) and np.all(np.diff(CE,axis=0)>=0) and np.all(np.diff(CD,axis=0)>=0)
    assert np.all(CE[:,S0==0]==0) and np.max(np.sum(M,axis=2)/(RHO*V))<=.01
    stats["steps"]+=n
    assert np.array_equal(x[:,0],np.arange(n)*dt) and np.array_equal(x[:,1],(np.arange(n)+1)*dt) and np.all(x[:,2]==dt)
    assert np.min(x[:,3:6])>=0 and x[:,3].max()<=.5 and x[:,4:6].max()<=theta+1e-12
    assert np.min(x[:,6:20])>=0 and x[:,6:20].max()<=1e-10
    assert np.min(x[:,20:27])>=0 and x[:,21].max()<=.01 and x[:,22].max()<.055 and x[:,23].min()>0
    assert np.min(x[:,27:43])>=0
    rain=np.where(x[:,0]<32,2*A/32768*dt,0.)
    assert bits(x[:,41].copy(),rain)
    close(np.cumsum(x[:,41]),x[:,42],1e-14)
    close(np.cumsum(x[:,27:31],axis=0),x[:,31:35],1e-12)
    close(np.cumsum(x[:,35:38],axis=0),x[:,38:41],1e-12)
    assert np.max(x[:,31:33])<=4+1e-12 and np.all(x[:,33:35]<=x[:,31:33]+1e-12)
    assert np.all(np.diff(x[:,45])>=0) and np.max(x[:,45])<=BOUND+1e-12 and np.max(x[:,46])<=BOUND+1e-12
    assert np.all(x[:,45]<=np.sum(x[:,33:35],axis=1)/(BULK*A)+1e-12)
    assert np.min(x[:,47:53])>=0
    close(x[:,47]+x[:,48],x[:,49],1e-14)
    update=np.abs(x[:,43]-x[:,44]);upd("scalar_morph_E_diff_abs",np.max(update));assert update.max()<=1e-10
    # Although flux energy per step not separately archived as realized difference, recorded identity and
    # nonnegative dissipation/quadratic values can be inspected directly. No per-step state invented.
    assert np.all(x[:,51]<=theta*x[:,50]+1e-12)
    for sp in (0,1):
        idx=np.flatnonzero(x[:,27+sp]>0)
        assert len(idx) and abs(x[idx[-1],31+sp]-4)<=1e-12
        last=float(x[idx[-1],1])
        print("last_actual_positive_native_erosion_end",tag,sp,last)
    for k,t in enumerate(times):
        stats["snapshots"]+=1;idx=int(t/dt)
        Bk=S[k].sum(1)+P[k].sum(1)
        z=br+(Bk-B0)/(BULK*A)
        close(z,b[k],1e-15,0);close(inert+bulk[k]/A,b[k],1e-15,0)
        close(Bk/RHO,grain[k],1e-16);close(PHI*Bk/BULK,pore[k],1e-16);close(Bk/BULK,bulk[k],1e-16)
        close(grain[k]+pore[k],bulk[k],1e-16)
        upd("bed_solid_mapping_abs_kg",np.max(abs((b[k]-inert)*BULK*A-Bk)))
        assert np.min(b[k]-inert)>=-1e-15
        # Each snapshot cumulative signed transfer divergence exact on actual f64 words.
        rainq=Q(min(t,32))*Q(2*A)/32768;rv=rainq/2
        fw=dvg(cw[k]);ft=[dvg(ct[k,:,sp]) for sp in (0,1)]
        ve=max(abs(Q(float(V[k,no]))-Q(A/32)-fw[no]-(rv if no in SRC else 0)) for no in range(289))
        me=max(abs(Q(float(M[k,no,sp]))-ft[sp][no]-Q(float(CE[k,no,sp]))+Q(float(CD[k,no,sp]))) for no in range(289) for sp in (0,1))
        se=max(abs(Q(float(S[k,no,sp]))-Q(float(S0[no,sp]))+Q(float(CE[k,no,sp]))) for no in range(289) for sp in (0,1))
        pe=max(abs(Q(float(P[k,no,sp]))-Q(float(CD[k,no,sp]))) for no in range(289) for sp in (0,1))
        for key,v in [("node_water_m3",ve),("node_mobile_kg",me),("node_native_kg",se),("node_deposit_kg",pe)]:upd(key,v)
        assert ve<=Q(1,10**8) and max(me,se,pe)<=Q(1,10**10)
        if k:
            stats["intervals"]+=1
            fw0=dvg(cw[k-1]);ft0=[dvg(ct[k-1,:,sp]) for sp in (0,1)];rv0=Q(min(times[k-1],32))*Q(A)/32768;rd=rv-rv0
            ev=max(abs(Q(float(V[k,no]))-Q(float(V[k-1,no]))-(fw[no]-fw0[no])-(rd if no in SRC else 0)) for no in range(289))
            em=max(abs(Q(float(M[k,no,sp]))-Q(float(M[k-1,no,sp]))-(ft[sp][no]-ft0[sp][no])-(Q(float(CE[k,no,sp]))-Q(float(CE[k-1,no,sp])))+(Q(float(CD[k,no,sp]))-Q(float(CD[k-1,no,sp])))) for no in range(289) for sp in (0,1))
            upd("interval_water_m3",ev);upd("interval_mobile_kg",em);assert ev<=Q(1,10**8) and em<=Q(1,10**10)
            assert np.sum(np.maximum(b[k]-b[k-1],0))<=B[k,-1]-B[k-1,-1]+1e-12
        # Independent global solid, grain/pore and water receipts.
        summ=(S[k]+P[k]+M[k]).sum(0);close(summ+ct[k,-1],[4,4],1e-11)
        upd("global_solid_kg",np.max(abs(summ+ct[k,-1]-4)))
        assert fw[-1]==Q(float(cw[k,-1])) and all(ft[sp][-1]==Q(float(ct[k,-1,sp])) for sp in (0,1))
        close(B[k,:4],[float(rainq),cw[k,-1],*ct[k,-1]],1e-12)
        close(V[k].sum(),289*A/32+float(rainq)-cw[k,-1],1e-10)
        if k:
            # Exact scalar sums independent of solver and signed morph term separate from
            # hydraulic -diss+quad + rainfall source. Potential E evaluated actual snapshot b,V.
            hyd=math.fsum([*map(float,-x[:idx,50]),*map(float,x[:idx,51]),*map(float,x[:idx,52])])
            morph=math.fsum(map(float,x[:idx,44]))
            ee=en(b[k],V[k]);e0=en(br,a["V0"]);er=abs(ee-e0-hyd-morph)
            upd("snapshot_E_abs",er);assert er<=1e-10*max(1,abs(ee)+abs(hyd)+abs(morph)+abs(e0))
            vals=np.array([math.fsum(x[:idx,z]) for z in (41,35,36,37)])
            close(vals,B[k,:4],1e-12)
            close(B[k,-1],x[idx-1,45],1e-15)
            close(np.r_[grain[k].sum(),pore[k].sum(),bulk[k].sum()],x[idx-1,47:50],1e-15)
            close(np.r_[CE[k].sum(0),CD[k].sum(0)],x[idx-1,31:35],1e-12)
        if idx<n:
            vals=faces(b[k],V[k],M[k],dt,delta);stats["snap_face_rows"]+=545
            for name,v in vals.items():
                exp=x[idx,names.index(name)];upd("snap_formula_"+name,v-exp);close(v,exp,2e-13,1e-10)
    h=V/A;bm=np.max(abs(b.reshape(6,17,17)-b.reshape(6,17,17)[:,:,::-1]));hm=np.max(abs(h.reshape(6,17,17)-h.reshape(6,17,17)[:,:,::-1]));sm=max(np.max(abs(z.reshape(6,17,17,2)-z.reshape(6,17,17,2)[:,:,::-1,::-1]))/4 for z in (S,P,M))
    assert max(hm,bm,sm)<=1e-12
    ev=E["arms"][tag]
    close([hm,bm,sm],[ev[k] for k in ("mirror_h","mirror_b","mirror_tag_normalized")],1e-15)
    close([np.min(b[-1]-br),np.max(b[-1]-br),B[-1,-1]],[ev[k] for k in ("max_erosion_m","max_deposition_m","cumulative_positive_b_m")],1e-15)
    close(CE[-1].sum(0),ev["E_gross_kg"]);close(CD[-1].sum(0),ev["D_gross_kg"])
    close(S[-1].sum(0),ev["S_final_kg"]);close(P[-1].sum(0),ev["P_final_kg"]);close(M[-1].sum(0),ev["M_final_kg"])
    close(ct[-1,-1],ev["tag_export_kg"],1e-16);close(cw[-1,-1],ev["water_export_m3"])
    assert np.count_nonzero(np.any(S0>0,axis=1)&np.all(S[-1]==0,axis=1))==2 and np.all(CE[-1].sum(0)>4e-9) and np.all(CD[-1].sum(0)>4e-9)
    close([grain[-1].sum(),pore[-1].sum(),bulk[-1].sum(),V[-1].sum()],[ev[k] for k in ("grain_final_m3","pore_final_m3","bulk_final_m3","final_V_m3")])
    for k in names[3:23]:close(x[:,names.index(k)].max(),ev["maxima"][k],1e-14)
    print(tag,"E/P/M/export",CE[-1].sum(0),P[-1].sum(0),M[-1].sum(0),ct[-1,-1],"bed extrema microns",np.min(b[-1]-br)*1e6,np.max(b[-1]-br)*1e6,"cumPos",B[-1,-1],"hydraulic/morph_E",math.fsum(-x[:,50]+x[:,51]+x[:,52]),math.fsum(x[:,44]))
    arms[tag]=(V,S,P,M,b)
assert stats["steps"]==5632 and stats["snapshots"]==24
def comp(k,l):
    v,s,p,m,b=arms[k];V,S,P,M,B=arms[l];bd=abs(B-b)
    return dict(h_sup_m=float(np.max(abs(v-V))/A),tag_L1_normalized=(np.max(np.sum(abs(s-S)+abs(p-P)+abs(m-M),axis=1),axis=0)/4).tolist(),bed_L1_solid_normalized=float(np.max(np.sum(bd,axis=1))*BULK*A/8),bed_sup_m=float(np.max(bd)))
cm=comp("coarse","mid");mf=comp("mid","fine");de=comp("fine","delta_half")
for k,v in [("coarse_mid",cm),("mid_fine",mf),("fine_delta_half",de)]:
    for key,z in v.items():close(z,E[k][key],1e-15)
assert mf["h_sup_m"]<=.75*cm["h_sup_m"]+1e-12 and mf["h_sup_m"]<=.0005 and de["h_sup_m"]<=.0001
assert all(v<=.75*u+1e-12 and v<=.005 for u,v in zip(cm["tag_L1_normalized"],mf["tag_L1_normalized"]))
assert all(v<=.005 for v in de["tag_L1_normalized"]) and mf["bed_L1_solid_normalized"]<=.75*cm["bed_L1_solid_normalized"]+1e-12 and mf["bed_L1_solid_normalized"]<=.005 and de["bed_L1_solid_normalized"]<=.005
print("comparison",cm,mf,de,"stats",stats,"readback_errors",errs,"wall",time.perf_counter()-t0)
print("LIMITED_DILUTE_COUPLED_UNIT_PASS, scalar logs/all cumulative signed faces and snapshots only. No full per-step fields saved; no modern or historical calibration, no real terrain/old W8 claim.")
