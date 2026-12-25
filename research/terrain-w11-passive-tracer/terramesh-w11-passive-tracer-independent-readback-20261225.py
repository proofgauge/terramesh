# W11 passive tracer independent readback of recorded arrays. No solver/replay.
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,time,math
import numpy as np
p=Path("terramesh-w11-passive-tracer-private-20261225")
t0=time.perf_counter()
pins={"PLAN.md":"eca0af9659e5a23bf9ea558804abd2d79d54435281196f3d1cb2c7e9c2a27c76","probe.py":"36802f7d22fb15086e6a7d749c16e8eb5ec2349a3b80e5ee6bdf129ab52d7a01","preflight.json":"2fce886238c5fbe10db72fcc4680592c6940eeb0716c93be262bfe117ed6001d","RAW-RECEIPT.json":"33bb61af29569dcb64a050aad3388f9d18d88e7ddff4ecda13450652178833f4","evidence.json":"c9c6a0e4a4dd00e2090c427ec0cf6b79e953b4c76e01bc8a9c069f52705b122d","run.log":"7d9eb7f278daa4e1680f8880999db56c53f0894fabb391a18a5e4f13a16f826c","coarse.npz":"b0a7a2919d1eeeb21fab5557d9f0b553b16f456a66142debe9248f12b214a579","mid.npz":"29cc8c93256a78adc52b4b617efeb2ab74cd9859fdf355bcfd4551ff89665ebf","fine.npz":"41ce320192a08ebd4db0a622e2e0808976b4eeb24e907bdcf9f260bc64dee9bf","delta_half.npz":"a47691adcbfaa47a1182aa9afe8c412e8ca6ffb75dd495d26435c0a806f4e2fa"}
sha=lambda z:hashlib.sha256(z.read_bytes()).hexdigest();assert all(sha(p/k)==v for k,v in pins.items())
assert sha(p.parent/"terramesh-w10-finite-water-unit-private-20261225/probe.py")=="5e73d762386f96ce1d7d58da2c33cc9adb8582eb4dac13c2a2f2f26dc84835dd"
old=json.loads((p.parent/"terramesh-w10-finite-water-unit-private-20261225/evidence.json").read_text());assert old["status"]=="HOLD"
E=json.loads((p/"evidence.json").read_text());P=json.loads((p/"preflight.json").read_text());rec=json.loads((p/"RAW-RECEIPT.json").read_text())
assert rec["status"]=="ALL_4_ARMS_RECORDED" and E["raw_receipt_sha"]==pins["RAW-RECEIPT.json"] and E["status"]=="LIMITED_PASSIVE_TRACER_UNIT_PASS"
assert P["status"]=="PASS" and P["invalid_rejections"]==13 and P["old_water_parity_max_m3"]==0 and P["dry_residue_after"]==P["rewet_R"]==[[3.5,2.25]]
DX=31.25;A=DX*DX;N=.05;G=9.81;INPUT=A/1024
close=lambda a,b,atol=1e-12,rtol=1e-12:np.testing.assert_allclose(a,b,atol=atol,rtol=rtol)
bits=lambda a,b:a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
configs={"coarse":(.25,.4,1e-6),"mid":(.125,.2,1e-6),"fine":(.0625,.1,1e-6),"delta_half":(.0625,.1,5e-7)}
times=np.array([0.,16.,32.,64.,96.,128.])
# Exact independent geometry: cell indices, bed recipe, unique cardinal pairs with single outlet.
bed=[];xy=[];edges=[]
for r in range(17):
    for c in range(17):
        x=c-8.;s=max(0.,(15.-r)/3.);bed.append(.001*(16.-r)+.00025*min((x-s)**2,(x+s)**2))
        xy.append((DX*c,DX*r));i=r*17+c
        if c<16:edges.append((i,i+1))
        if r<16:edges.append((i,i+17))
edges.append((16*17+8,289));assert len(edges)==len(set(edges))==545
b=np.array(bed);xy=np.array(xy);ed=np.array(edges,dtype=np.int64);i,j=ed.T;deg=np.bincount(ed.ravel(),minlength=290)[:289]
assert np.all(deg<=4) and np.array_equal(b.reshape(17,17),b.reshape(17,17)[:,::-1])
assert b.min()==0 and b.max()<=.02225+1e-15
assert hashlib.sha256(b.tobytes()).hexdigest()==rec["bed_sha"]==P["bed_sha"]
# Conservative preflight bound readback.
Cmax=Q(825,100000)/(Q(1,20)*Q(7,10000));assert Q(11,200)**2<Q(3,20)**3 and Q(.05)>=Q(1,20) and Q(5e-7)>Q(7,10000)**2
close(float(Cmax),P["analytic_C_upper"]);close(math.sqrt(float(Q(11,200)/Q(DX)/(Q(.05)**2*Q(G)))),P["analytic_Fr_upper"])
for row,(k,(dt,theta,delta)) in zip(P["bounds"],configs.items()):
    assert row["tag"]==k and dt==row["dt"]
    limit=Q(dt)*4*Cmax/Q(A);close(float(limit),row["max_CFL_and_donor"])
    assert limit<Q(theta)
def en(v):return math.fsum(float(x)*float(y)+float(y)**2/(2*A) for x,y in zip(b,v))
names=['t','tn','dt','max_Fr','max_CFL','max_out_fraction','flux_water_residual','flux_tracer_residual','energy_identity','energy_bound','source_water_residual','source_tracer_residual','source_energy_residual','cumulative_water_residual','cumulative_tracer_residual','cumulative_energy_residual','min_V','min_M','min_R','max_face_h','max_conc','max_combined_conc','dissipation','energy_quad','flux_E_delta','rain_V','rain_A','rain_B','out_V','out_A','out_B','cum_rain_V','cum_rain_A','cum_rain_B','cum_out_V','cum_out_A','cum_out_B','source_E_pred']
def cols(x,keys):return x[:,[names.index(k) for k in keys]]
def scalar_col(x,k):return x[:,names.index(k)]
def dvg(q):
    # Incoming balance via exact signed binary stored cumulative transfers.
    out=[Q(0)]*290
    for (i,j),v in zip(edges,q):
        v=Q(float(v));out[i]-=v;out[j]+=v
    assert sum(out)==0
    return out
errors={};arms={};stats={"steps":0,"snapshots":0,"snapshot_intervals":0,"snapshot_face_formula_rows":0}
def update(k,v):errors[k]=max(errors.get(k,0),abs(float(v)))
def face_from_snap(v,m,dt,delta):
    # Independent diagnostic of the given saved state only, no time-step output.
    h=v/A;e=np.r_[b+h,0.];bb=np.r_[b,0.];d=e[i]-e[j];s=d/DX
    hf=np.maximum(0,np.maximum(e[i],e[j])-np.maximum(bb[i],bb[j]))
    C=hf**(5/3)/(N*(s*s+delta*delta)**.25);f=DX/N*hf**(5/3)*s/(s*s+delta*delta)**.25
    fr=np.divide(abs(f),DX*hf*np.sqrt(G*hf),out=np.zeros_like(f),where=hf>0)
    csum=(np.bincount(i,weights=C,minlength=290)+np.bincount(j,weights=C,minlength=290))[:289]
    donor=np.where(f>=0,i,j);out=np.bincount(donor,weights=abs(f)*dt,minlength=290)[:289]
    assert min(v)>0 and f[-1]>=0 and np.all(f*d>=0)
    dv=(np.bincount(j,weights=f*dt,minlength=290)-np.bincount(i,weights=f*dt,minlength=290))[:289]
    cf=m/v[:,None];conc=np.r_[cf,np.zeros((1,2))];tracer=f[:,None]*dt*conc[donor]
    return {"max_Fr":fr.max(),"max_CFL":(dt*csum/A).max(),"max_out_fraction":(out/v).max(),"max_face_h":hf.max(),"max_conc":cf.max(),"max_combined_conc":cf.sum(1).max(),"dissipation":dt*np.sum(C*d*d),"energy_quad":np.sum(dv*dv)/(2*A),"out_V":f[-1]*dt,"out_A":tracer[-1,0],"out_B":tracer[-1,1]}
for name,(dt,theta,delta) in configs.items():
    entry=rec["arms"][name];assert entry["file"]==name+".npz" and entry["sha256"]==pins[name+".npz"] and entry["bedsha"]==rec["bed_sha"]
    with np.load(p/entry["file"],allow_pickle=False) as z:a={k:z[k] for k in z.files}
    assert bits(a["b"],b) and bits(a["xy"],xy) and bits(a["edges"],ed) and bits(a["degree"],deg)
    assert np.array_equal(a["a"],np.full(289,A)) and str(a["tag"])==name
    assert float(a["dt"])==dt and float(a["theta"])==theta and float(a["delta"])==delta
    assert np.array_equal(a["snap_t"],times) and np.array_equal(a["V0"],np.full(289,A/32))
    assert a["M0"].shape==a["R0"].shape==(289,2) and not a["M0"].any() and not a["R0"].any()
    assert a["metric_names"].tolist()==names
    for k in ("V","M","R","cum_face_water","cum_face_tracer","snapshot_budget","step_metrics"):
        assert a[k].dtype.kind=="f" and a[k].dtype.itemsize==8 and np.isfinite(a[k]).all()
    V=a["V"];M=a["M"];R=a["R"];cw=a["cum_face_water"];ct=a["cum_face_tracer"];B=a["snapshot_budget"];x=a["step_metrics"]
    assert V.shape==(6,289) and M.shape==R.shape==(6,289,2) and cw.shape==(6,545) and ct.shape==(6,545,2)
    assert bits(V[0],a["V0"]) and bits(M[0],a["M0"]) and bits(R[0],a["R0"]) and np.all(cw[0]==0) and np.all(ct[0]==0)
    assert min(V.ravel())>0 and min(M.ravel())>=0 and not R.any()
    for k in ("V","M","R","cum_face_water","cum_face_tracer"):assert bits(a[k][-1],a["last_"+k])
    n=int(128/dt);assert n==entry["step_count"] and x.shape==(n,38);stats["steps"]+=n
    assert np.array_equal(x[:,0],np.arange(n)*dt) and np.array_equal(x[:,1],(np.arange(n)+1)*dt) and np.all(x[:,2]==dt)
    # All scalar per-step hard evidence records and independent per-step scalar ledger.
    assert np.all(x[:,3]>=0) and x[:,3].max()<=.5
    assert np.all(x[:,4:6]>=0) and x[:,4:6].max()<=theta+1e-12
    assert np.all(x[:,6:16]>=0) and x[:,6:16].max()<=1e-10
    assert np.min(x[:,16])>0 and np.min(x[:,17])>=0 and np.all(x[:,18]==0)
    assert np.min(x[:,19:22])>=0 and np.max(x[:,19])<.055
    diss=x[:,22];quad=x[:,23];edelta=x[:,24];source_E=x[:,37]
    assert np.min(diss)>=0 and np.min(quad)>=0 and np.all(quad<=theta*diss+1e-12)
    update("flux_energy_identity_scalar_abs",np.max(abs(edelta+diss-quad)))
    update("flux_dissipation_bound_scalar_abs",np.max(np.maximum(0,edelta+(1-theta)*diss)))
    assert np.max(abs(edelta+diss-quad))<=1e-10 and np.max(np.maximum(0,edelta+(1-theta)*diss))<=1e-10
    rain=np.where(x[:,0]<32,dt*A/32768,0.)
    assert np.array_equal(x[:,26],rain) and np.array_equal(x[:,27],rain) and np.array_equal(x[:,25],2*rain)
    assert np.all(x[:,28:31]>=0) and np.all(source_E>=0) and np.all(source_E[x[:,0]>=32]==0)
    inout=x[:,25:31]
    cum=np.cumsum(inout,axis=0)
    close(cum,x[:,31:37],2e-13)
    # Independent exact summation at each of six snapshot clocks, signed face divergence
    # directly reconstructed from actual cumulative binary values, not flux recomputation.
    for k,t in enumerate(times):
        stats["snapshots"]+=1
        sourceV=[Q(0)]*289;sourceM=[[Q(0),Q(0)] for z in range(289)]
        rainq=Q(min(t,32))*Q(A)/32768
        for sp,no in enumerate((13*17+7,13*17+9)):sourceV[no]=rainq;sourceM[no][sp]=rainq
        f=dvg(cw[k]);g=[dvg(ct[k,:,sp]) for sp in (0,1)]
        v_err=max(abs(Q(float(v))-Q(A/32)-q-rv) for v,q,rv in zip(V[k],f,sourceV))
        m_err=max(abs(Q(float(M[k,no,sp]+R[k,no,sp]))-g[sp][no]-sourceM[no][sp]) for no in range(289) for sp in (0,1))
        update("node_water_cumulative_abs_m3",v_err);update("node_tracer_cumulative_abs_kg",m_err)
        assert v_err<Q(1,10**8) and m_err<Q(1,10**11)
        if k:
            stats["snapshot_intervals"]+=1
            fdelta=[a-b for a,b in zip(f,dvg(cw[k-1]))]
            gprev=[dvg(ct[k-1,:,sp]) for sp in (0,1)]
            raind=rainq-Q(min(times[k-1],32))*Q(A)/32768
            v_err=max(abs(Q(float(V[k,no]))-Q(float(V[k-1,no]))-fdelta[no]-(raind if no in (13*17+7,13*17+9) else 0)) for no in range(289))
            m_err=max(abs(Q(float(M[k,no,sp]+R[k,no,sp]))-Q(float(M[k-1,no,sp]+R[k-1,no,sp]))-(g[sp][no]-gprev[sp][no])-(raind if no==(13*17+7,13*17+9)[sp] else 0)) for no in range(289) for sp in (0,1))
            update("node_water_interval_abs_m3",v_err);update("node_tracer_interval_abs_kg",m_err)
            assert v_err<Q(1,10**8) and m_err<Q(1,10**11)
        # Ghost only cumulative outward (not absolute internal circulation).
        assert Q(float(cw[k,-1]))==f[-1] and all(Q(float(ct[k,-1,sp]))==g[sp][-1] for sp in (0,1))
        assert cw[k,-1]>=0 and np.min(ct[k,-1])>=0
        close(B[k],[2*float(rainq),float(rainq),float(rainq),cw[k,-1],*ct[k,-1]],2e-13)
        idx=int(t/dt)
        if idx:
            cs=np.array([math.fsum(x[:idx,j]) for j in range(25,31)])
            close(B[k],cs,2e-13)
            energy_expected=math.fsum([en(a["V0"]),*map(float,edelta[:idx]),*map(float,source_E[:idx])])
            eq=en(V[k]);update("snapshot_energy_abs",eq-energy_expected)
            assert abs(eq-energy_expected)<=1e-10*max(1,abs(eq),abs(energy_expected))
        # Independently verify scalar physical face equations at beginning of each *recorded* snapshot.
        # No claim of per-substep spatial recomputation, which is unavailable in storage.
        if idx<n:
            vals=face_from_snap(V[k],M[k],dt,delta);stats["snapshot_face_formula_rows"]+=545
            for label,v in vals.items():
                expected=x[idx,names.index(label)];update("snapshot_formula_"+label,v-expected)
                close(v,expected,2e-14,1e-10)
        # Global independent snapshot total mass.
        ww=math.fsum(V[k]);mm=[math.fsum(M[k,:,sp]+R[k,:,sp]) for sp in (0,1)]
        update("global_snapshot_water_m3",ww-(289*A/32+2*float(rainq)-cw[k,-1]))
        update("global_snapshot_tracer_kg",max(abs(v-float(rainq)+out) for v,out in zip(mm,ct[k,-1])))
        assert abs(ww-(289*A/32+2*float(rainq)-cw[k,-1]))<1e-8 and max(abs(v-float(rainq)+out) for v,out in zip(mm,ct[k,-1]))<1e-10
    h=V/A;hmir=np.max(abs(h.reshape(6,17,17)-h.reshape(6,17,17)[:,:,::-1]))
    mm=(M+R).reshape(6,17,17,2);tmir=np.max(abs(mm-mm[:,:,::-1,::-1]))/INPUT
    jc=M[:,14*17+8];tol=max(1e-12,INPUT*1e-9)
    assert hmir<=1e-12 and tmir<=1e-12 and np.all(jc[-1]>tol) and np.all(ct[-1,-1]>tol)
    row=E["arms"][name];close(hmir,row["mirror_h_m"],1e-15);close(tmir,row["mirror_tracer_normalized"],1e-15)
    close(jc,row["junction_tag_kg_snapshots"],1e-15);close(cw[:,-1],row["export_water_m3_snapshots"],1e-13);close(ct[:,-1],row["export_tags_kg_snapshots"],1e-17)
    close(row["final_mobile_kg"],M[-1].sum(0),1e-13);close(row["final_water_m3"],V[-1].sum(),1e-12);assert row["final_residue_kg"]==[0.,0.]
    for k in names[3:16]:close(x[:,names.index(k)].max(),row["maxima"][k],1e-14)
    print(name,"junction_mg",jc[-1]*1e6,"outlet_ug",ct[-1,-1]*1e9,"outlet_fraction",ct[-1,-1]/INPUT,"Fr/CFL/outbound",np.max(x[:,3:6],axis=0).tolist(),"minV",float(x[:,16].min()))
    arms[name]=(V,M,R,ct)
assert stats["steps"]==5632 and stats["snapshots"]==24
def compare(n1,n2):
    V,M,R,ct=arms[n1];v,m,r,t=arms[n2]
    return {"water_sup_m":float(np.max(abs(V-v))/A),"tracer_normalized_L1":(np.max(np.sum(abs(M+R-m-r),axis=1),axis=0)/INPUT).tolist(),"outlet_tag_diff_over_input":(np.max(abs(ct[:,-1]-t[:,-1]),axis=0)/INPUT).tolist()}
cm=compare("coarse","mid");mf=compare("mid","fine");ds=compare("fine","delta_half")
for k,data in [("coarse_mid",cm),("mid_fine",mf),("fine_delta_half",ds)]:
    for x,v in data.items():close(v,E[k][x],1e-15)
assert mf["water_sup_m"]<=.75*cm["water_sup_m"]+1e-12 and mf["water_sup_m"]<=.0005 and ds["water_sup_m"]<=.0001
assert all(y<=.75*x+1e-12 and y<=.005 for x,y in zip(cm["tracer_normalized_L1"],mf["tracer_normalized_L1"])) and all(v<=.005 for v in ds["tracer_normalized_L1"])
print("comparisons",cm,mf,ds,"stats",stats,"max_errors",errors,"wall",time.perf_counter()-t0)
print("LIMITED PASS, recorded cumulative signed faces/snapshots and every scalar step record; per-step spatial fields unarchived, no physical travel/mixing or bed evolution claim.")
