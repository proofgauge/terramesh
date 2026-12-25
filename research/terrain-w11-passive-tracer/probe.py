import hashlib, importlib.util, json, math, pathlib, time
from fractions import Fraction
import numpy as np

BASE=pathlib.Path(__file__).resolve().parent
OLD=BASE.parent/'terramesh-w10-finite-water-unit-private-20261225'/'probe.py'
OLD_SHA='5e73d762386f96ce1d7d58da2c33cc9adb8582eb4dac13c2a2f2f26dc84835dd'
DX=31.25; A=DX**2; NN=.05; G=9.81; DELTA=1e-6; HARD=1e-10
NGRID=17; NS=289; T=128.; RAINEND=32.; RAINRATE=A/32768.; INPUT=A/1024
TIMES=(0.,16.,32.,64.,96.,128.)
CONFIGS=(('coarse',.25,.4,DELTA),('mid',.125,.2,DELTA),('fine',.0625,.1,DELTA),('delta_half',.0625,.1,DELTA/2))
START=time.monotonic()
def require(c,msg):
    if not bool(c): raise ValueError(msg)
def budget(): require(time.monotonic()-START<=60.,'budget')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def digest(a): return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def jsave(name,x):
    with (BASE/name).open('x') as f: json.dump(x,f,separators=(',',':'),allow_nan=False); f.write('\n')
def rawsave(name,**vals):
    with (BASE/name).open('xb') as f: np.savez(f,**vals)
def rel(value,scale): return abs(float(value))/max(1.,abs(float(scale)))
def finite(a): return np.isfinite(a).all()
def total(a): return np.sum(a,dtype=np.float64)
def tvec(a): return np.sum(a,axis=0,dtype=np.float64)
def vecmax(a): return float(np.max(a)) if a.size else 0.
def vecmin(a): return float(np.min(a)) if a.size else 0.
def mesh(b,edge_pairs,outlet=None,xy=None):
    b=np.asarray(b)
    require(b.ndim==1 and np.issubdtype(b.dtype,np.number) and not np.iscomplexobj(b) and len(b)>=1 and finite(b),'bad bed')
    b=np.asarray(b,dtype='<f8').copy(); n=len(b)
    pairs=np.asarray(edge_pairs)
    if pairs.size==0: pairs=np.empty((0,2),dtype=np.int64)
    require(pairs.ndim==2 and pairs.shape[1]==2 and np.issubdtype(pairs.dtype,np.integer),'bad integer face shape')
    pairs=np.asarray(pairs,dtype='<i8').copy()
    require(np.all(pairs[:,0]>=0) and np.all(pairs[:,0]<n) and np.all(pairs[:,1]<=n) and np.all(pairs[:,0]<pairs[:,1]),'invalid face ids/order')
    require(len(set(map(tuple,pairs.tolist())))==len(pairs),'duplicate shared face')
    gh=np.nonzero(pairs[:,1]==n)[0]
    if outlet is None: require(len(gh)==0,'unlisted outlet')
    else:
        require(type(outlet) is int and 0<=outlet<n and len(gh)==1 and pairs[gh[0],0]==outlet,'wrong outlet')
        require(b[outlet]>=0.,'outlet bed below prescribed ghost')
    a=np.full(n,A,dtype='<f8')
    deg=np.bincount(pairs.ravel(),minlength=n+1)[:n]
    require(np.all(deg<=4),'degree exceeds bound')
    if xy is None: xy=np.zeros((n,2),dtype='<f8')
    xy=np.asarray(xy,dtype='<f8')
    require(xy.shape==(n,2) and finite(xy),'xy shape')
    ghost=-1 if outlet is None else int(gh[0])
    return dict(b=b,a=a,edges=pairs,xy=xy,degree=deg,ghost=ghost,outlet=outlet,n=n,bedsha=digest(b))
def grid():
    rr,cc=np.indices((NGRID,NGRID)); x=cc-8.; s=np.maximum(0.,(15.-rr)/3.)
    b=(.001*(16.-rr)+.00025*np.minimum((x-s)**2,(x+s)**2)).ravel()
    require(np.array_equal(b.reshape(17,17),b.reshape(17,17)[:,::-1]),'Bed exact left-right mirror')
    require(np.min(b)>=0. and np.max(b)<=.02225+1e-15,'analytic bed range')
    pairs=[]
    for r in range(NGRID):
        for c in range(NGRID):
            i=r*NGRID+c
            if c+1<NGRID:pairs.append((i,i+1))
            if r+1<NGRID:pairs.append((i,i+NGRID))
    outlet=16*NGRID+8
    pairs.append((outlet,NS))
    obj=mesh(b,pairs,outlet,np.column_stack((cc.ravel()*DX,rr.ravel()*DX)))
    require(len(pairs)==545 and obj['n']==NS and np.all(obj['degree']<=4),'fixed grid faces')
    return obj
def state(mesh_,V,M,R):
    n=mesh_['n']; V=np.asarray(V); M=np.asarray(M); R=np.asarray(R)
    require(V.shape==(n,) and M.shape==R.shape==(n,2) and all(np.issubdtype(x.dtype,np.number) and not np.iscomplexobj(x) for x in (V,M,R)),'state shape')
    require(all(finite(x) and np.all(x>=0.) for x in (V,M,R)),'negative/nonfinite state')
    require(np.all(M[V==0.]==0.),'mobile mass in dry cell')
    return V.astype(float,copy=False),M.astype(float,copy=False),R.astype(float,copy=False)
def energy(b,a,V): return total(b*V+V*V/(2*a))
def bc(idx,weights,n): return np.bincount(idx,weights=weights,minlength=n+1)
def flux_step(g,V,M,R,dt,theta,delta):
    V,M,R=state(g,V,M,R); n=g['n']; b=g['b']; a=g['a']; i=g['edges'][:,0]; j=g['edges'][:,1]
    require(math.isfinite(dt) and dt>0. and theta in (.4,.2,.1) and delta in (DELTA,DELTA/2),'invalid time/parameters')
    h=V/a; eta=b+h; ee=np.r_[eta,0.]; bb=np.r_[b,0.]; vv=np.r_[V,0.]; hh=np.r_[h,0.]
    gap=ee[i]-ee[j]; slope=gap/DX
    hf=np.maximum(0.,np.maximum(ee[i],ee[j])-np.maximum(bb[i],bb[j]))
    C=hf**(5/3)/(NN*np.sqrt(np.hypot(slope,delta)))
    F=C*gap; donor=np.where(F>=0.,i,j); q=dt*F
    require(finite(C) and finite(F) and np.all(C>=0.) and np.all(F*gap>=0.) and np.all((hf>0.)|(F==0.)),'face conductance/sign')
    require(np.all((F==0.)|((vv[donor]>0.)&(hf<=hh[donor]+1e-12))),'dry donor or invalid depth')
    if g['ghost']>=0: require(q[g['ghost']]>=0.,'ghost inflow not permitted')
    fr=np.zeros_like(F); wet=hf>0.
    fr[wet]=np.abs(F[wet])/(DX*hf[wet]*np.sqrt(G*hf[wet]))
    require(finite(fr) and vecmax(fr)<=.5,'Fr applicability')
    Csum=(bc(i,C,n)+bc(j,C,n))[:n]; outgoing=bc(donor,np.abs(q),n)[:n]
    frac=np.divide(outgoing,V,out=np.zeros_like(V),where=V>0.)
    require(np.all((V>0.)|(outgoing==0.)) and vecmax(dt*Csum/a)<=theta+1e-12 and vecmax(frac)<=theta+1e-12,'CFL and donor positivity')
    dV=(bc(i,-q,n)+bc(j,q,n))[:n]; Vf=V+dV
    require(finite(Vf) and np.all(Vf>=0.) and np.all(Vf>=V*(1-theta)-1e-12*np.maximum(1.,V)),'water nonnegative')
    lo=ee.copy(); hi=ee.copy()
    np.minimum.at(lo,i,ee[j]); np.minimum.at(lo,j,ee[i]); np.maximum.at(hi,i,ee[j]); np.maximum.at(hi,j,ee[i])
    etaf=b+Vf/a
    require(np.all(etaf>=lo[:n]-1e-12) and np.all(etaf<=hi[:n]+1e-12),'eta convex')
    conc=np.divide(M,V[:,None],out=np.zeros_like(M),where=V[:,None]>0.)
    require(finite(conc) and np.all(conc>=0.),'concentration')
    concg=np.vstack((conc,np.zeros((1,2))))
    tq=q[:,None]*concg[donor]
    require(finite(tq),'finite tracer transfer')
    dM=np.column_stack([(bc(i,-tq[:,k],n)+bc(j,tq[:,k],n))[:n] for k in (0,1)])
    Mf=M+dM
    mout=np.column_stack([bc(donor,np.abs(tq[:,k]),n)[:n] for k in (0,1)])
    require(np.all(mout<=theta*M+1e-12*np.maximum(1.,M)),'tracer donor guard')
    require(finite(Mf) and np.all(Mf>=0.) and np.all(Mf>=(1-theta)*M-1e-12*np.maximum(1.,M)),'tracer positivity')
    require(np.all(Mf[Vf==0.]==0.),'unexpected dry mobile in flux')
    waterout=float(q[g['ghost']]) if g['ghost']>=0 else 0.
    tracerout=tq[g['ghost']].copy() if g['ghost']>=0 else np.zeros(2)
    wr=rel(total(Vf)-total(V)+waterout,total(V)+waterout)
    tmr=max(rel(x,y) for x,y in zip(tvec(Mf)+tvec(R)-tvec(M)-tvec(R)+tracerout,tvec(M)+tvec(R)+tracerout))
    E0=energy(b,a,V); E1=energy(b,a,Vf); diss=dt*total(C*gap**2); quad=total(dV*dV/(2*a))
    er=rel(E1-E0+diss-quad,abs(E0)+abs(E1)+diss+quad)
    eb=rel(max(0.,E1-E0+(1-theta)*diss),abs(E0)+diss)
    require(max(wr,tmr,er,eb)<=HARD and finite(np.array([E0,E1,diss,quad,wr,tmr,er,eb])),'water/tracer/energy ledger')
    return dict(V=Vf,M=Mf,R=R,q=q,tq=tq,water_out=waterout,tracer_out=tracerout,E0=E0,E1=E1,diss=diss,quad=quad,
                maxFr=vecmax(fr),maxCFL=vecmax(dt*Csum/a),maxOut=vecmax(frac),water_res=wr,tracer_res=tmr,energy_res=er,energy_bound=eb,max_hf=vecmax(hf),
                max_conc=vecmax(conc),max_combined_conc=vecmax(tvec(conc.T)))
def source_step(g,V,M,R,win,wout,tin):
    V,M,R=state(g,V,M,R); win=np.asarray(win); wout=np.asarray(wout); tin=np.asarray(tin)
    require(win.shape==wout.shape==V.shape and tin.shape==M.shape and all(finite(x) and np.all(x>=0.) for x in (win,wout,tin)),'bad source arrays')
    require(np.all(V+win>=wout),'prescribed water-only sink overdraft')
    vnew=V+win-wout; mnew=M+tin; transfer=np.where(vnew[:,None]==0.,mnew,0.)
    mnew=mnew-transfer; rnew=R+transfer   # explicit dry-residue transfer, never discard
    vnew,mnew,rnew=state(g,vnew,mnew,rnew)
    dv=win-wout; a=g['a']; b=g['b']; E0=energy(b,a,V); E1=energy(b,a,vnew)
    predicted=total((b+V/a)*dv+dv*dv/(2*a))
    wr=rel(total(vnew)-total(V)-total(win)+total(wout),total(V)+total(win)+total(wout))
    tr=max(rel(x,y) for x,y in zip(tvec(mnew)+tvec(rnew)-tvec(M)-tvec(R)-tvec(tin),tvec(M)+tvec(R)+tvec(tin)))
    er=rel(E1-E0-predicted,abs(E1)+abs(E0)+abs(predicted))
    require(max(wr,tr,er)<=HARD and finite(np.array([E0,E1,predicted,wr,tr,er])),'source ledger')
    return dict(V=vnew,M=mnew,R=rnew,dry_transfer=transfer,water_in=float(total(win)),water_out=float(total(wout)),tracer_in=tvec(tin),water_res=wr,tracer_res=tr,energy_res=er,Epred=predicted,E1=E1)
def preflight():
    require(sha(OLD)==OLD_SHA,'old source hash')
    spec=importlib.util.spec_from_file_location('w10_locked',OLD); old=importlib.util.module_from_spec(spec); spec.loader.exec_module(old)
    require(old.A==A and old.DX==DX and old.N==NN and old.G==G and old.DELTA==DELTA,'old constants')
    # Rational bound for both deltas. h_max=.055, hf^(2/3)<.15, sqrt(delta/2)>.0007.
    cmax=Fraction(55,1000)*Fraction(15,100)/(Fraction(1,20)*Fraction(7,10000))
    require(Fraction(55,1000)**2<Fraction(15,100)**3 and Fraction(7,10000)**2<Fraction(1,2000000) and Fraction.from_float(DELTA/2)>Fraction(7,10000)**2 and Fraction.from_float(NN)>=Fraction(1,20),'analytic conductance')
    require(Fraction(2225,100000)+Fraction(1,32)+Fraction(1,1024)<Fraction(55,1000),'max eta')
    fr2=Fraction(55,1000)/Fraction.from_float(DX)/(Fraction(1,20)**2*Fraction.from_float(G))
    require(fr2<Fraction(269,1000)**2,'Fr upper')
    bounds=[]
    for tag,dt,theta,d in CONFIGS:
        frac=Fraction.from_float(dt)*4*cmax/Fraction.from_float(A)
        require(frac<Fraction.from_float(theta) and all(Fraction.from_float(t)/Fraction.from_float(dt)==int(t/dt) for t in TIMES),'nested global CFL bound')
        bounds.append(dict(tag=tag,max_CFL_and_donor=float(frac),dt=dt))
    gg=grid(); require(gg['n']==289,'grid preflight')
    # One-cell boundary outlet analytic, no new outside cell water.
    g=mesh([0.],[[0,1]],0); V=np.array([A/32]); M=np.array([[2.,1.]]); R=np.zeros((1,2))
    f=flux_step(g,V,M,R,.25,.4,DELTA); h=1/32; slope=h/DX
    q=.25*DX/NN*h**(5/3)*slope/(slope*slope+DELTA**2)**.25
    tq=q*M[0]/V[0]
    require(abs(f['water_out']-q)<=1e-14 and np.max(np.abs(f['tracer_out']-tq))<=1e-14 and np.max(np.abs(f['M']-(M-tq)))<=1e-14,'outlet independent one-step')
    # Two-cell independent shared sign + old W10 water helper crosscheck.
    g2=mesh([0.,0.],[[0,1]]); V2=np.array([A/32,A/64]); M2=np.array([[2.,0.],[0.,1.]]); R2=np.zeros((2,2))
    f2=flux_step(g2,V2,M2,R2,.25,.4,DELTA)
    h2=1/32; slope2=(1/32-1/64)/DX
    q2=.25*DX/NN*h2**(5/3)*slope2/(slope2*slope2+DELTA**2)**.25
    ref=old.flux_step((0.,0.),(A,A),((0,1,DX,DX),),V2.tolist(),.25,.4,DELTA)
    require(np.max(np.abs(f2['V']-np.asarray(ref['V'])))<=1e-12 and abs(f2['q'][0]-q2)<=1e-14,'locked W10 water parity')
    expected=M2+np.stack((-q2*M2[0]/V2[0],q2*M2[0]/V2[0]))
    require(np.max(np.abs(f2['M']-expected))<=1e-14,'independent tracer one-step')
    fm=flux_step(g2,V2[::-1].copy(),M2[::-1].copy(),R2,.25,.4,DELTA)
    require(np.array_equal(fm['V'],f2['V'][::-1]) and np.array_equal(fm['M'],f2['M'][::-1]),'mirror one-step')
    # 3-cell dry crest static, explicit residue separate.
    g3=mesh([0.,.125,0.],[[0,1],[1,2]])
    V3=np.array([A/16,0.,A/16]); M3=np.array([[1.,0.],[0.,0.],[0.,1.]])
    R3=np.array([[0.,0.],[2.,3.],[0.,0.]])
    f3=flux_step(g3,V3,M3,R3,.25,.4,DELTA)
    require(np.array_equal(f3['V'],V3) and np.array_equal(f3['M'],M3) and np.array_equal(f3['R'],R3) and np.all(f3['q']==0.),'dry crest closed exact')
    gd=mesh([0.],[]); Vd=np.array([A/64]); Md=np.array([[.5,.25]]); Rd=np.array([[3.,2.]])
    dr=source_step(gd,Vd,Md,Rd,np.zeros(1),Vd.copy(),np.zeros((1,2)))
    require(dr['V'][0]==0. and np.all(dr['M']==0.) and np.array_equal(dr['R'],Rd+Md),'explicit dry residue')
    rw=source_step(gd,dr['V'],dr['M'],dr['R'],Vd.copy(),np.zeros(1),np.zeros((1,2)))
    require(np.array_equal(rw['R'],Rd+Md) and np.array_equal(rw['V'],Vd) and np.all(rw['M']==0.),'no spontaneous redissolution')
    def rejected(fn):
        try: fn()
        except ValueError: return True
        return False
    bad=[rejected(lambda:mesh([float('nan')],[])),rejected(lambda:mesh([0.,0.],[[0,1],[0,1]])),
         rejected(lambda:mesh([0.],[[0,1]])),rejected(lambda:mesh([0.,0.],[[0,2]],1)),
         rejected(lambda:mesh([0.,0.],[[.5,1.]])),rejected(lambda:state(g2,V2,np.zeros((2,1)),R2)),
         rejected(lambda:state(g2,np.array([-1.,0.]),M2,R2)),rejected(lambda:state(g2,V2,np.array([[float('nan'),0.],[0.,0.]]),R2)),
         rejected(lambda:state(gd,np.zeros(1),Md,Rd)),rejected(lambda:source_step(gd,Vd,Md,Rd,np.zeros(1),Vd+1.,np.zeros((1,2)))),
         rejected(lambda:source_step(gd,Vd,Md,Rd,np.zeros(1),np.zeros(1),-Md)),rejected(lambda:flux_step(g2,V2,M2,R2,-1.,.4,DELTA)),
         rejected(lambda:state(gd,Vd,np.array([[-1.,0.]]),Rd))]
    require(all(bad),'negative preflight')
    return dict(status='PASS',old_source_sha=OLD_SHA,one_cell_outlet_q=float(q),one_cell_tracer_export=tq.tolist(),
                two_cell_q=float(q2),old_water_parity_max_m3=vecmax(np.abs(f2['V']-np.asarray(ref['V']))),
                dry_crest_q=f3['q'].tolist(),dry_residue_after=dr['R'].tolist(),rewet_R=rw['R'].tolist(),invalid_rejections=len(bad),
                analytic_C_upper=float(cmax),analytic_Fr_upper=math.sqrt(float(fr2)),bounds=bounds,bed_sha=gg['bedsha'])
NAMES=('t','tn','dt','max_Fr','max_CFL','max_out_fraction','flux_water_residual','flux_tracer_residual','energy_identity','energy_bound',
       'source_water_residual','source_tracer_residual','source_energy_residual','cumulative_water_residual','cumulative_tracer_residual','cumulative_energy_residual',
       'min_V','min_M','min_R','max_face_h','max_conc','max_combined_conc','dissipation','energy_quad','flux_E_delta','rain_V','rain_A','rain_B',
       'out_V','out_A','out_B','cum_rain_V','cum_rain_A','cum_rain_B','cum_out_V','cum_out_A','cum_out_B','source_E_pred')
def run(g,tag,dt,theta,delta):
    n=g['n']; V0=np.full(n,A/32); M0=np.zeros((n,2)); R0=np.zeros((n,2)); V=V0.copy(); M=M0.copy(); R=R0.copy()
    ne=len(g['edges']); cq=np.zeros(ne); ctq=np.zeros((ne,2))
    W0=float(total(V0)); E0=energy(g['b'],g['a'],V0); rin=0.; rout=0.; tin=np.zeros(2); tout=np.zeros(2); Ecum=0.
    logs=[]; snap_t=[]; sv=[]; sm=[]; sr=[]; sq=[]; stq=[]; sb=[]
    ids=(13*17+7,13*17+9); out=g['ghost']
    def snapshot(t):
        snap_t.append(t); sv.append(V.copy()); sm.append(M.copy()); sr.append(R.copy()); sq.append(cq.copy()); stq.append(ctq.copy()); sb.append(np.r_[rin,tin,rout,tout])
    def save_raw(name,**extra):
        rawsave(name,b=g['b'],a=g['a'],xy=g['xy'],edges=g['edges'],degree=g['degree'],V0=V0,M0=M0,R0=R0,
                snap_t=np.array(snap_t),V=np.array(sv),M=np.array(sm),R=np.array(sr),cum_face_water=np.array(sq),cum_face_tracer=np.array(stq),
                snapshot_budget=np.array(sb),step_metrics=np.array(logs).reshape((-1,len(NAMES))),metric_names=np.array(NAMES),
                last_V=V,last_M=M,last_R=R,last_cum_face_water=cq,last_cum_face_tracer=ctq,tag=np.array(tag),dt=np.array(dt),theta=np.array(theta),delta=np.array(delta),**extra)
    snapshot(0.); steps=int(T/dt)
    try:
        for k in range(steps):
            t=k*dt; tn=(k+1)*dt
            require(tn-t==dt,'nested time exact')
            f=flux_step(g,V,M,R,dt,theta,delta)
            dur=max(0.,min(tn,RAINEND)-max(t,0.)); win=np.zeros(n); wt=np.zeros((n,2))
            for species,i in enumerate(ids): win[i]=RAINRATE*dur; wt[i,species]=RAINRATE*dur
            src=source_step(g,f['V'],f['M'],f['R'],win,np.zeros(n),wt)
            require(np.all(src['dry_transfer']==0.) and src['water_out']==0. and np.all(src['R']==0.),'main no drying/sink')
            V,M,R=src['V'],src['M'],src['R']; cq+=f['q']; ctq+=f['tq']
            rin+=src['water_in']; rout+=f['water_out']; tin+=src['tracer_in']; tout+=f['tracer_out']
            Ecum+=-f['diss']+f['quad']+src['Epred']
            wr=rel(total(V)-W0-rin+rout,W0+rin+rout)
            tr=max(rel(x,y) for x,y in zip(tvec(M)+tvec(R)-tin+tout,tin+tout))
            er=rel(src['E1']-E0-Ecum,abs(E0)+abs(Ecum))
            require(max(wr,tr,er)<=HARD and digest(g['b'])==g['bedsha'],'main cumulative ledger/bed')
            require(np.max(np.abs(tout-ctq[out]))<=1e-12 and abs(rout-cq[out])<=1e-12,'face/export receipt')
            logs.append([t,tn,dt,f['maxFr'],f['maxCFL'],f['maxOut'],f['water_res'],f['tracer_res'],f['energy_res'],f['energy_bound'],
                         src['water_res'],src['tracer_res'],src['energy_res'],wr,tr,er,vecmin(V),vecmin(M),vecmin(R),f['max_hf'],f['max_conc'],f['max_combined_conc'],
                         f['diss'],f['quad'],f['E1']-f['E0'],src['water_in'],*src['tracer_in'],f['water_out'],*f['tracer_out'],rin,*tin,rout,*tout,src['Epred']])
            if tn in TIMES:snapshot(tn)
            if k%128==0: budget()
        require(snap_t==list(TIMES) and len(logs)==steps and rin==2*INPUT and np.array_equal(tin,np.array([INPUT,INPUT])),'exact event/snap/source')
    except Exception as e:
        save_raw('partial-'+tag+'.npz',failure=np.array(str(e)))
        raise
    fname=tag+'.npz'; save_raw(fname)
    return dict(file=fname,sha256=sha(BASE/fname),step_count=steps,bedsha=g['bedsha'])
def metrics(rec):
    with np.load(BASE/rec['file'],allow_pickle=False) as x:
        require(digest(x['b'])==rec['bedsha'] and list(x['snap_t'])==list(TIMES),'readback exact bed/time')
        h=x['V']/A; m=x['M']; r=x['R']; logs=x['step_metrics']; budget_=x['snapshot_budget']; V=x['V']; 
        outm=x['cum_face_tracer'][:,-1,:]; outv=x['cum_face_water'][:,-1]
        junction=m[:,14*17+8,:]; tol=max(1e-12,1e-9*INPUT)
        hmirror=float(np.max(np.abs(h.reshape(6,17,17)-h.reshape(6,17,17)[:,:,::-1])))
        mm=(m+r).reshape(6,17,17,2)
        mmirror=float(np.max(np.abs(mm-mm[:,:,::-1,::-1]))/INPUT)
        mirrorpass=hmirror<=1e-12 and mmirror<=1e-12
        transport=bool(np.all(junction[-1]>tol) and np.all(outm[-1]>tol))
        maxs={key:float(np.max(logs[:,NAMES.index(key)])) for key in NAMES[3:16]}
        return dict(tag=str(x['tag']),mirror_h_m=hmirror,mirror_tracer_normalized=mmirror,mirror_pass=mirrorpass,transport_observable_pass=transport,
                    junction_tag_kg_snapshots=junction.tolist(),export_water_m3_snapshots=outv.tolist(),export_tags_kg_snapshots=outm.tolist(),threshold_kg=tol,
                    final_water_m3=float(total(V[-1])),final_mobile_kg=tvec(m[-1]).tolist(),final_residue_kg=tvec(r[-1]).tolist(),
                    actual_input=budget_[-1,:3].tolist(),all_budget_rows=budget_.tolist(),maxima=maxs)
def compare(a,b):
    with np.load(BASE/a['file'],allow_pickle=False) as x, np.load(BASE/b['file'],allow_pickle=False) as y:
        require(np.array_equal(x['snap_t'],y['snap_t']),'same times')
        h=float(np.max(np.abs(x['V']-y['V']))/A)
        tracer=np.max(np.sum(np.abs((x['M']+x['R'])-(y['M']+y['R'])),axis=1),axis=0)/INPUT
        out=np.max(np.abs(x['cum_face_tracer'][:,-1]-y['cum_face_tracer'][:,-1]),axis=0)/INPUT
        return dict(water_sup_m=h,tracer_normalized_L1=tracer.tolist(),outlet_tag_diff_over_input=out.tolist())
def main():
    p=preflight(); jsave('preflight.json',p); print('PREFLIGHT PASS',flush=True); budget()
    g=grid(); receipt={}
    for tag,dt,theta,delta in CONFIGS:
        receipt[tag]=run(g,tag,dt,theta,delta); print('RAW',tag,receipt[tag]['sha256'],flush=True); budget()
    jsave('RAW-RECEIPT.json',dict(status='ALL_4_ARMS_RECORDED',bed_sha=g['bedsha'],arms=receipt,elapsed_s=time.monotonic()-START))
    results={tag:metrics(r) for tag,r in receipt.items()}
    cm=compare(receipt['coarse'],receipt['mid']); mf=compare(receipt['mid'],receipt['fine']); ds=compare(receipt['fine'],receipt['delta_half'])
    waterconv=mf['water_sup_m']<=.75*cm['water_sup_m']+1e-12 and mf['water_sup_m']<=.0005
    waterdelta=ds['water_sup_m']<=.0001
    tracerconv=[y<=.75*x+1e-12 and y<=.005 for x,y in zip(cm['tracer_normalized_L1'],mf['tracer_normalized_L1'])]
    tracerdelta=[v<=.005 for v in ds['tracer_normalized_L1']]
    ok=waterconv and waterdelta and all(tracerconv) and all(tracerdelta) and all(r['mirror_pass'] and r['transport_observable_pass'] for r in results.values())
    require(sha(OLD)==OLD_SHA,'old source after')
    out=dict(status='LIMITED_PASSIVE_TRACER_UNIT_PASS' if ok else 'HOLD',water_and_tracer_hard_all_pass=True,water_convergence_pass=waterconv,water_delta_pass=waterdelta,
             tracer_convergence_pass=tracerconv,tracer_delta_pass=tracerdelta,coarse_mid=cm,mid_fine=mf,fine_delta_half=ds,
             raw_receipt_sha=sha(BASE/'RAW-RECEIPT.json'),arms=results,elapsed_s=time.monotonic()-START)
    budget(); jsave('evidence.json',out); print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':
    try: main()
    except Exception as e:
        try: jsave('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-START))
        except Exception: pass
        raise
