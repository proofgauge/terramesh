import hashlib,importlib.util,json,math,pathlib,time
from fractions import Fraction
import numpy as np
BASE=pathlib.Path(__file__).resolve().parent
W11D=BASE.parent/'terramesh-w11-passive-tracer-private-20261225'
W12D=BASE.parent/'terramesh-w12-finite-exchange-unit-private-20261225'
W11SRC='36802f7d22fb15086e6a7d749c16e8eb5ec2349a3b80e5ee6bdf129ab52d7a01'
W11DATA='c9c6a0e4a4dd00e2090c427ec0cf6b79e953b4c76e01bc8a9c069f52705b122d'
W11RAW='41ce320192a08ebd4db0a622e2e0808976b4eeb24e907bdcf9f260bc64dee9bf'
W12SRC='e5a68a72b573f287bfe68d3a28e80b50ef0e27aad2ac891afc0e39a1e9a3d1e4'
W12DATA='fb54e27186406be995dd22a3aa45647214261ac16eaf2c032e61943977db2107'
# W12 evidence full recorded SHA (not a prefix)
DX=31.25; AREA=DX**2; RHO=2650.; PHI=.4; BULK=RHO*(1-PHI); RHOW=1000.; G=9.81
KE=.01; TAUC=.005; WS=.0001; HARD=1e-10; BOUND=8/(BULK*AREA)
CONFIGS=(('coarse',.25,.4,1e-6),('mid',.125,.2,1e-6),('fine',.0625,.1,1e-6),('delta_half',.0625,.1,5e-7))
TIMES=(0.,16.,32.,64.,96.,128.); SRC=(13*17+7,13*17+9); START=time.monotonic()
def require(c,msg):
    if not bool(c):raise ValueError(msg)
def budget():require(time.monotonic()-START<=60.,'budget')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dig(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def save(name,x):
    with (BASE/name).open('x') as f:json.dump(x,f,separators=(',',':'),allow_nan=False);f.write('\n')
def rawsave(name,**x):
    with (BASE/name).open('xb') as f:np.savez(f,**x)
def finite(x):return np.isfinite(x).all()
def vmax(x):return float(np.max(x)) if x.size else 0.
def vmin(x):return float(np.min(x)) if x.size else 0.
def sum2(x):return np.sum(x,axis=0,dtype=np.float64)
def total(x):return float(np.sum(x,dtype=np.float64))
def rel(x,s):return abs(float(x))/max(1.,abs(float(s)))
def check_old():
    require(sha(W11D/'probe.py')==W11SRC and sha(W11D/'evidence.json')==W11DATA and sha(W11D/'fine.npz')==W11RAW,'old W11 immutable')
    require(sha(W12D/'probe.py')==W12SRC and sha(W12D/'evidence.json')==W12DATA,'old W12 immutable')
def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def factors(x):
    require(finite(x) and np.all(x>=0.),'lambda dt')
    p=-np.expm1(-x); decay=np.exp(-x)
    f=np.divide(p,x,out=np.ones_like(x),where=x>0.); one=1.-f
    small=x<1e-4; y=x[small]; one[small]=y*(.5+y*(-1/6+y*(1/24+y*(-1/120+y/720)))); f[small]=1.-one[small]
    require(all(finite(a) and np.all((a>=0.)&(a<=1.)) for a in (p,decay,f,one)),'settling factors')
    return decay,p,f,one
def dilute(M,V,rho=RHO):
    require(np.all(M[V==0.]==0.),'dry mobile invalid')
    fraction=np.divide(np.sum(M,axis=1),rho*V,out=np.zeros_like(V),where=V>0.)
    require(finite(fraction) and np.all(fraction>=0.) and vmax(fraction)<=.01,'combined dilute fraction')
    return vmax(fraction)
def exchange(S,P,M,V,tau,dt,A=AREA,rho=RHO,phi=PHI,ke=KE,tauc=TAUC,ws=WS):
    S,P,M,V,tau=(np.asarray(x,dtype=float) for x in (S,P,M,V,tau))
    n=len(V)
    require(S.shape==P.shape==M.shape==(n,2) and V.shape==tau.shape==(n,), '2tag exchange shape')
    require(all(finite(x) and np.all(x>=0.) for x in (S,P,M,V,tau)),'negative or nonfinite exchange')
    require(np.all(np.count_nonzero(S,axis=1)<=1),'two native tags not allowed')
    require(finite(np.array([dt,A,rho,phi,ke,tauc,ws])) and dt>0 and A>0 and rho>0 and 0<=phi<1 and min(ke,tauc,ws)>=0,'exchange parameter')
    d0=dilute(M,V,rho)
    l=np.divide(ws,V/A,out=np.zeros_like(V),where=V>0.); lam=l[:,None]
    ep=A*ke*np.maximum(tau-tauc,0.)[:,None]*(S>0.)*(V[:,None]>0.)
    allowed=(ep>0.)&(S>0.)
    depl=np.divide(S,ep,out=np.full_like(S,np.inf),where=allowed)
    hit=allowed&(dt>=depl)
    te=np.where(allowed,np.minimum(dt,depl),0.)
    E=np.where(hit,S,ep*te); S1=np.where(hit,0.,S-E)
    rest=dt-te
    a,p,f,g=factors(lam*te); b,q,fr,gr=factors(lam*rest)
    Me=M*a+E*f; Da=M*p+E*g; Dr=Me*q; D=Da+Dr
    M1=Me*b; P1=P+D
    require(all(finite(x) and np.all(x>=0.) for x in (E,D,S1,P1,M1,te,rest)) and np.all(E<=S) and np.all(S1<=S) and np.all(P1>=P),'finite supply/exchange nonnegative')
    d1=dilute(np.maximum(np.maximum(M,Me),M1),V,rho)
    res= max(vmax(np.abs((S1+P1+M1)-(S+P+M))/np.maximum(1.,S+P+M)),
             vmax(np.abs(S1-S+E)/np.maximum(1.,S+E)),
             vmax(np.abs(P1-P-D)/np.maximum(1.,P+D)),
             vmax(np.abs(M1-M-E+D)/np.maximum(1.,M+E+D)))
    require(res<=HARD and np.all(E[V==0.]==0.) and np.all(D[V==0.]==0.),'exchange ledgers/dry')
    return dict(S=S1,P=P1,M=M1,E=E,D=D,te=te,hit=hit,lambda_per_s=l,Me=Me,res=res,max_dilute=max(d0,d1))
def geom(bref,inert,B0,S,P,A=AREA):
    B=np.sum(S+P,axis=1); grain=B/RHO; pore=PHI*B/BULK; bulk=B/BULK
    bed=bref+(B-B0)/(BULK*A); zr=inert+bulk/A
    err=vmax(np.abs((bed-inert)*BULK*A-B)/np.maximum(1.,B))
    relvol=vmax(np.abs(grain+pore-bulk)/np.maximum(1.,bulk))
    require(finite(bed) and np.all(bed>=inert-1e-15) and vmax(np.abs(bed-zr))<=1e-15 and err<=HARD and relvol<=HARD,'bed mapping/porosity')
    return dict(b=bed,B=B,grain=grain,pore=pore,bulk=bulk,bed_res=err,volume_res=relvol)
def stress(g,V,q):
    n=g['n']; i=g['edges'][:,0];j=g['edges'][:,1]
    ee=np.r_[g['b']+V/g['a'],0.]; bb=np.r_[g['b'],0.]
    gap=ee[i]-ee[j]; hf=np.maximum(0.,np.maximum(ee[i],ee[j])-np.maximum(bb[i],bb[j]))
    require(np.all(q*gap>=0.) and np.all((q==0.)|(hf>0.)),'stress actual face sign')
    donor=np.where(q>0.,i,j); val=RHOW*G*hf*np.abs(gap/DX)
    tau=np.zeros(n+1); np.maximum.at(tau,donor,np.where(q!=0.,val,0.))
    require(finite(tau) and tau[n]==0.,'no ghost donor')
    return tau[:n]
def setup(w11):
    g=w11.grid()
    with np.load(W11D/'fine.npz',allow_pickle=False) as x:
        require(np.array_equal(g['b'],x['b']) and np.array_equal(g['edges'],x['edges']) and np.array_equal(g['xy'],x['xy']),'old manufactured reference match')
    b_ref=g['b'].copy(); n=g['n']; S=np.zeros((n,2)); S[SRC[0],0]=4.; S[SRC[1],1]=4.; P=np.zeros((n,2)); M=P.copy()
    B0=np.sum(S,axis=1); inert=b_ref-B0/(BULK*AREA); V=np.full(n,AREA/32.)
    require(np.all(inert>=0.),'inert base')
    z=geom(b_ref,inert,B0,S,P)
    require(np.array_equal(z['b'],b_ref) and dig(z['b'])==g['bedsha'],'initial bed bits')
    return g,b_ref,inert,B0,V,S,P,M
def preflight(w11,w12):
    g,br,ib,B0,V,S,P,M=setup(w11)
    # Analytic same finite geometry and donor/Fr bound.
    a=Fraction.from_float(AREA); rho=Fraction(1590); bm=Fraction(8)/(rho*a)
    require(Fraction(2225,100000)+Fraction(1,32)+Fraction(1,1024)+bm<Fraction(55,1000),'eta morph bound')
    require(Fraction(55,1000)**2<Fraction(15,100)**3 and Fraction(7,10000)**2<Fraction(1,2000000),'face bound')
    cmax=Fraction(55,1000)*Fraction(15,100)/(Fraction(1,20)*Fraction(7,10000))
    bounds=[]
    for tag,dt,theta,d in CONFIGS:
        v=Fraction.from_float(dt)*4*cmax/a
        require(v<Fraction.from_float(theta) and all(t/dt==int(t/dt) for t in TIMES),'analytic/nested bound')
        bounds.append(dict(tag=tag,CFL_upper=float(v)))
    # Exact prior W12 scalar one-step comparisons across all cases.
    errs=[]
    for name,q,tau,ws,dt in w12.CASES:
        ss=np.array([[q['S'],0.]]);pp=np.array([[q['P'],0.]]);mm=np.array([[q['M'],0.]]);vv=np.array([q['V']])
        r=exchange(ss,pp,mm,vv,np.array([tau]),dt,A=w12.AREA,rho=w12.RHO,phi=w12.PHI,ke=w12.KE,tauc=w12.TAUC,ws=ws)
        z=w12.exchange(q,tau,ws,dt)
        delta=max(abs(r[k][0,0]-z['q1'][k]) for k in ('S','P','M'))
        delta=max(delta,abs(r['E'][0,0]-z['E']),abs(r['D'][0,0]-z['D']))
        require(delta<=1e-12,'old W12 scalar parity')
        errs.append(dict(case=name,max_abs_kg=delta))
    for tag in (0,1):
        ss=np.array([[4.,0.]]) if tag==0 else np.array([[0.,4.]])
        pp=np.array([[.1,.2]]);mm=np.array([[.15,.3]]);vv=np.array([AREA/32])
        x=exchange(ss,pp,mm,vv,np.array([.03]),1.)
        diff=[]
        for k in (0,1):
            z=w12.exchange(dict(S=ss[0,k],P=pp[0,k],M=mm[0,k],V=vv[0]),.03,WS,1.,A=AREA,ke=KE,tauc=TAUC)
            diff.extend(abs(x[key][0,k]-z['q1'][key]) for key in ('S','P','M'))
            diff.extend([abs(x['E'][0,k]-z['E']),abs(x['D'][0,k]-z['D'])])
        require(max(diff)<=1e-12,'new material/two tags parity');errs.append(dict(case='new_tag'+str(tag),max_abs_kg=max(diff)))
    # Tiny genuine coupled face and geometry work, independent compared to old scalar.
    tiny=w11.mesh([.002,.001],[[0,1]]); v=np.array([AREA/32,AREA/32]); s=np.array([[4.,0.],[0.,0.]])
    p=np.zeros((2,2)); m=np.array([[.05,0.],[0.,.03]]); r=np.zeros_like(m); ref=tiny['b'].copy(); B=np.sum(s,axis=1); bbase=ref-B/(BULK*AREA)
    f=w11.flux_step(tiny,v,m,r,.25,.4,1e-6); tau=stress(tiny,v,f['q'])
    so=w11.source_step(tiny,f['V'],f['M'],r,np.zeros(2),np.zeros(2),np.zeros((2,2)))
    xx=exchange(s,p,so['M'],so['V'],tau,.25); z=geom(ref,bbase,B,xx['S'],xx['P'])
    deltaE=w11.energy(z['b'],tiny['a'],so['V'])-so['E1']
    pred=total(so['V']*(z['b']-ref))
    require(rel(deltaE-pred,abs(deltaE)+abs(pred)+abs(so['E1']))<=HARD,'tiny morph energy')
    # Closed/static no stress, dry mobile invariants.
    static=exchange(np.array([[4.,0.]]),np.zeros((1,2)),np.array([[.2,.1]]),np.array([AREA/32]),np.array([0.]),.25)
    require(np.all(static['E']==0.) and np.all(static['D']>0.),'static settling only')
    dry=exchange(np.array([[4.,0.]]),np.zeros((1,2)),np.zeros((1,2)),np.zeros(1),np.array([1.]),.25)
    require(np.all(dry['E']==0.) and np.all(dry['D']==0.) and dry['S'][0,0]==4.,'dry identity')
    def reject(fn):
        try:fn()
        except ValueError:return True
        return False
    zero=np.zeros((1,2));vv=np.array([AREA/32]); tt=np.array([.1]); ss=np.array([[4.,0.]])
    bad=[reject(lambda:exchange(np.array([[4.,1.]]),zero,zero,vv,tt,.25)),
         reject(lambda:exchange(ss,np.zeros((1,1)),zero,vv,tt,.25)),reject(lambda:exchange(ss,zero,zero,vv,np.array([float('nan')]),.25)),
         reject(lambda:exchange(ss,zero,np.array([[-1.,0.]]),vv,tt,.25)),reject(lambda:exchange(ss,zero,np.array([[1.,0.]]),np.zeros(1),tt,.25)),
         reject(lambda:exchange(ss,zero,np.array([[1000.,1000.]]),vv,tt,.25)),reject(lambda:exchange(ss,zero,zero,vv,tt,-.25)),
         reject(lambda:exchange(ss,zero,zero,vv,tt,.25,phi=1.)),reject(lambda:geom(br,ib+1.,B0,S,P))]
    require(all(bad),'W13 negative tests')
    return dict(status='PASS',prior_case_parity=errs,invalid_rejections=len(bad),bed_sha=dig(br),inert_sha=dig(ib),bound_m=float(bm),analytic_CFL=bounds,
                tiny_tau=tau.tolist(),tiny_E_kg=xx['E'].tolist(),tiny_D_kg=xx['D'].tolist(),tiny_morph_E_actual=deltaE,tiny_morph_E_pred=pred)
NAMES=('t','tn','dt','maxFr','maxCFL','maxOutFrac','flux_water_res','flux_tracer_res','flux_E_identity','flux_E_bound','rain_water_res','rain_tracer_res','rain_E_res',
       'exchange_res','bed_res','pore_bulk_res','morph_E_res','cum_water_res','cum_solid_res','cum_water_E_res','max_tau','max_dilute','max_eta','min_V','min_S','min_P','min_M',
       'gross_E_A','gross_E_B','gross_D_A','gross_D_B','cum_E_A','cum_E_B','cum_D_A','cum_D_B','out_water','out_A','out_B','cum_out_water','cum_out_A','cum_out_B','rain','cum_rain',
       'morph_E_delta','morph_E_pred','cum_positive_b','max_abs_b_delta','grain_volume','pore_volume','bulk_volume','flux_diss','flux_quad','source_E_pred')
def run(w11,tag,dt,theta,delta):
    g,bref,inert,B0,V,S,P,M=setup(w11); n=g['n']; V0=V.copy(); S0=S.copy(); P0=P.copy(); M0=M.copy()
    ne=len(g['edges']); R=np.zeros_like(M); cq=np.zeros(ne); ctq=np.zeros((ne,2)); CE=np.zeros_like(S); CD=np.zeros_like(S)
    rin=0.; rout=0.; tout=np.zeros(2); pos_b=0.; Ecum=0.; W0=total(V); E0=w11.energy(g['b'],g['a'],V)
    logs=[];snap_t=[];sv=[];ss=[];sp=[];sm=[];sb=[];sq=[];stq=[];se=[];sd=[];sbud=[];sg=[];spp=[];sbulk=[]
    def snapshot(t):
        z=geom(bref,inert,B0,S,P)
        snap_t.append(t); sv.append(V.copy());ss.append(S.copy());sp.append(P.copy());sm.append(M.copy());sb.append(g['b'].copy());sq.append(cq.copy());stq.append(ctq.copy());se.append(CE.copy());sd.append(CD.copy());sbud.append(np.r_[rin,rout,tout,pos_b]);sg.append(z['grain']);spp.append(z['pore']);sbulk.append(z['bulk'])
    def write(filename,**extra):
        rawsave(filename,b_ref=bref,b_inert=inert,B0=B0,edges=g['edges'],xy=g['xy'],a=g['a'],V0=V0,S0=S0,P0=P0,M0=M0,
                snap_t=np.array(snap_t),V=np.array(sv),S=np.array(ss),P=np.array(sp),M=np.array(sm),b=np.array(sb),cum_face_water=np.array(sq),cum_face_tracer=np.array(stq),
                cum_cell_E=np.array(se),cum_cell_D=np.array(sd),snap_budget=np.array(sbud),grain_m3=np.array(sg),pore_m3=np.array(spp),bulk_m3=np.array(sbulk),
                step_metrics=np.array(logs).reshape((-1,len(NAMES))),metric_names=np.array(NAMES),last_V=V,last_S=S,last_P=P,last_M=M,last_b=g['b'],last_face_water=cq,last_face_tracer=ctq,last_E=CE,last_D=CD,
                tag=np.array(tag),delta=np.array(delta),dt=np.array(dt),theta=np.array(theta),**extra)
    snapshot(0.); nstep=int(128/dt)
    try:
        for k in range(nstep):
            t=k*dt;tn=(k+1)*dt;require(tn-t==dt,'fixed time')
            bold=g['b']; pre_dilute=dilute(M,V)
            f=w11.flux_step(g,V,M,R,dt,theta,delta)
            tau=stress(g,V,f['q'])
            win=np.zeros(n)
            dur=max(0.,min(32.,tn)-max(0.,t))
            for i in SRC:win[i]=AREA/32768*dur
            src=w11.source_step(g,f['V'],f['M'],R,win,np.zeros(n),np.zeros_like(M))
            require(np.all(src['R']==0.) and np.all(src['tracer_in']==0.) and np.all(src['dry_transfer']==0.) and src['water_out']==0.,'no solid source/dry')
            V=src['V']; dVbits=dig(V)
            ex=exchange(S,P,src['M'],V,tau,dt)
            S,P,M=ex['S'],ex['P'],ex['M']; CE+=ex['E']; CD+=ex['D']
            z=geom(bref,inert,B0,S,P); db=z['b']-bold; pos_b+=total(np.maximum(db,0.))
            mE=w11.energy(z['b'],g['a'],V)-src['E1']; mP=total(V*db)
            mer=rel(mE-mP,abs(mE)+abs(mP)+abs(src['E1']))
            require(mer<=HARD and dig(V)==dVbits,'morph V preservation/E')
            g['b']=z['b']
            require(pos_b<=BOUND+1e-12 and vmax(g['b']+V/AREA)<.055 and vmax(np.abs(g['b']-bref))<=BOUND+1e-12,'finite morph/eta bound')
            cq+=f['q'];ctq+=f['tq'];rin+=src['water_in'];rout+=f['water_out'];tout+=f['tracer_out']
            Eacc=sum2(CE);Dacc=sum2(CD);mass=sum2(S+P+M)
            wr=rel(total(V)-W0-rin+rout,W0+rin+rout)
            sr=max(rel(x,4.) for x in mass+tout-4.)
            ge=max(vmax(np.abs(S-S0+CE)),vmax(np.abs(P-CD)))
            require(np.all(Eacc<=4.+1e-12) and np.all(Dacc<=Eacc+1e-12) and np.all(S<=S0) and ge<=1e-10 and max(wr,sr)<=HARD,'finite/tag cumulative ledger')
            require(abs(cq[-1]-rout)<=1e-12 and vmax(np.abs(ctq[-1]-tout))<=1e-12,'actual export faces')
            Ecum+=-f['diss']+f['quad']+src['Epred']+mP
            Enew=w11.energy(g['b'],g['a'],V)
            er=rel(Enew-E0-Ecum,abs(E0)+abs(Ecum))
            require(er<=HARD,'cumulative water E (morph separated)')
            logs.append([t,tn,dt,f['maxFr'],f['maxCFL'],f['maxOut'],f['water_res'],f['tracer_res'],f['energy_res'],f['energy_bound'],src['water_res'],src['tracer_res'],src['energy_res'],
                         ex['res'],z['bed_res'],z['volume_res'],mer,wr,sr,er,vmax(tau),max(pre_dilute,ex['max_dilute']),vmax(g['b']+V/AREA),vmin(V),vmin(S),vmin(P),vmin(M),
                         *sum2(ex['E']),*sum2(ex['D']),*Eacc,*Dacc,f['water_out'],*f['tracer_out'],rout,*tout,src['water_in'],rin,mE,mP,pos_b,vmax(np.abs(g['b']-bref)),total(z['grain']),total(z['pore']),total(z['bulk']),f['diss'],f['quad'],src['Epred']])
            if tn in TIMES:snapshot(tn)
            if k%128==0:budget()
        require(snap_t==list(TIMES) and len(logs)==nstep and rin==2*AREA/1024,'exact events')
    except Exception as e:
        write('partial-'+tag+'.npz',error=np.array(str(e)));raise
    fname=tag+'.npz';write(fname)
    return dict(file=fname,sha256=sha(BASE/fname),step_count=nstep,b_ref_sha=dig(bref))
def read_metrics(row):
    with np.load(BASE/row['file'],allow_pickle=False) as x:
        require(dig(x['b_ref'])==row['b_ref_sha'] and np.array_equal(x['b'][0],x['b_ref']) and list(x['snap_t'])==list(TIMES),'raw bed/time')
        h=x['V']/AREA; b=x['b']; S=x['S'];P=x['P'];M=x['M'];logs=x['step_metrics'];E=sum2(x['cum_cell_E'][-1]);D=sum2(x['cum_cell_D'][-1]); out=x['cum_face_tracer'][-1,-1];th=max(1e-12,4e-9)
        hm=vmax(np.abs(h.reshape(6,17,17)-h.reshape(6,17,17)[:,:,::-1]));bm=vmax(np.abs(b.reshape(6,17,17)-b.reshape(6,17,17)[:,:,::-1]))
        sm=max(vmax(np.abs(a.reshape(6,17,17,2)-a.reshape(6,17,17,2)[:,:,::-1,::-1]))/4 for a in (S,P,M))
        mirror=hm<=1e-12 and bm<=1e-12 and sm<=1e-12
        return dict(mirror_h=hm,mirror_b=bm,mirror_tag_normalized=sm,mirror_pass=mirror,observable_exchange_pass=bool(np.all(E>th)&np.all(D>th)),
                    E_gross_kg=E.tolist(),D_gross_kg=D.tolist(),S_final_kg=sum2(S[-1]).tolist(),P_final_kg=sum2(P[-1]).tolist(),M_final_kg=sum2(M[-1]).tolist(),tag_export_kg=out.tolist(),
                    water_export_m3=float(x['cum_face_water'][-1,-1]),max_erosion_m=float(np.min(b[-1]-x['b_ref'])),max_deposition_m=float(np.max(b[-1]-x['b_ref'])),
                    cumulative_positive_b_m=float(x['snap_budget'][-1,-1]),maxima={k:float(np.max(logs[:,NAMES.index(k)])) for k in NAMES[3:23]},
                    pore_final_m3=total(x['pore_m3'][-1]),grain_final_m3=total(x['grain_m3'][-1]),bulk_final_m3=total(x['bulk_m3'][-1]),
                    final_V_m3=total(x['V'][-1]),depleted_native_cells=int(np.count_nonzero(np.any(x['S0']>0.,axis=1)&np.all(S[-1]==0.,axis=1))))
def comparison(a,b):
    with np.load(BASE/a['file'],allow_pickle=False) as x,np.load(BASE/b['file'],allow_pickle=False) as y:
        require(np.array_equal(x['snap_t'],y['snap_t']),'same snapshots')
        h=vmax(np.abs(x['V']-y['V']))/AREA
        # Combined S/P/M L1 (not net cancellation) per tag across cells at each snapshot.
        st=np.sum(np.abs(x['S']-y['S'])+np.abs(x['P']-y['P'])+np.abs(x['M']-y['M']),axis=1)
        sd=np.max(st,axis=0)/4.
        bd=np.abs(x['b']-y['b'])
        bed_norm=vmax(np.sum(bd,axis=1))*BULK*AREA/8.
        return dict(h_sup_m=h,tag_L1_normalized=sd.tolist(),bed_L1_solid_normalized=bed_norm,bed_sup_m=vmax(bd))
def main():
    check_old(); w11=load(W11D/'probe.py','w11_locked');w12=load(W12D/'probe.py','w12_locked')
    pf=preflight(w11,w12);save('preflight.json',pf);print('PREFLIGHT PASS',flush=True);budget()
    rec={}
    for tag,dt,theta,delta in CONFIGS:
        rec[tag]=run(w11,tag,dt,theta,delta); print('RAW',tag,rec[tag]['sha256'],flush=True);budget()
    save('RAW-RECEIPT.json',dict(arms=rec,elapsed_s=time.monotonic()-START))
    results={tag:read_metrics(row) for tag,row in rec.items()}
    cm=comparison(rec['coarse'],rec['mid']); mf=comparison(rec['mid'],rec['fine']); de=comparison(rec['fine'],rec['delta_half'])
    wc=mf['h_sup_m']<=.75*cm['h_sup_m']+1e-12 and mf['h_sup_m']<=.0005
    wd=de['h_sup_m']<=.0001
    tc=[y<=.75*x+1e-12 and y<=.005 for x,y in zip(cm['tag_L1_normalized'],mf['tag_L1_normalized'])]
    td=[v<=.005 for v in de['tag_L1_normalized']]
    bc=mf['bed_L1_solid_normalized']<=.75*cm['bed_L1_solid_normalized']+1e-12 and mf['bed_L1_solid_normalized']<=.005
    bd=de['bed_L1_solid_normalized']<=.005
    ok=wc and wd and all(tc) and all(td) and bc and bd and all(x['mirror_pass'] and x['observable_exchange_pass'] for x in results.values())
    data=dict(status='LIMITED_DILUTE_COUPLED_UNIT_PASS' if ok else 'HOLD',hard_water_solid_geometry_pass=True,water_convergence_pass=wc,water_delta_pass=wd,tag_convergence_pass=tc,tag_delta_pass=td,bed_convergence_pass=bc,bed_delta_pass=bd,
              coarse_mid=cm,mid_fine=mf,fine_delta_half=de,arms=results,raw_receipt_sha=sha(BASE/'RAW-RECEIPT.json'),elapsed_s=time.monotonic()-START)
    check_old(); budget();save('evidence.json',data); print(json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':
    try:main()
    except Exception as e:
        try:save('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-START))
        except Exception:pass
        raise
