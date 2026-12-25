import hashlib, json, math, pathlib, struct, time
from decimal import Decimal, localcontext
BASE=pathlib.Path(__file__).resolve().parent
W11=BASE.parent/'terramesh-w11-passive-tracer-private-20261225'
W11SRC='36802f7d22fb15086e6a7d749c16e8eb5ec2349a3b80e5ee6bdf129ab52d7a01'
W11DATA='c9c6a0e4a4dd00e2090c427ec0cf6b79e953b4c76e01bc8a9c069f52705b122d'
RHO=2650.; PHI=.4; AREA=1.; KE=.25; TAUC=.125; HARD=1e-10; REF=1e-12
START=time.monotonic()
def require(c,msg):
    if not c: raise ValueError(msg)
def finite(x): return all(math.isfinite(v) for v in x)
def rel(x,scale): return abs(x)/max(1.,abs(scale))
def budget(): require(time.monotonic()-START<=5.,'budget')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,v):
    with (BASE/name).open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')
def d(x):return Decimal.from_float(x) if isinstance(x,float) else Decimal(x)
def valid(S,P,M,V,A,rho,phi):
    require(finite((S,P,M,V,A,rho,phi)) and min(S,P,M,V)>=0. and A>0. and rho>0. and 0<=phi<1.,'invalid state/geometry')
    if V==0.: require(M==0.,'invalid dry mobile')
    else: require(M/(rho*V)<=.01,'outside dilute applicability')
def geom(S,P,A=AREA,rho=RHO,phi=PHI):
    require(finite((S,P,A,rho,phi)) and S>=0. and P>=0. and A>0. and rho>0. and 0<=phi<1.,'invalid geometry')
    B=S+P; grain=B/rho; pore=phi*B/(rho*(1-phi)); bulk=B/(rho*(1-phi))
    require(finite((B,grain,pore,bulk)) and rel(bulk-grain-pore,bulk)<=HARD,'pore bulk identity')
    return dict(B=B,grain_m3=grain,pore_m3=pore,bulk_m3=bulk,z_m=bulk/A)
def factors(x):
    require(math.isfinite(x) and x>=0.,'invalid settling exponent')
    if x==0.:return 1.,0.,1.,0.
    p=-math.expm1(-x)
    if x<1e-4:
        # stable 1 - phi1(x) = x/2-x^2/6+x^3/24-x^4/120+x^5/720
        one=x*(.5+x*(-1/6+x*(1/24+x*(-1/120+x/720))))
        phi=1.-one
    else:
        phi=p/x; one=1.-phi
    decay=math.exp(-x)
    require(finite((decay,p,phi,one)) and all(0.<=v<=1. for v in (decay,p,phi,one)),'settling factor')
    return decay,p,phi,one
def state(S,P,M,V):return dict(S=S,P=P,M=M,V=V)
def exchange(q,tau,ws,dt,A=AREA,rho=RHO,phi=PHI,ke=KE,tauc=TAUC):
    S,P,M,V=(q[k] for k in ('S','P','M','V'))
    valid(S,P,M,V,A,rho,phi)
    require(finite((tau,ws,dt,ke,tauc)) and min(tau,ws,ke,tauc)>=0. and dt>0.,'invalid exchange coefficients')
    Epot=A*ke*max(tau-tauc,0.)
    require(math.isfinite(Epot),'erosion potential')
    lam=0. if V==0. else ws/(V/A)
    require(math.isfinite(lam) and lam>=0.,'lambda finite')
    if V==0. or S==0. or Epot==0.:
        te=0.; E=0.; dep_time=None; S1=S
    else:
        dep_time=S/Epot
        require(math.isfinite(dep_time) and dep_time>=0.,'depletion time finite')
        if dt>=dep_time: te=dep_time; E=S; S1=0.
        else: te=dt; E=Epot*te; S1=S-E
    rest=dt-te
    require(0.<=te<=dt and rest>=0. and 0.<=E<=S and S1>=0.,'finite supply event')
    ea,pa,fa,ga=factors(lam*te); er,pr,fr,gr=factors(lam*rest)
    Me=M*ea+E*fa
    Da=M*pa+E*ga; Dr=Me*pr; D=math.fsum((Da,Dr))
    M1=Me*er; P1=P+D; q1=state(S1,P1,M1,V)
    valid(S1,P1,M1,V,A,rho,phi)
    if V>0.: require(Me/(rho*V)<=.01,'active endpoint dilute volume fraction')
    require(finite((Me,Da,Dr,D,E)) and min(Me,Da,Dr,D,E)>=0.,'nonnegative exchange')
    z0=geom(S,P,A,rho,phi); z1=geom(S1,P1,A,rho,phi); B0=z0['B']; B1=z1['B']
    # Evaluate direct exchange and independently predicted changes.
    solid0=math.fsum((S,P,M)); solid1=math.fsum((S1,P1,M1))
    mass=rel(solid1-solid0,solid0)
    sres=rel(S1-S+E,S+E); pres=rel(P1-P-D,P+D)
    mres=rel(M1-M-E+D,M+E+D); bres=rel(B1-B0+E-D,B0+E+D)
    zres=rel(z1['z_m']-z0['z_m']-(D-E)/(rho*(1-phi)*A),abs(z0['z_m'])+abs(z1['z_m']))
    pores=rel(z1['pore_m3']-z0['pore_m3']-phi*(D-E)/(rho*(1-phi)),z0['pore_m3']+z1['pore_m3'])
    grains=rel(z1['grain_m3']-z0['grain_m3']-(D-E)/rho,z0['grain_m3']+z1['grain_m3'])
    resid=dict(total_solid=mass,erodible=sres,fixed_deposit=pres,suspended=mres,bulk_solid=bres,z=zres,pore=pores,grain=grains)
    require(max(resid.values())<=HARD and struct.pack('<d',q1['V'])==struct.pack('<d',V),'mass/pore/water ledger')
    require(S1<=S and P1>=P and (S>0. or E==0.) and (V>0. or (E==0. and D==0.)),'no reentrainment/dry')
    return dict(q0=q,q1=q1,tau=tau,ws=ws,dt=dt,A=A,rho=rho,phi=phi,Epot=Epot,lambda_per_s=lam,te=te,depletion_time_s=dep_time,
                exhausted_before_or_at_end=(S1==0.),E=E,D=D,D_active=Da,D_rest=Dr,intermediate_M=Me,z0=z0,z1=z1,residual=resid)
def drying(q,water_out,water_in=0.,A=AREA,rho=RHO,phi=PHI):
    S,P,M,V=(q[k] for k in ('S','P','M','V'))
    valid(S,P,M,V,A,rho,phi)
    require(finite((water_out,water_in)) and min(water_out,water_in)>=0. and water_out<=V+water_in,'explicit water-only event overdraft')
    v=V+water_in-water_out
    D=M if v==0. else 0.
    q1=state(S,P+D,M-D,v)
    valid(S,q1['P'],q1['M'],v,A,rho,phi)
    z0=geom(S,P,A,rho,phi); z1=geom(S,q1['P'],A,rho,phi)
    residual={
        'water':rel(v-V-water_in+water_out,V+water_in+water_out),
        'solid':rel(math.fsum((S,q1['P'],q1['M']))-math.fsum((S,P,M)),S+P+M),
        'z':rel(z1['z_m']-z0['z_m']-D/(rho*(1-phi)*A),z0['z_m']+z1['z_m'])}
    require(max(residual.values())<=HARD and S==q1['S'],'drying ledgers')
    return dict(q0=q,q1=q1,water_out=water_out,water_in=water_in,D_dry=D,z0=z0,z1=z1,residual=residual)
CASES=[
    ('settle',state(.5,.25,1.,.125),.125,.01,10.),
    ('finite_no_settle',state(.125,.25,.25,.125),1.125,0.,2.),
    ('simultaneous_finite',state(.2,.2,.3,.125),2.125,.01,3.),
    ('nondeplete',state(1.,.25,.3,.125),.625,.01,2.),
    ('exhausted',state(0.,.2,.5,.125),2.125,.01,3.),
    ('equilibrium',state(1.,.25,.5,.125),.375,1/64,2.),
    ('dry',state(.2,.1,0.,0.),2.125,.01,2.),
    ('stiff_settle',state(.001,.1,1e-6,1e-6),.125,.01,1.),
    ('tiny_lambda',state(.8,.1,.2,.125),.625,1e-12,2.),
]
def oracle(q,tau,ws,dt):
    with localcontext() as ctx:
        ctx.prec=60
        S,P,M,V=(d(q[k]) for k in ('S','P','M','V'))
        A=d(AREA); rho=d(RHO); phi=d(PHI); e0=A*d(KE)*max(d(tau)-d(TAUC),d(0)); interval=d(dt)
        if V==0:
            E=D=d(0); s1=S; p1=P; m1=M; te=d(0); lam=d(0)
        else:
            lam=d(ws)/(V/A); te=min(interval,S/e0) if e0>0 else d(0); E=min(S,e0*interval)
            if lam==0: m1=M+E
            else:
                # independent direct high precision analytic exponential in two intervals, not candidate factors.
                xx=(-lam*te).exp()
                m1=(M*xx+e0*(1-xx)/lam)*(-lam*(interval-te)).exp()
            D=M+E-m1; s1=S-E; p1=P+D
        B=s1+p1
        require(D>=d('-1e-55') and min(s1,p1,m1)>=0,'reference positivity')
        return {k:str(v) for k,v in dict(S=s1,P=p1,M=m1,V=V,E=E,D=D,te=te,lam=lam,z=B/(rho*(1-phi)*A),grain=B/rho,pore=phi*B/(rho*(1-phi))).items()}
def preflight():
    require(sha(W11/'probe.py')==W11SRC and sha(W11/'evidence.json')==W11DATA,'old immutable')
    refs={name:oracle(q,t,w,dt) for name,q,t,w,dt in CASES}
    r=refs['finite_no_settle']; require(d(r['E'])==d('.125') and d(r['D'])==0 and d(r['M'])==d('.375') and d(r['te'])==d('.5'),'finite rational')
    r=refs['equilibrium']; require(d(r['M'])==d('.5') and d(r['E'])==d('.125') and d(r['D'])==d('.125'),'equilibrium exact')
    r=refs['simultaneous_finite']; require(d(r['S'])==0 and d(r['E'])==d(.2) and d(r['D'])>0,'simultaneous depletion oracle')
    r=refs['exhausted']; require(d(r['E'])==0 and d(r['P'])>d(.2),'reference no reentrainment')
    require(d(refs['dry']['E'])==0 and d(refs['dry']['D'])==0,'zero water reference')
    def rejected(fn):
        try:fn()
        except ValueError:return True
        return False
    q=CASES[0][1]
    invalid=[
        rejected(lambda:exchange(state(-1.,0.,0.,.125),1.,.01,1.)),
        rejected(lambda:exchange(state(1.,-1.,0.,.125),1.,.01,1.)),
        rejected(lambda:exchange(state(1.,0.,-1.,.125),1.,.01,1.)),
        rejected(lambda:exchange(state(1.,0.,0.,-.125),1.,.01,1.)),
        rejected(lambda:exchange(state(1.,0.,float('nan'),.125),1.,.01,1.)),
        rejected(lambda:exchange(state(1.,0.,1.,0.),1.,.01,1.)),
        rejected(lambda:exchange(state(1.,0.,4.,.125),1.,.01,1.)),
        rejected(lambda:exchange(q,1.,.01,0.)),rejected(lambda:exchange(q,1.,-.01,1.)),
        rejected(lambda:exchange(q,float('inf'),.01,1.)),rejected(lambda:exchange(q,1.,.01,1.,rho=0.)),
        rejected(lambda:exchange(q,1.,.01,1.,phi=1.)),rejected(lambda:exchange(q,1.,.01,1.,phi=-.1)),
        rejected(lambda:exchange(q,1.,.01,1.,A=-1.)),rejected(lambda:exchange(q,1.,.01,1.,ke=-1.)),
        rejected(lambda:drying(q,q['V']+1.))]
    require(all(invalid),'negative preflight')
    return dict(status='PASS',references=refs,invalid_rejections=len(invalid),old_W11_source=W11SRC,old_W11_evidence=W11DATA)
def actual(pre):
    allrows={}; logs={}
    for name,q0,tau,ws,dt in CASES:
        logs[name]={}
        try:
            for nstep in (1,2,4):
                q=q0.copy(); steps=[]
                for _ in range(nstep):
                    row=exchange(q,tau,ws,dt/nstep); steps.append(row); q=row['q1']
                E=math.fsum(r['E'] for r in steps); D=math.fsum(r['D'] for r in steps)
                require(E<=q0['S']+1e-14 and rel(q['S']-q0['S']+E,q0['S']+E)<=HARD and rel(q['P']-q0['P']-D,q0['P']+D)<=HARD and
                        rel(q['M']-q0['M']-E+D,q0['M']+E+D)<=HARD,'cumulative finite supply/gross ledger')
                require(rel(math.fsum((q['S'],q['P'],q['M']))-math.fsum((q0['S'],q0['P'],q0['M'])),q0['S']+q0['P']+q0['M'])<=HARD,'cumulative solid')
                z=geom(q['S'],q['P']); end=dict(q=q,E=E,D=D,z=z)
                logs[name][str(nstep)]=dict(steps=steps,end=end)
            budget()
        except Exception as e:
            save('partial-raw.json',dict(error=str(e),cases=logs)); raise
    try:
        qdry=state(.2,.1,.3,.125)
        dry=drying(qdry,.125); rw=drying(dry['q1'],0.,.125)
        require(dry['q1']['M']==0. and dry['D_dry']==.3 and dry['q1']['V']==0. and rw['q1']['M']==0. and rw['q1']['P']==dry['q1']['P'] and rw['q1']['V']==.125,'explicit drying/rewet')
        settle=logs['settle']['1']['end']; phis={}
        for phi in (.2,.4,.6):
            z0=geom(CASES[0][1]['S'],CASES[0][1]['P'],phi=phi); z1=geom(settle['q']['S'],settle['q']['P'],phi=phi)
            require(z0['B']==logs['settle']['1']['steps'][0]['z0']['B'] and z1['B']==settle['z']['B'],'porosity mass unchanged')
            phis[str(phi)]=dict(initial=z0,final=z1,delta_z_m=z1['z_m']-z0['z_m'])
        require(phis['0.2']['delta_z_m']<phis['0.4']['delta_z_m']<phis['0.6']['delta_z_m'],'porosity geometric effect')
    except Exception as e:
        save('partial-raw.json',dict(error=str(e),cases=logs));raise
    raw=dict(cases=logs,drying=dry,rewet=rw,porosity_conversion_only=phis,elapsed_s=time.monotonic()-START)
    save('raw.json',raw)
    save('RAW-RECEIPT.json',dict(raw_sha=sha(BASE/'raw.json'),case_count=len(logs),steps=sum(len(x['steps']) for a in logs.values() for x in a.values()),receipt_before_comparison=True))
    for name,rows in logs.items():
        r=pre['references'][name]; values={}
        for nstep,row in rows.items():
            end=row['end']
            fields=dict(**end['q'],E=end['E'],D=end['D'],z=end['z']['z_m'],grain=end['z']['grain_m3'],pore=end['z']['pore_m3'])
            with localcontext() as ctx:
                ctx.prec=60
                errors={k:float(abs(d(v)-d(r[k]))) for k,v in fields.items()}
            values[nstep]=dict(max_reference_abs=max(errors.values()),errors=errors,end=end)
        v0=values['1']['end']; diffs={}
        for step in ('2','4'):
            vv=values[step]['end']
            diffs[step]=max(abs(vv['q'][k]-v0['q'][k]) for k in ('S','P','M','V'))
            diffs[step]=max(diffs[step],abs(vv['E']-v0['E']),abs(vv['D']-v0['D']))
        allrows[name]=dict(values=values,semigroup_abs_kg=diffs,pass_all=all(v['max_reference_abs']<=REF for v in values.values()) and all(v<=REF for v in diffs.values()))
    return dict(status='LIMITED_FINITE_EXCHANGE_UNIT_PASS' if all(x['pass_all'] for x in allrows.values()) else 'HOLD',all_exchange_ledgers_pass=True,
                raw_receipt_sha=sha(BASE/'RAW-RECEIPT.json'),rows=allrows,porosity_conversion_only=phis,dry_mass_kg=dry['D_dry'],dry_water_out_m3=dry['water_out'],
                rewet_water_in_m3=rw['water_in'],elapsed_s=time.monotonic()-START)
def main():
    p=preflight();save('preflight.json',p);print('PREFLIGHT PASS',flush=True);budget()
    result=actual(p);budget();require(sha(W11/'probe.py')==W11SRC and sha(W11/'evidence.json')==W11DATA,'old immutable after')
    save('evidence.json',result)
    print(json.dumps(dict(status=result['status'],rows={k:dict(pass_all=v['pass_all'],refs={i:x['max_reference_abs'] for i,x in v['values'].items()},semigroup=v['semigroup_abs_kg'],full=v['values']['1']['end']) for k,v in result['rows'].items()},porosity=result['porosity_conversion_only'],elapsed_s=result['elapsed_s']),allow_nan=False),flush=True)
if __name__=='__main__':
    try:main()
    except Exception as e:
        try:save('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-START))
        except Exception:pass
        raise
