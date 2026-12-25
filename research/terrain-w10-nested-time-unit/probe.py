import hashlib, importlib.util, json, math, pathlib, sys, time
from decimal import Decimal, localcontext
from fractions import Fraction
BASE=pathlib.Path(__file__).resolve().parent
OLD=BASE.parent/'terramesh-w10-finite-water-unit-private-20261225'
SRC_SHA='5e73d762386f96ce1d7d58da2c33cc9adb8582eb4dac13c2a2f2f26dc84835dd'
DATA_SHA='eedd7d36190b9067250a9eb7c6551e5a849dbe1a0cafb46f6d015d6bcc503047'
S= time.monotonic()
CONFIGS=(('coarse',10,.4,1e-6),('mid',20,.2,1e-6),('fine',40,.1,1e-6),('delta_half',40,.1,5e-7))
TIMES=(0.,2.,5.,10.)
def require(c,msg):
    if not c: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,value):
    with (BASE/name).open('x') as f: json.dump(value,f,separators=(',',':'),allow_nan=False); f.write('\n')
def budget(): require(time.monotonic()-S<=60.,'budget')
def d(x): return Decimal.from_float(x) if isinstance(x,float) else Decimal(x)
def reference(V0,a,dx,n,delta):
    # Independent numerical scalar reference; no new dependencies or calls to old implementation.
    with localcontext() as ctx:
        ctx.prec=60
        A=d(a); D=d(dx); N=d(n); dd=d(delta); VV=[d(v) for v in V0]
        H=(VV[0]+VV[1])/(2*A); x0=abs(VV[0]-VV[1])/A
        require(H==d('.0625') and x0==d('.01'),'old exact mean/difference')
        exponent=d(5)/d(3)
        def integrand(y):
            x=x0*(-y).exp()
            h=H+x/2
            s=x/D
            return A*N*((s*s+dd*dd).sqrt().sqrt())/(2*(h**exponent))
        def integral(y,number):
            dy=y/d(number)
            # Simpson quadrature, direct independent evaluation.
            total=integrand(d(0))+integrand(y)
            total+=sum((4 if i%2 else 2)*integrand(d(i)*dy) for i in range(1,number))
            return dy*total/3
        out={}
        for number in (64,128):
            end=integral(d(8),number)
            require(end>d(10),'reference bracket T(8)')
            rows=[dict(t=0.,y='0',h=[str(H+x0/2),str(H-x0/2)],time_residual='0')]
            for t in (2,5,10):
                low=d(0); high=d(8)
                for _ in range(80):
                    m=(low+high)/2
                    if integral(m,number)>d(t): high=m
                    else: low=m
                y=(low+high)/2
                x=x0*(-y).exp()
                r=abs(integral(y,number)-d(t))
                require(r<=d('1e-18'),'scalar reference time root')
                rows.append(dict(t=float(t),y=str(y),h=[str(H+x/2),str(H-x/2)],time_residual=str(r)))
                budget()
            out[str(number)]=rows
        numerical=max(abs(d(u)-d(v)) for s,t in zip(out['64'],out['128']) for u,v in zip(s['h'],t['h']))
        require(numerical<=d('1e-12'),'independent reference quadrature convergence')
        return dict(delta_float=delta,delta_decimal=str(dd),H=str(H),x0=str(x0),
                    quadrature=out,h_quadrature_sup_m=str(numerical),reference_128=out['128'])
def load_old():
    require(sha(OLD/'probe.py')==SRC_SHA and sha(OLD/'evidence.json')==DATA_SHA,'old immutable hashes')
    source=importlib.util.spec_from_file_location('w10_locked',OLD/'probe.py')
    mod=importlib.util.module_from_spec(source); source.loader.exec_module(mod)
    hold=json.loads((OLD/'evidence.json').read_bytes())
    require(hold['status']=='HOLD' and not hold['numerical_convergence_all_pass'],'old HOLD changed')
    exact={}
    for sign,key in [(1,'mirror_0.01'),(-1,'mirror_-0.01')]:
        x=hold['result'][key]['coarse']
        require(x['b']==[0.,0.] and x['events']==[] and x['area']==[976.5625]*2 and x['edges']==[[0,1,31.25,31.25]],'old fixture exact')
        require(x['initial_V']==([65.91796875,56.15234375] if sign==1 else [56.15234375,65.91796875]),'old V bits')
        exact[sign]=x
    require(mod.DX==31.25 and mod.L==31.25 and mod.A==976.5625 and mod.N==.05 and mod.G==9.81 and mod.DELTA==1e-6 and mod.THETA==(.4,.2,.1) and mod.HARD==1e-10,'old physical constants')
    return mod,exact
def preflight(mod,exact):
    a=Fraction(15625,16); x0=Fraction(1,100); H=Fraction(1,16)
    require(Fraction(7,100)**2<Fraction(18,100)**3 and Fraction(7,100)*Fraction(18,100)==Fraction(126,10000),'analytic h power bound')
    require(Fraction(7,10000)**2<Fraction(1,2000000),'analytic sqrt(delta/2) bound')
    require(Fraction.from_float(mod.N)>=Fraction(1,20) and Fraction.from_float(mod.DELTA/2)>Fraction(7,10000)**2,'actual binary n/delta bound')
    Cmax=Fraction(126,10000)/(Fraction(1,20)*Fraction(7,10000))
    require(Cmax==360 and a==Fraction.from_float(mod.A),'C/A exact rational')
    fr2=(x0/Fraction.from_float(mod.DX))/(Fraction(1,20)**2*Fraction.from_float(mod.G))
    require(fr2<Fraction(115,1000)**2,'analytic Fr bound')
    require(2*Cmax*10/a<8,'reference y bound')
    rows=[]
    for tag,steps,theta,delta in CONFIGS:
        dt=Fraction(10,steps); cfl=dt*Cmax/a; o=dt*Cmax*x0/(a*H)
        require(cfl<Fraction.from_float(theta) and o<Fraction.from_float(theta) and 1-2*cfl>0,'analytic CFL/donor bound')
        require(all(Fraction.from_float(t)/dt==int(Fraction.from_float(t)/dt) for t in TIMES),'nested outputs aligned')
        rows.append(dict(tag=tag,steps=steps,dt_s=float(dt),CFL_upper=float(cfl),outgoing_fraction_upper=float(o),x_multiplier_lower=float(1-2*cfl)))
    refs={str(delta):reference(exact[1]['initial_V'],mod.A,mod.DX,mod.N,delta) for delta in (mod.DELTA,mod.DELTA/2)}
    return dict(status='PASS',old_source_sha256=SRC_SHA,old_evidence_sha256=DATA_SHA,old_status='HOLD',C_upper_m2_s=float(Cmax),Fr_upper=math.sqrt(float(fr2)),
                prior_bounds=rows,refs=refs,elapsed_s=time.monotonic()-S)
def actual(mod,old,tag,steps,theta,delta):
    b=tuple(old['b']); a=tuple(old['area']); edges=tuple(tuple(v) for v in old['edges']); V0=list(old['initial_V']); V=V0.copy()
    mod.geometry(b,a,edges); Ghash=mod.sha_values(b); require(Ghash==old['bed_sha256'],'old bed exact')
    dt=10/steps; mass0=math.fsum(V0); E0=mod.energy(b,a,V0)
    out=[]; snapshots=[dict(t=0.,V=V.copy(),h=mod.water(b,a,V)[0])]
    changes=[]; xlast=abs(snapshots[0]['h'][0]-snapshots[0]['h'][1]); sign=1 if V[0]>V[1] else -1
    for k in range(steps):
        t=k*dt; tn=(k+1)*dt
        require(tn-t==dt,'fixed dyadic step no truncation')
        f=mod.flux_step(b,a,edges,V,dt,theta,delta)
        s=mod.source_step(b,a,f['V'],t,tn,())
        require(s['V']==f['V'] and all(x==0. for seq in (s['rain'],s['inflow'],s['outflow']) for x in seq),'no source')
        V=s['V']; h=mod.water(b,a,V)[0]; x=sign*(h[0]-h[1])
        require(x>0. and x<=xlast+1e-15,'sign/monotone two cell'); xlast=x
        changes.append(-f['dissipation_linear']+f['energy_quadratic'])
        mass_res=mod.rel(math.fsum(V)-mass0,mass0)
        energy_res=mod.rel(s['E_after']-E0-math.fsum(changes),abs(E0)+abs(math.fsum(changes)))
        require(mass_res<=mod.HARD and energy_res<=mod.HARD and mod.sha_values(b)==Ghash,'cumulative hard/bed')
        out.append(dict(t=t,tn=tn,dt=dt,flux=f,source=s,h=h,cumulative_mass_residual=mass_res,cumulative_energy_residual=energy_res))
        if tn in TIMES: snapshots.append(dict(t=tn,V=V.copy(),h=h))
        budget()
    require([r['t'] for r in snapshots]==list(TIMES) and len(out)==steps,'fixed nested schedule')
    return dict(tag=tag,steps=out,snaps=snapshots,dt=dt,step_count=steps,theta=theta,delta=delta,bed_sha256=Ghash,initial_V=V0)
def snapshots_diff(x,y):
    require([s['t'] for s in x['snaps']]==[s['t'] for s in y['snaps']],'same output')
    return max(abs(a-b) for s,t in zip(x['snaps'],y['snaps']) for a,b in zip(s['h'],t['h']))
def ref_error(row,ref,sign):
    with localcontext() as ctx:
        ctx.prec=60
        require([s['t'] for s in row['snaps']]==[s['t'] for s in ref],'same reference output')
        errors=[]
        for s,r in zip(row['snaps'],ref):
            rh=r['h'] if sign==1 else r['h'][::-1]
            errors.append(max(abs(d(x)-d(y)) for x,y in zip(s['h'],rh)))
        return float(max(errors)),[float(x) for x in errors]
def main():
    mod,old=load_old()
    pf=preflight(mod,old); save('preflight.json',pf)
    print('PREFLIGHT PASS',pf['elapsed_s'],flush=True); budget()
    result={}
    for sign in (1,-1):
        result[str(sign)]={tag:actual(mod,old[sign],tag,steps,theta,delta) for tag,steps,theta,delta in CONFIGS}
    scoring={}
    for sign in (1,-1):
        r=result[str(sign)]
        coarse_mid=snapshots_diff(r['coarse'],r['mid']); mid_fine=snapshots_diff(r['mid'],r['fine']); delta_s=snapshots_diff(r['fine'],r['delta_half'])
        errors={}; each={}
        for tag,steps,theta,delta in CONFIGS:
            errors[tag],each[tag]=ref_error(r[tag],pf['refs'][str(delta)]['reference_128'],sign)
        p1=math.log2(errors['coarse']/errors['mid']) if errors['mid']>0 and errors['coarse']>0 else None
        p2=math.log2(errors['mid']/errors['fine']) if errors['fine']>0 and errors['mid']>0 else None
        ref_gate=errors['mid']<=.75*errors['coarse']+1e-12 and errors['fine']<=.75*errors['mid']+1e-12 and errors['fine']<=.0005
        scoring[str(sign)]=dict(D_coarse_mid=coarse_mid,D_mid_fine=mid_fine,delta_half_diff=delta_s,
                               old_snapshot_gate=mid_fine<=.75*coarse_mid+1e-12 and mid_fine<=.0005,
                               old_delta_gate=delta_s<=.0001,ref_error_sup=errors,ref_error_snapshots=each,ref_orders=[p1,p2],independent_ref_gate=ref_gate)
    for tag,steps,theta,delta in CONFIGS:
        a=result['1'][tag]; b=result['-1'][tag]
        require(a['step_count']==b['step_count'] and all(s['h']==t['h'][::-1] for s,t in zip(a['snaps'],b['snaps'])),'exact mirror')
    with localcontext() as ctx:
        ctx.prec=60
        rr=pf['refs']['1e-06']['reference_128']; rs=pf['refs']['5e-07']['reference_128']
        delta_ref=float(max(abs(d(x)-d(y)) for p,q in zip(rr,rs) for x,y in zip(p['h'],q['h'])))
    ok=all(v['old_snapshot_gate'] and v['old_delta_gate'] and v['independent_ref_gate'] for v in scoring.values())
    data=dict(status='LIMITED_NESTED_TIME_CONTROL_PASS' if ok else 'HOLD',original_W10_status='HOLD',config_count=8,
              actual_step_count=sum(v['step_count'] for r in result.values() for v in r.values()),scores=scoring,reference_delta_half_diff_m=delta_ref,
              exact_initial_geometry_audit=True,all_old_perstep_gates_pass=True,result=result,elapsed_s=time.monotonic()-S)
    require(sha(OLD/'probe.py')==SRC_SHA and sha(OLD/'evidence.json')==DATA_SHA,'old original bytes after control')
    budget(); save('evidence.json',data)
    print(json.dumps({k:v for k,v in data.items() if k!='result'},allow_nan=False),flush=True)
if __name__=='__main__':
    try: main()
    except Exception as e:
        try: save('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-S))
        except Exception: pass
        raise
