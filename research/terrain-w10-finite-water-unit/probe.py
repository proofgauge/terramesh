import hashlib, itertools, json, math, struct, time
from pathlib import Path

BASE=Path(__file__).resolve().parent
DX=31.25; A=DX**2; L=DX; N=.05; G=9.81; DELTA=1.e-6
THETA=(.4,.2,.1); EPS=(0.,-1.e-6,1.e-6,-1.e-4,1.e-4,-1.e-2,1.e-2)
HARD=1.e-10; START=time.monotonic()
def require(cond,msg):
    if not cond: raise ValueError(msg)
def finite(xs): return all(math.isfinite(x) for x in xs)
def rel(v,s): return abs(v)/max(1.,abs(s))
def sha_values(xs): return hashlib.sha256(struct.pack('<'+'d'*len(xs),*xs)).hexdigest()
def save(name,x):
    with (BASE/name).open('x') as f: json.dump(x,f,separators=(',',':'),allow_nan=False); f.write('\n')
def budget(): require(time.monotonic()-START<=60.,'budget')
def line(n):
    return tuple((i,i+1,L,DX) for i in range(n-1))
def geometry(b,a,edges):
    require(len(b)==len(a)>=1 and finite([*b,*a]) and all(x>0 for x in a),'geometry finite/area')
    seen=set()
    for i,j,l,d in edges:
        require(type(i) is int and type(j) is int and 0<=i<j<len(a) and (i,j) not in seen and finite((l,d)) and l>0 and d>0,'one shared finite face')
        seen.add((i,j))
def water(b,a,V):
    require(len(V)==len(b)==len(a) and finite(V) and all(v>=0 for v in V),'water finite/nonnegative')
    h=[v/x for v,x in zip(V,a)]; eta=[x+y for x,y in zip(b,h)]
    require(finite([*h,*eta]),'finite eta')
    return h,eta
def energy(b,a,V): return math.fsum(x*v+v*v/(2*y) for x,y,v in zip(b,a,V))
def faces(b,a,edges,V,delta,n=N):
    require(finite((delta,n)) and delta>0 and n>0,'invalid n/delta')
    h,eta=water(b,a,V); out=[]; maxfr=0.
    for i,j,l,d in edges:
        dh=eta[i]-eta[j]; s=dh/d
        hf=max(0.,max(eta[i],eta[j])-max(b[i],b[j]))
        require(finite((dh,s,hf)),'invalid face')
        if hf==0.: C=F=fr=0.
        else:
            C=l*hf**(5/3)/(n*d*math.sqrt(math.hypot(s,delta))); F=C*dh
            fr=abs(F)/(l*hf*math.sqrt(G*hf))
            require(finite((C,F,fr)) and C>0 and F*dh>=0.,'finite sign/conductance')
            donor=i if F>0 else j
            if F!=0.: require(V[donor]>0 and hf<=h[donor]+1e-12,'dry flux / face greater than donor')
        require(fr<=.5,'Fr applicability guard')
        out.append((i,j,l,d,hf,s,C,F,fr)); maxfr=max(maxfr,fr)
    return h,eta,out,maxfr
def sums(m,fc):
    cc=[[] for _ in range(m)]; oo=[[] for _ in range(m)]
    for i,j,l,d,hf,s,C,F,fr in fc:
        cc[i].append(C); cc[j].append(C)
        if F>0: oo[i].append(F)
        elif F<0: oo[j].append(-F)
    return [math.fsum(v) for v in cc],[math.fsum(v) for v in oo]
def flux_step(b,a,edges,V,dt,theta,delta,prepared=None):
    require(finite((dt,theta,delta)) and dt>0 and 0<theta<=.4 and delta>0,'invalid dt/theta')
    h,eta,fc,fr=faces(b,a,edges,V,delta) if prepared is None else prepared
    Csum,Osum=sums(len(V),fc); changes=[[] for _ in V]; neighbors=[[eta[i]] for i in range(len(V))]
    diss=[]
    for i,j,l,d,hf,s,C,F,fri in fc:
        q=dt*F; changes[i].append(-q); changes[j].append(q)
        neighbors[i].append(eta[j]); neighbors[j].append(eta[i]); diss.append(C*(eta[i]-eta[j])**2)
    dV=[math.fsum(v) for v in changes]
    vf=[v+dv for v,dv in zip(V,dV)]
    h2,eta2=water(b,a,vf)
    maxc=max(dt*c/x for c,x in zip(Csum,a))
    out_frac=[dt*q/v if v>0 else 0. for q,v in zip(Osum,V)]
    require(all(v>0 or q==0 for v,q in zip(V,Osum)),'dry donor outgoing')
    maxo=max(out_frac)
    require(maxc<=theta+1e-12 and maxo<=theta+1e-12,'CFL/positivity step')
    require(all(x>=v*(1-theta)-1e-12*max(1.,v) for x,v in zip(vf,V)),'positive convex volume')
    require(all(min(o)-1e-12<=x<=max(o)+1e-12 for x,o in zip(eta2,neighbors)),'eta convex neighbor')
    e0=energy(b,a,V); ef=energy(b,a,vf); dterm=dt*math.fsum(diss); qterm=math.fsum(v*v/(2*x) for v,x in zip(dV,a))
    e_identity=rel(ef-e0+dterm-qterm,abs(e0)+abs(ef)+dterm+qterm)
    e_bound_excess=max(0.,ef-e0+(1-theta)*dterm)
    e_bound=rel(e_bound_excess,abs(e0)+dterm)
    mass=rel(math.fsum(vf)-math.fsum(V),math.fsum(V))
    require(mass<=HARD and e_identity<=HARD and e_bound<=HARD,'closed mass/energy identity/dissipation')
    require(finite((e0,ef,dterm,qterm,mass,e_identity,e_bound)),'finite ledger')
    return dict(V=vf,eta_before=eta,eta_flux=eta2,faces=fc,dV=dV,max_Fr=fr,max_CFL=maxc,max_out_fraction=maxo,mass_residual=mass,
                E_before=e0,E_flux=ef,dissipation_linear=dterm,energy_quadratic=qterm,energy_identity_residual=e_identity,energy_bound_excess=e_bound)
def event_validate(events,n):
    for kind,i,t0,t1,rate in events:
        require(kind in ('rain','in','out') and type(i) is int and 0<=i<n and finite((t0,t1,rate)) and 0<=t0<t1 and rate>=0.,'invalid source')
def source_step(b,a,V,t,tn,events):
    require(finite((t,tn)) and tn>t,'invalid source time')
    rain=[[] for _ in V]; sin=[[] for _ in V]; sout=[[] for _ in V]; totals={'rain':rain,'in':sin,'out':sout}
    for kind,i,t0,t1,rate in events:
        dur=max(0.,min(tn,t1)-max(t,t0)); totals[kind][i].append(dur*rate)
    rr=[math.fsum(v) for v in rain]; si=[math.fsum(v) for v in sin]; so=[math.fsum(v) for v in sout]
    require(all(v+x+y>=z for v,x,y,z in zip(V,rr,si,so)),'prescribed source overdraft')
    dV=[x+y-z for x,y,z in zip(rr,si,so)]
    vn=[v+x for v,x in zip(V,dV)]
    h,eta=water(b,a,vn)
    mass=rel(math.fsum(vn)-math.fsum(V)-math.fsum(rr)-math.fsum(si)+math.fsum(so),math.fsum(V)+math.fsum(rr)+math.fsum(si)+math.fsum(so))
    e0=energy(b,a,V); en=energy(b,a,vn); eta0=water(b,a,V)[1]
    predicted=math.fsum(s*d+d*d/(2*x) for s,d,x in zip(eta0,dV,a))
    er=rel(en-e0-predicted,abs(en)+abs(e0)+abs(predicted))
    require(mass<=HARD and er<=HARD and finite((e0,en,mass,er,predicted)),'source mass/energy identity')
    return dict(V=vn,rain=rr,inflow=si,outflow=so,source_dV=dV,source_mass_residual=mass,E_after=en,source_energy_predicted=predicted,source_energy_residual=er)
def run(b,h0,edges,events,times,theta,delta):
    b=tuple(b); a=(A,)*len(b); edges=tuple(edges); events=tuple(events); times=tuple(times)
    geometry(b,a,edges); event_validate(events,len(b))
    require(len(times)>=2 and times[0]==0. and all(x<y for x,y in zip(times,times[1:])) and finite(times) and theta in THETA and delta in (DELTA,DELTA/2),'invalid matrix')
    require(len(h0)==len(a) and finite(h0) and all(h>=0 for h in h0),'invalid initial depths')
    V0=[x*h for x,h in zip(a,h0)]; V=list(V0); bedsha=sha_values(b)
    E0=energy(b,a,V); initial_mass=math.fsum(V)
    mass_parts={'rain':[],'inflow':[],'outflow':[],'flux_energy':[],'source_energy':[]}
    snaps=[dict(t=0.,V=V.copy(),h=water(b,a,V)[0],eta=water(b,a,V)[1])]; steps=[]
    milestones=sorted(set(times).union(t for ev in events for t in ev[2:4] if 0.<t<times[-1]))
    t=0.
    for target in milestones[1:]:
        while t<target:
            prepared=faces(b,a,edges,V,delta)
            cc,oo=sums(len(V),prepared[2])
            lim=[theta*20.,target-t]
            lim.extend(theta*x/c for x,c in zip(a,cc) if c>0)
            lim.extend(theta*v/q for v,q in zip(V,oo) if q>0)
            dt=min(lim)
            require(math.isfinite(dt) and dt>0.,'nonpositive adaptive dt')
            tn=target if dt==target-t else t+dt
            require(t<tn<=target,'timestamp stalled')
            dt=tn-t
            f=flux_step(b,a,edges,V,dt,theta,delta,prepared)
            src=source_step(b,a,f['V'],t,tn,events)
            for key in ('rain','inflow','outflow'): mass_parts[key].append(math.fsum(src[key]))
            mass_parts['flux_energy'].append(-f['dissipation_linear']+f['energy_quadratic'])
            mass_parts['source_energy'].append(src['source_energy_predicted'])
            V=src['V']
            cumulative={k:math.fsum(v) for k,v in mass_parts.items()}
            cum_mass=rel(math.fsum(V)-initial_mass-cumulative['rain']-cumulative['inflow']+cumulative['outflow'],
                         initial_mass+cumulative['rain']+cumulative['inflow']+cumulative['outflow'])
            cum_E=rel(src['E_after']-E0-cumulative['flux_energy']-cumulative['source_energy'],
                      abs(E0)+abs(cumulative['flux_energy'])+abs(cumulative['source_energy']))
            require(cum_mass<=HARD and cum_E<=HARD and sha_values(b)==bedsha,'cumulative mass/energy ledger or bed mutation')
            steps.append(dict(t=t,tn=tn,dt=dt,flux=f,source=src,cumulative=cumulative,cumulative_mass_residual=cum_mass,cumulative_energy_residual=cum_E))
            t=tn
            if len(steps)%128==0: budget()
        if target in times: snaps.append(dict(t=target,V=V.copy(),h=water(b,a,V)[0],eta=water(b,a,V)[1]))
    require([s['t'] for s in snaps]==list(times),'snapshot time')
    exact={k:0. for k in ('rain','inflow','outflow')}
    for kind,i,t0,t1,rate in events:
        duration=max(0.,min(times[-1],t1)-max(0.,t0))
        exact[{'rain':'rain','in':'inflow','out':'outflow'}[kind]]+=duration*rate
    weather_res=max(rel(cumulative[k]-exact[k],exact[k]) for k in exact)
    require(weather_res<=HARD,'exact source integration ledger')
    require(sha_values(b)==bedsha,'bed bits')
    return dict(b=b,bed_sha256=bedsha,area=a,edges=edges,events=events,initial_V=V0,initial_h=list(h0),theta=theta,delta=delta,steps=steps,snaps=snaps,
                source_expected=exact,source_actual={k:cumulative[k] for k in exact},source_exact_residual=weather_res,step_count=len(steps))
def reject(fn):
    try: fn()
    except ValueError: return True
    return False
def preflight():
    b=(0.,0.); a=(A,A); e=line(2); V=[A*.125,A*.0625]
    geometry(b,a,e)
    f=faces(b,a,e,V,DELTA); dto=.25
    hf=.125; s=(.125-.0625)/DX
    # Independent expression directly in terms of Manning-style signed gradient, not shared C.
    q_ref=DX/N*hf**(5/3)*s/(s*s+DELTA**2)**.25
    require(abs(f[2][0][7]-q_ref)<=1e-14,'independent face scalar')
    vref=[V[0]-dto*q_ref,V[1]+dto*q_ref]
    actual=flux_step(b,a,e,V,dto,.4,DELTA)
    require(max(abs(x-y) for x,y in zip(actual['V'],vref))<=1e-14,'analytic one-step volume')
    datum=flux_step((8.,8.),a,e,V,dto,.4,DELTA)
    require(datum['V']==actual['V'] and abs((datum['E_flux']-datum['E_before'])-(actual['E_flux']-actual['E_before']))<=1e-12,'datum shift')
    mirror=faces(b,a,e,V[::-1],DELTA)
    require(mirror[2][0][7]==-f[2][0][7],'exact mirror')
    zero=faces(b,a,e,[A*.0625]*2,DELTA); require(zero[2][0][7]==0.,'equal slope zero')
    tiny=faces(b,a,e,[A*1e-12,0.],DELTA); require(tiny[2][0][7]>0. and tiny[2][0][4]>0.,'tiny positive wet not cutoff')
    crest=faces((0.,.125),a,e,[A*.0625,0.],DELTA); require(crest[2][0][7]==0. and crest[2][0][4]==0.,'dry crest no transfer')
    event=(('rain',0,0.,16.,A/32768),('in',0,0.,8.,.0625),('out',0,8.,16.,.03125))
    sr=run((0.,),(.0625,),(),event,(0.,8.,16.),.4,DELTA)
    expected=A*.0625+A*16/32768+.5-.25
    require(sr['snaps'][-1]['V']==[expected],'analytic source boundary exact')
    bad=[reject(lambda:geometry((0.,),(0.,),())),reject(lambda:geometry((0.,0.),a,((0,1,0.,DX),))),
         reject(lambda:geometry((0.,0.),a,((0,1,DX,DX),(0,1,DX,DX)))),
         reject(lambda:faces(b,a,e,V,0.)),reject(lambda:faces(b,a,e,V,DELTA,-1.)),reject(lambda:faces(b,a,e,[float('nan'),0.],DELTA)),
         reject(lambda:faces(b,a,e,[-1.,0.],DELTA)),reject(lambda:flux_step(b,a,e,V,0.,.4,DELTA)),
         reject(lambda:flux_step(b,a,e,V,1.,.5,DELTA)),reject(lambda:flux_step(b,a,e,V,100000.,.4,DELTA)),
         reject(lambda:event_validate((('out',0,0.,-1.,1.),),1)),reject(lambda:source_step((0.,),(A,),[0.],0.,1.,(('out',0,0.,1.,1.),))),
         reject(lambda:faces((0.,0.),a,((0,1,1.,.01),),[A*10.,0.],DELTA))]
    require(all(bad),'negative tests failed')
    return dict(status='PASS',scalar_reference_flux=q_ref,scalar_actual=actual,datum_shift=datum,mirror_flux=mirror[2][0][7],tiny_flux=tiny[2][0][7],
                dry_crest_flux=crest[2][0][7],source_boundary=sr,source_expected_V=expected,invalid_rejections=len(bad))
def matrix():
    defs={'lake':dict(b=(0.,1/32,1/8,1/16,1/64),h=(3/32,1/16,0.,1/32,5/64),events=(),times=(0.,10.,30.,60.))}
    for ep in EPS:
        defs['mirror_'+str(ep)]=dict(b=(0.,0.),h=(.0625+ep/2,.0625-ep/2),events=(),times=(0.,2.,5.,10.))
    defs['rain_crest']=dict(b=(0.,1/32,0.),h=(1/64,0.,0.),events=(('rain',0,0.,1024.,A/32768),),times=(0.,256.,512.,640.,768.,1024.,1536.))
    result={}; scores={}; gates={}; attenuation=[]
    configs=(('coarse',.4,DELTA),('mid',.2,DELTA),('fine',.1,DELTA),('delta_half',.1,DELTA/2))
    def err(x,y):
        require([s['t'] for s in x['snaps']]==[s['t'] for s in y['snaps']],'same snapshot times')
        return max(abs(u-v) for s,t in zip(x['snaps'],y['snaps']) for u,v in zip(s['h'],t['h']))
    for name,spec in defs.items():
        args=(spec['b'],spec['h'],line(len(spec['b'])),spec['events'],spec['times'])
        result[name]={}
        for tag,theta,d in configs:
            result[name][tag]=run(*args,theta,d)
            budget()
        row=result[name]
        ec=err(row['coarse'],row['mid']); ef=err(row['mid'],row['fine']); de=err(row['fine'],row['delta_half'])
        scores[name]=dict(coarse_mid_sup_m=ec,mid_fine_sup_m=ef,fine_delta_half_sup_m=de,convergence_pass=ef<=.75*ec+1e-12 and ef<=.0005,
                          delta_abs_pass=de<=.0001)
        if name.startswith('mirror_'):
            ep=float(name.split('_',1)[1])
            if ep!=0.:
                scores[name]['delta_half_over_initial_eta_difference']=de/abs(ep)
    for tag,theta,d in configs:
        r=result['lake'][tag]
        require(all(st['source']['V']==r['initial_V'] and all(fc[7]==0. for fc in st['flux']['faces']) for st in r['steps']),'lake bit identity')
        rz=result['mirror_0.0'][tag]
        require(all(st['source']['V']==rz['initial_V'] and st['flux']['faces'][0][7]==0. for st in rz['steps']),'zero slope mirror identity')
        # analytic sign, mirrored trajectories and continuous flux for each regularization.
        weights=[]
        for ep in (1e-6,1e-4,1e-2):
            rp=result['mirror_'+str(ep)][tag]; rm=result['mirror_'+str(-ep)][tag]
            f0=rp['steps'][0]['flux']['faces'][0]; fm=rm['steps'][0]['flux']['faces'][0]
            require(f0[7]>0 and fm[7]==-f0[7],'mirror sign symmetry')
            require(max(abs(u-v) for s,t in zip(rp['snaps'],rm['snaps']) for u,v in zip(s['h'],t['h'][::-1]))<=1e-14,'mirror trajectory')
            hf,s=f0[4:6]
            qref=DX/N*hf**(5/3)*s/(s*s+d*d)**.25
            require(abs(qref-f0[7])<=1e-14,'independent signed gradient')
            unregular=DX/N*hf**(5/3)*math.sqrt(s)
            ratio=f0[7]/unregular
            require(abs(ratio-(s*s/(s*s+d*d))**.25)<=1e-14,'regularization attenuation')
            weights.append(dict(eps=ep,s=s,flux=f0[7],signed_jump=2*f0[7],attenuation=ratio))
        require(weights[0]['flux']<weights[1]['flux']<weights[2]['flux'],'finite continuous approach to zero')
        attenuation.append(dict(tag=tag,delta=d,mirror=weights))
        r=result['rain_crest'][tag]
        require(all(st['source']['V'][1:]==[0.,0.] for st in r['steps'] if st['tn']<=512.),'premature overflow')
        timefirst=[st['t'] for st in r['steps'] if st['flux']['faces'][0][7]>0.]
        require(timefirst and 512.<timefirst[0]<=512.+theta*20.+1e-12,'first overtopping timing')
        final=r['snaps'][-1]['V']
        require(final[2]>0.,'downstream wet end')
        require(r['source_expected']['rain']==A/32 and r['source_expected']['inflow']==r['source_expected']['outflow']==0.,'analytic rain exact volume')
        gates[tag]=dict(lake_identity=True,mirror=True,first_flux_time_s=timefirst[0],initial_analytic_threshold_s=512.,rain_added_m3=r['source_actual']['rain'],
                        downstream_V_end=final[2],final_h=r['snaps'][-1]['h'],rain_step_count=r['step_count'])
    reg=[]
    for ep in (1e-6,1e-4,1e-2):
        r=result['mirror_'+str(ep)]
        a=r['fine']['steps'][0]['flux']['faces'][0]; b=r['delta_half']['steps'][0]['flux']['faces'][0]
        ratio=b[7]/a[7]; s=a[5]
        formula=((s*s+DELTA**2)/(s*s+(DELTA/2)**2))**.25
        require(abs(ratio-formula)<=1e-14,'delta-half formula')
        if abs(s)>=10*DELTA: require(ratio<=1.0019,'nondegenerate delta sensitivity')
        reg.append(dict(eps=ep,s=s,delta_half_initial_flux_ratio=ratio,s_over_delta=s/DELTA))
    allconv=all(s['convergence_pass'] for s in scores.values()); alldelta=all(s['delta_abs_pass'] for s in scores.values())
    return dict(status='LIMITED_WATER_UNIT_PASS' if allconv and alldelta else 'HOLD',hard_conservation_Fr_positive_pass=True,fixture_gates=gates,
                numerical_convergence_all_pass=allconv,delta_abs_all_pass=alldelta,scores=scores,mirror_attenuation=attenuation,delta_half_compare=reg,
                result=result,elapsed_s=time.monotonic()-START)
def main():
    g=preflight(); save('preflight.json',g); print('PREFLIGHT PASS',flush=True)
    budget(); data=matrix(); budget(); save('evidence.json',data)
    print(json.dumps({k:data[k] for k in ('status','hard_conservation_Fr_positive_pass','fixture_gates','numerical_convergence_all_pass','delta_abs_all_pass','scores','mirror_attenuation','delta_half_compare','elapsed_s')},allow_nan=False),flush=True)
if __name__=='__main__':
    try: main()
    except Exception as e:
        try: save('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-START))
        except Exception: pass
        raise
