import itertools, json, math, os, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np

DX=31.25; K=.0007; M=.4; P=1.1
EPS=(0., -1e-6, 1e-6, -1e-4, 1e-4, -1e-2, 1e-2)
NB=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1))
HARD=1e-10
BASE=Path(__file__).resolve().parent
start=time.monotonic()
def require(v,msg):
    if not bool(v): raise ValueError(msg)
def rel(v,s): return abs(v)/max(abs(s),1.)
def finite(x): return all(math.isfinite(float(a)) for a in x)
def save(name,obj):
    with (BASE/name).open('x') as f: json.dump(obj,f,indent=2,allow_nan=False); f.write('\n')
def check_time(): require(time.monotonic()-start<=10.,'CPU/wall budget')
def grid(n):
    require(type(n) is int and n>=3,'grid size')
    n2=n*n
    xy=[(c*DX,r*DX) for r in range(n) for c in range(n)]
    faces=[]
    for r in range(n-1):
        for c in range(n-1):
            a=r*n+c; b=a+1; d=a+n; e=d+1
            faces.extend(((a,b,e),(a,e,d)))
    edge_set=set(); dual_pl=[0.]*n2
    for a,b,e in faces:
        x,y=xy[a]; u,v=xy[b]; w,t=xy[e]
        a2=(u-x)*(t-y)-(v-y)*(w-x)
        require(a2==DX**2 and a2>0,'positive XY faces')
        for j in (a,b,e): dual_pl[j]+=a2/6.
        for j,k in ((a,b),(b,e),(e,a)): edge_set.add(tuple(sorted((j,k))))
    bound=[r in (0,n-1) or c in (0,n-1) for r in range(n) for c in range(n)]
    dual=[DX**2*(.5 if r in (0,n-1) else 1)*(.5 if c in (0,n-1) else 1) for r in range(n) for c in range(n)]
    adjacency=[]; adjacency_pl=[]
    for i in range(n2):
        r,c=divmod(i,n); ed=[]; edpl=[]
        for dr,dc in NB:
            a,b=r+dr,c+dc
            if 0<=a<n and 0<=b<n:
                j=a*n+b; L=DX*(math.sqrt(2.) if dr and dc else 1.)
                ed.append((j,L))
                inF=tuple(sorted((i,j))) in edge_set
                require(inF==(dr*dc>=0),'PL real adjacency')
                if inF: edpl.append((j,L))
        adjacency.append(ed); adjacency_pl.append(edpl)
    total=((n-1)*DX)**2
    require(rel(math.fsum(dual)-total,total)<=HARD and rel(math.fsum(dual_pl)-total,total)<=HARD,'XY area')
    return dict(xy=xy,F=faces,boundary=bound,dual=dual,dual_pl=dual_pl,adj=adjacency,adj_pl=adjacency_pl)
def flow(H,adj,mass,boundary,method,extra=None):
    n=len(H)
    require(n>0 and len(adj)==len(mass)==len(boundary)==n,'shape')
    require(finite(H) and finite(mass) and all(v>0 for v in mass),'invalid H/area')
    require(method in ('D8','MFD'),'method')
    extra=([0.]*n if extra is None else list(extra))
    require(len(extra)==n and finite(extra) and all(v>=0 for v in extra),'external input')
    order=sorted(range(n),key=lambda i:(H[i],i))
    rank={i:k for k,i in enumerate(order)}
    receivers=[]; max_w_error=0.
    for i,edges in enumerate(adj):
        cand=[]; seen=set()
        for j,L in edges:
            require(type(j) is int and 0<=j<n and j!=i and j not in seen and math.isfinite(L) and L>0,'invalid adjacency')
            seen.add(j)
            if boundary[i] or H[i]<=H[j]: continue
            s=(H[i]-H[j])/L
            require(math.isfinite(s) and s>0 and rank[j]<rank[i],'strict slope')
            cand.append((j,L,s))
        if not cand: receivers.append([]); continue
        if method=='D8':
            j,L,s=max(cand,key=lambda item:item[2]); links=[(j,L,1.)]
        else:
            mx=max(t[2] for t in cand)
            u=[(s/mx)**P for j,L,s in cand]; us=math.fsum(u)
            require(finite(u) and all(v>0 for v in u) and math.isfinite(us) and us>0,'MFD underflow/nonfinite')
            links=[(j,L,v/us) for (j,L,s),v in zip(cand,u)]
        werr=abs(math.fsum(w for j,L,w in links)-1.)
        max_w_error=max(max_w_error,werr)
        require(werr<=1e-14 and finite(w for j,L,w in links) and all(w>0 for j,L,w in links),'weight normalization')
        receivers.append(links)
    acc=[a+b for a,b in zip(mass,extra)]
    total=math.fsum(acc)
    for i in reversed(order):
        for j,L,w in receivers[i]: acc[j]+=w*acc[i]
    require(finite(acc) and all(a>=m for a,m in zip(acc,mass)),'A propagation')
    export=math.fsum(acc[i] for i in order if boundary[i] and not receivers[i])
    retained=math.fsum(acc[i] for i in order if not boundary[i] and not receivers[i])
    residual=rel(export+retained-total,total)
    require(residual<=HARD,'area ledger')
    return dict(H=list(H),links=receivers,A=acc,order=order,area_input=total,area_export=export,area_retained=retained,area_residual=residual,max_weight_error=max_w_error)
def residual(q,z,rs,alpha):
    return z-q+math.fsum(a*max(z-r,0.) for r,a in zip(rs,alpha))
def solve(q,rs,alpha):
    require(len(rs)==len(alpha) and finite([q,*rs,*alpha]) and all(a>=0 for a in alpha),'scalar invalid')
    pairs=sorted(((r,a) for r,a in zip(rs,alpha) if a>0),key=lambda p:p[0])
    if not pairs or pairs[0][0]>=q: z=q
    elif len(pairs)==1:
        r,a=pairs[0]; z=q-a/(1.+a)*(q-r)
    else:
        a0=[]; d0=[]; z=q
        for r,a in pairs:
            if r>=z: break
            a0.append(a); d0.append(a*(q-r))
            z=q-math.fsum(d0)/(1.+math.fsum(a0))
    low=min([q,*rs])
    require(math.isfinite(z) and low-1e-13<=z<=q,'scalar convex bound')
    require(abs(residual(q,z,rs,alpha))<=HARD,'scalar implicit residual')
    return z
def bisection(q,rs,alpha):
    lo=min([q,*rs]); hi=q
    if residual(q,hi,rs,alpha)==0: return q
    for _ in range(96):
        mid=lo+(hi-lo)/2
        v=residual(q,mid,rs,alpha)
        if v>0: hi=mid
        elif v<0: lo=mid
        else: return mid
    return lo+(hi-lo)/2
def frac_oracle(q,rs,aa):
    q=Fraction(q); r=list(map(Fraction,rs)); a=list(map(Fraction,aa)); solutions=set()
    for mask in itertools.product((False,True),repeat=len(r)):
        z=(q+sum((v*x for v,x,use in zip(a,r,mask) if use),Fraction(0)))/(1+sum((v for v,use in zip(a,mask) if use),Fraction(0)))
        if z-q+sum((v*max(z-x,0) for x,v in zip(r,a)),Fraction(0))==0: solutions.add(z)
    require(len(solutions)==1,'unique Fraction oracle')
    return float(solutions.pop())
def erode(H,graph,mass,boundary,dt,Kcoef=K):
    require(math.isfinite(dt) and dt>0 and math.isfinite(Kcoef) and Kcoef>=0 and len(H)==len(mass)==len(boundary)==len(graph['A']) and finite(mass) and all(x>0 for x in mass) and finite(H),'invalid step')
    z=list(H); max_r=max_o=0.; stale=0; clips=0
    for i in graph['order']:
        edges=graph['links'][i]
        if not edges or Kcoef==0:
            require(z[i]==H[i],'identity')
            continue
        require(not boundary[i],'boundary link')
        rs=[z[j] for j,L,w in edges]
        al=[Kcoef*dt*graph['A'][i]**M*w/L for j,L,w in edges]
        stale+=sum(H[i]<=H[j] for j,L,w in edges)
        z[i]=solve(H[i],rs,al)
        max_r=max(max_r,abs(residual(H[i],z[i],rs,al)))
        o=bisection(H[i],rs,al)
        max_o=max(max_o,abs(o-z[i]))
        require(abs(o-z[i])<=HARD,'independent bisection')
        clips+=sum(z[i]<=r for r in rs)
    require(finite(z) and all(0<=v<=h for h,v in zip(H,z)) and all(z[i]==H[i] for i in range(len(H)) if boundary[i]),'actual shape/erosion bound')
    solid=[m*(h-v) for m,h,v in zip(mass,H,z)]
    removed=math.fsum(solid)
    v0=math.fsum(m*h for m,h in zip(mass,H)); v1=math.fsum(m*v for m,v in zip(mass,z))
    vol_res=rel(v1-v0+removed,abs(v0)+removed)
    route=list(solid)
    for i in reversed(graph['order']):
        for j,L,w in graph['links'][i]: route[j]+=w*route[i]
    out=math.fsum(route[i] for i in graph['order'] if boundary[i] and not graph['links'][i])
    retained=math.fsum(route[i] for i in graph['order'] if not boundary[i] and not graph['links'][i])
    route_res=rel(out+retained-removed,removed)
    require(vol_res<=HARD and route_res<=HARD,'solid volume/route ledger')
    return dict(H=z,removed=removed,volume_before=v0,volume_after=v1,solid_export_bookkeeping=out,solid_retained_bookkeeping=retained,volume_residual=vol_res,solid_route_residual=route_res,max_scalar_residual=max_r,max_bisection_error=max_o,stale_original_edges=stale,active_clip_count=clips,dt=dt)
def raw_diag(grid_,H):
    d={}
    for precision in ('f64','f32'):
        x=list(map(float,H)) if precision=='f64' else np.asarray(H,dtype=np.float32).astype(float).tolist()
        for kind in ('D8','PL'):
            a=grid_['adj'] if kind=='D8' else grid_['adj_pl']; m=grid_['dual'] if kind=='D8' else grid_['dual_pl']
            f=flow(x,a,m,grid_['boundary'],'D8')
            if kind=='PL': require(all((j,L) in a[i] for i,links in enumerate(f['links']) for j,L,w in links),'actual PL edge')
            f['interior_stops']=sum(not grid_['boundary'][i] and not e for i,e in enumerate(f['links']))
            f['outlet_fraction']=f['area_export']/f['area_input']
            f['active_025_count']=sum(v>=250000 for v in f['A'])
            d[precision+'_'+kind]=f
    return d
def compare(H,adj,mass,bound,method,extra=None):
    f=flow(H,adj,mass,bound,method,extra)
    co=erode(H,f,mass,bound,80.)
    h1=erode(H,f,mass,bound,40.)
    f2=flow(h1['H'],adj,mass,bound,method,extra)
    h2=erode(h1['H'],f2,mass,bound,40.)
    frozen=erode(h1['H'],f,mass,bound,40.)
    def diff(a,b,removed_a,removed_b):
        delta=[v-w for v,w in zip(a,b)]
        return dict(rms_m=math.sqrt(math.fsum(v*v for v in delta)/len(delta)),max_m=max(map(abs,delta)),removed_relative=rel(removed_a-removed_b,removed_b))
    met=diff(co['H'],h2['H'],co['removed'],h1['removed']+h2['removed'])
    fr=diff(h2['H'],frozen['H'],h1['removed']+h2['removed'],h1['removed']+frozen['removed'])
    passed=met['rms_m']<=2. and met['max_m']<=10. and met['removed_relative']<=.05
    return dict(initial=f,coarse=co,half1=h1,half2_graph=f2,fine=h2,frozen_second=frozen,timestep_metrics=met,hard_time_pass=passed,recomputed_vs_frozen=fr)
def rejected(fn):
    try: fn()
    except ValueError: return True
    return False
def preflight():
    cases=[(10,[2,9],[1,1],6),(10,[2,6],[1,1],6),(10,[2,4],[1,3],4.8),(10,[12,13],[1,1],10),(10,[2,4],[0,0],10),(10,[],[],10),(10,[2],[1],6)]
    out=[]
    for q,r,a,want in cases:
        z=solve(q,r,a); oracle=frac_oracle(q,r,a); bis=bisection(q,r,a)
        require(abs(z-want)<=1e-14 and abs(z-oracle)<=1e-14 and abs(z-bis)<=1e-14,'scalar oracle')
        out.append(dict(q=q,r=r,alpha=a,z=z,fraction=oracle,bisection=bis))
    q=10.; r=2.; lam=.17; z=solve(q,[r],[lam])
    require(z==q-lam/(1+lam)*(q-r),'W8 one-link exact')
    g=grid(3); flat=[1.]*9; pit=[1.]*9; pit[4]=.5
    outcomes=[]
    for H in (flat,pit):
        for method in ('D8','MFD'):
            f=flow(H,g['adj'],g['dual'],g['boundary'],method)
            step=erode(H,f,g['dual'],g['boundary'],80.)
            require(f['links'][4]==[] and f['area_retained']==DX**2 and step['H']==H and step['removed']==0.,'flat/pit identity')
            outcomes.append(dict(H=H,method=method,flow=f,erode=step,raw=raw_diag(g,H)))
    hill=list(flat); hill[4]=3.
    f=flow(hill,g['adj'],g['dual'],g['boundary'],'MFD')
    require(erode(hill,f,g['dual'],g['boundary'],80.,0.)['H']==hill,'K zero identity')
    bad=[rejected(lambda:solve(10,[float('nan')],[1])),rejected(lambda:solve(10,[2],[float('inf')])),rejected(lambda:solve(10,[2],[-1])),rejected(lambda:solve(10,[2],[])),
         rejected(lambda:flow([float('nan')]+flat[1:],g['adj'],g['dual'],g['boundary'],'MFD')),rejected(lambda:flow(flat,g['adj'],[-1.]+g['dual'][1:],g['boundary'],'MFD')),
         rejected(lambda:flow(flat,[[(1,0.)]]+g['adj'][1:],g['dual'],g['boundary'],'D8')),rejected(lambda:flow(flat,g['adj'][:-1],g['dual'],g['boundary'],'D8')),
         rejected(lambda:erode(hill,f,g['dual'],g['boundary'],-1.)),rejected(lambda:erode(hill,f,g['dual'],g['boundary'],80.,-1.))]
    require(all(bad),'invalid rejection')
    return dict(status='PASS',scalar=out,flat_pit=outcomes,invalid_count=len(bad),one_link_W8_bit_equal=True)
def fixture():
    # Finite unit graph (prescribed external area is not an extra solid cell)
    adj=[[(1,DX),(2,DX)],[(3,DX)],[(3,DX)],[]]; mass=[DX**2]*4; b=[False,False,False,True]; extra=[100*DX**2,0.,0.,0.]
    frows={}; vanish={}; singular={}
    for eps in EPS:
        s=str(eps); H=[20.,10.-eps,10.+eps,0.]
        frows[s]={m:compare(H,adj,mass,b,m,extra) for m in ('D8','MFD')}
        f=frows[s]['MFD']['initial']; w=f['links'][0][0][2]; theory=(10+eps)**P/((10+eps)**P+(10-eps)**P)
        require(abs(w-theory)<=1e-14 and rel(f['A'][3]-f['area_input'],f['area_input'])<=HARD,'fork analytic/rejoin')
        frows[s]['theory_left_weight']=theory
        vanish[s]={m:flow([20.,10.,20.+eps,0.],adj,mass,b,m,extra) for m in ('D8','MFD')}
        singular[s]={m:flow([20.,20.-eps,20.+eps,0.],adj,mass,b,m,extra) for m in ('D8','MFD')}
        for m in ('D8','MFD'):
            # Include actual erosion response for the singular negative control and vanishing-edge case (one step).
            for data in (vanish,singular):
                graph=data[s][m]; data[s][m]={'flow':graph,'step':erode(graph['H'],graph,mass,b,80.)}
        check_time()
    fork_bound=[]; vanish_weights=[]
    for eps in (1e-6,1e-4,1e-2):
        pos,neg=frows[str(eps)],frows[str(-eps)]
        wp=pos['MFD']['initial']['links'][0][0][2]; wn=neg['MFD']['initial']['links'][0][0][2]
        require(abs(wp-wn)<=.111*eps and abs(wp+wn-1.)<=1e-14,'fork weight continuity')
        require(pos['D8']['initial']['links'][0][0][0]==1 and neg['D8']['initial']['links'][0][0][0]==2,'D8 tie switch')
        fork_bound.append(dict(eps=eps,MFD_weight_jump=abs(wp-wn),analytic_upper=.111*eps,D8_weight_jump=1.))
        weak=dict((j,w) for j,L,w in vanish[str(-eps)]['MFD']['flow']['links'][0])[2]
        theory=eps**P/(10.**P+eps**P)
        require(abs(weak-theory)<=1e-14 and not any(j==2 for j,L,w in vanish[str(eps)]['MFD']['flow']['links'][0]),'zero-slope one-positive continuity')
        require(singular[str(eps)]['MFD']['flow']['links'][0][0][0]==1 and singular[str(-eps)]['MFD']['flow']['links'][0][0][0]==2,'all-zero negative control switch')
        vanish_weights.append(dict(eps=eps,weak=weak,theory=theory))
    require(singular['0.0']['MFD']['flow']['links'][0]==[] and singular['0.0']['MFD']['flow']['area_retained']==101*DX**2,'all-zero negative control retention')
    g=grid(5); grow={}
    for eps in EPS:
        H=[0.]*25
        for i,row in enumerate(([11.7,11.3,11.1],[9.-eps,10.,9.+eps],[11.2,11.6,11.4]),1): H[i*5+1:i*5+4]=row
        row={m:compare(H,g['adj'],g['dual'],g['boundary'],m) for m in ('D8','MFD')}
        row['raw_initial']=raw_diag(g,H)
        for m in ('D8','MFD'):
            row[m]['raw_coarse']=raw_diag(g,row[m]['coarse']['H'])
            row[m]['raw_fine']=raw_diag(g,row[m]['fine']['H'])
        expected={11,13}
        require({j for j,L,w in row['MFD']['initial']['links'][12]}==expected,'grid center two slopes')
        grow[str(eps)]=row
        check_time()
    continuity={m:[] for m in ('D8','MFD')}
    for eps in (1e-2,1e-4,1e-6):
        for m in ('D8','MFD'):
            pos=grow[str(eps)][m]; neg=grow[str(-eps)][m]
            a=pos['initial']['A']; b_=neg['initial']['A']; z=pos['coarse']['H']; w=neg['coarse']['H']
            continuity[m].append(dict(eps=eps,Amax_over_total=max(abs(x-y) for x,y in zip(a,b_))/pos['initial']['area_input'],zmax=max(abs(x-y) for x,y in zip(z,w)),
                receiver_pos=[j for j,L,v in pos['initial']['links'][12]],receiver_neg=[j for j,L,v in neg['initial']['links'][12]]))
    c=continuity['MFD']
    continuity_pass=all(c[i][k]<=.1*c[i-1][k]+1e-14 for i in (1,2) for k in ('Amax_over_total','zmax'))
    require(all(x['receiver_pos']==[11] and x['receiver_neg']==[13] for x in continuity['D8']),'actual grid D8 switch')
    time_rows=[]; hard_time_all=True; no_worse=True
    for group,rows in (('fork',frows),('grid',grow)):
        for eps,row in rows.items():
            a=row['D8']; b_=row['MFD']; hard=a['hard_time_pass'] and b_['hard_time_pass']
            worse=[key for key in a['timestep_metrics'] if b_['timestep_metrics'][key]>a['timestep_metrics'][key]+1e-12]
            hard_time_all &= hard; no_worse &= not worse
            time_rows.append(dict(fixture=group,eps=float(eps),D8=a['timestep_metrics'],MFD=b_['timestep_metrics'],hard_both=hard,MFD_worse=worse))
    q,r=20.,10.; area=101*DX**2; lam=K*80.*area**M/DX
    full=solve(q,[r],[lam]); half=solve(solve(q,[r],[lam/2]),[r],[lam/2])
    require(abs(full-(r+(q-r)/(1+lam)))<=1e-14 and abs(half-(r+(q-r)/(1+lam/2)**2))<=1e-14,'scalar exact timestep reference')
    # Positive slopes are smooth only away from all-zero denominator, proven negative control above.
    return dict(status='LIMITED_UNIT_PASS' if continuity_pass and hard_time_all and no_worse else 'HOLD',algebra_ledger_all_pass=True,grid_nondegenerate_continuity_pass=continuity_pass,hard_time_all_pass=hard_time_all,MFD_all_time_metrics_no_worse=no_worse,
        known_zero_gradient_discontinuity=True,scalar_timestep=dict(lambda80=lam,full=full,half_twice=half,abs_difference=abs(full-half)),fork_weight_bound=fork_bound,one_positive_vanish=vanish_weights,grid_continuity=continuity,all_time_rows=time_rows,
        analytic_fork_definition=dict(adj=adj,mass=mass,boundary=b,external_area=extra),fork=frows,negative_singular=singular,zero_crossing=vanish,
        actual_grid_geometry=g,grid=grow,elapsed_s=time.monotonic()-start)
def main():
    pre=preflight(); check_time(); save('preflight.json',pre)
    print('PREFLIGHT PASS',flush=True)
    unit=fixture(); check_time(); save('evidence.json',unit)
    print(json.dumps({k:unit[k] for k in ('status','algebra_ledger_all_pass','grid_nondegenerate_continuity_pass','hard_time_all_pass','MFD_all_time_metrics_no_worse','known_zero_gradient_discontinuity','scalar_timestep','fork_weight_bound','one_positive_vanish','grid_continuity','all_time_rows','elapsed_s')},allow_nan=False),flush=True)
if __name__=='__main__':
    try: main()
    except Exception as e:
        try: save('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-start))
        except Exception: pass
        raise
