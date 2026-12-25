"""Independent accepted-trace replay and graph-only shape audit; no height construction."""
import numpy as np,math,json,csv,hashlib,time,resource
from pathlib import Path
from collections import deque
P=Path('actual');N=65;M=N*N;ROOTS=(16,48);D=8000/255;UNITS=24576;SCALE=1<<40
OFF=((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1))
def req(b,s):
 if not b:raise ValueError(s)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def l2(i,j):
 dx=j%N-i%N;dy=j//N-i//N;req((dx,dy) in OFF,'nonmesh edge');return dx*dx+dy*dy
w=[0]*M
for y in range(N-1):
 for x in range(N-1):
  a=y*N+x;b=a+1;c=b+N;d=a+N
  for i in (a,b,c,a,c,d):w[i]+=1
req(sum(w)==UNITS,'area weights')
B=[]
for k in range(2*UNITS+1):
 n=k<<80;p=math.isqrt(n);B.append((p,p+(p*p!=n)))
def term(a,i,j):return (0,0) if j<0 else B[a*l2(i,j)]
def evaluate(r):
 a=w[:];g=[0]*M;order=[]
 for i,j in enumerate(r):
  if j>=0:l2(i,j);g[j]+=1
  else:req(i in ROOTS,'unexpected root')
 req(all(r[i]==-1 for i in ROOTS),'fixed roots');q=deque(i for i in range(M) if g[i]==0)
 while q:
  i=q.popleft();order.append(i);j=r[i]
  if j>=0:
   a[j]+=a[i];g[j]-=1
   if g[j]==0:q.append(j)
 req(len(order)==M,'cycle');root=[-1]*M
 for i in reversed(order):root[i]=i if r[i]<0 else root[r[i]]
 req(all(x in ROOTS for x in root),'root identity');req(sum(a[i] for i in ROOTS)==UNITS,'root area sum');e=[term(ar,i,j) for i,(ar,j) in enumerate(zip(a,r))];return a,root,sum(x[0] for x in e),sum(x[1] for x in e)
def path(r,i):
 out=[]
 while i>=0:
  out.append(i);req(len(out)<=M,'cycle path');i=r[i]
 return out
def rootok(a):return all(UNITS<=4*a[i]<=3*UNITS for i in ROOTS) and sum(a[i] for i in ROOTS)==UNITS
def load(p):
 x=np.fromfile(p,dtype='<i4');req(x.shape==(M,),p.name+' shape');return list(map(int,x))
def threshold(a,t):return a*8000**2>=t*6*255**2

def main():
 start=time.monotonic();log=[json.loads(x) for x in (P/'steps.jsonl').read_text().splitlines()];req(log[-1]['finished'] and log[-1]['proposals']==270400,'full graph run');r=load(P/'initial-receiver.bin');final=load(P/'final-receiver.bin');arfinal=load(P/'final-area-units.bin');a,root,elo,ehi=evaluate(r);req(rootok(a) and [a[i] for i in ROOTS]==log[0]['initial_root_areas'],'initial root');req((elo,ehi)==(int(log[0]['initial_energy_lo']),int(log[0]['initial_energy_hi'])),'initial energy');initial_lo,initial_hi=elo,ehi;accepted=0;last=0;min_cert=None
 with (P/'accepted.csv').open() as f:
  for row in csv.DictReader(f):
   k,i,old,j,ai,dl,dh,margin,el,eh,r0,r1=[int(row[q]) for q in ('proposal','node','old','new','donor_area','delta_lo','delta_hi','margin','energy_lo','energy_hi','root0','root1')];req(last<k<=270400 and i not in ROOTS and r[i]==old and old!=j and a[i]==ai,'trace correspondence');last=k;l2(i,j);po=path(r,old);pn=path(r,j);req(i not in pn,'trace cycle');ro,rn=po[-1],pn[-1];
   while po and pn and po[-1]==pn[-1]:po.pop();pn.pop()
   oldterms=[term(a[i],i,old)]+[term(a[v],v,r[v]) for v in po+pn];newterms=[term(a[i],i,j)]+[term(a[v]-ai,v,r[v]) for v in po]+[term(a[v]+ai,v,r[v]) for v in pn]
   ol=sum(x[0] for x in oldterms);oh=sum(x[1] for x in oldterms);nl=sum(x[0] for x in newterms);nh=sum(x[1] for x in newterms);expected_margin=(ehi+999999999999)//1000000000000
   req((dl,dh,margin)==(nl-oh,nh-ol,expected_margin) and dh<-margin,'exact strict delta proof');min_cert=-dh-margin if min_cert is None else min(min_cert,-dh-margin);r[i]=j
   for v in po:a[v]-=ai
   for v in pn:a[v]+=ai
   elo+=nl-ol;ehi+=nh-oh;req((elo,ehi,a[ROOTS[0]],a[ROOTS[1]])==(el,eh,r0,r1) and rootok(a),'accepted root/energy');accepted+=1
 ar,root,lo,hi=evaluate(final);req(r==final and a==ar==arfinal and (elo,ehi)==(lo,hi)==(int(log[-1]['final_energy_lo']),int(log[-1]['final_energy_hi'])),'final graph replay');req(accepted==log[-1]['accepted'] and accepted>0 and hi<initial_lo,'net decline');req(log[-1]['rejection_counts'][-1]==accepted and sum(log[-1]['rejection_counts'])==270400,'proposal ledger');req(len([x for x in log if x.get('checkpoint')])==270400//4096,'checkpoints')
 den=[];sh={};area=D**2*(N-1)**2;selected=None
 for t in (250000,1000000):
  ids=[i for i in range(M) if final[i]>=0 and threshold(a[i],t)];length=D*sum(math.sqrt(l2(i,final[i])) for i in ids);density=length*1000/area;den.append(density);sh[str(t)]={'active_edges':len(ids),'length_m':length,'density':density,'per_root_edges':{str(q):sum(root[i]==q for i in ids) for q in ROOTS}}
  if t==250000:selected=ids
 indeg=[0]*M;pre=[[] for _ in range(M)]
 for i in selected:indeg[final[i]]+=1;pre[final[i]].append(i)
 jun=[i for i in range(M) if indeg[i]>=2];angles=[];segments=[]
 def xy(i):return (i%N,i//N)
 for i in selected:
  if indeg[i]==1:continue
  p=[i];j=final[i]
  while True:
   p.append(j)
   if indeg[j]!=1 or final[j]<0:break
   j=final[j]
  if len(p)>=6:
   L=sum(math.sqrt(l2(x,y)) for x,y in zip(p,p[1:]));a0,b0=xy(p[0]);a1,b1=xy(p[-1]);ch=math.hypot(a1-a0,b1-b0);req(ch>0,'segment chord');segments.append(dict(start=i,end=p[-1],length_m=L*D,sinuosity=L/ch,root=root[i]))
 for j in jun:
  incoming=[];x0,y0=xy(j)
  for i in pre[j]:
   k=i;step=1
   while step<5 and indeg[k]==1:k=pre[k][0];step+=1
   if step==5:x,y=xy(k);incoming.append((x-x0,y-y0))
  k=j;step=0
  while step<5 and final[k]>=0:
   k=final[k];step+=1
   if indeg[k]>1 and step<5:break
  if step<5 or len(incoming)<2:continue
  for i in range(len(incoming)):
   for z in range(i+1,len(incoming)):
    x,y=incoming[i];u,v=incoming[z];c=(x*u+y*v)/(math.hypot(x,y)*math.hypot(u,v));ang=math.degrees(math.acos(min(1.,max(-1.,c))));angles.append(dict(node=j,xy=list(xy(j)),root=root[j],angle_deg=ang))
 qualified={str(q):len({x['node'] for x in angles if x['root']==q}) for q in ROOTS};gates=dict(energy_strict=True,root_area=True,true_edge_acyclic=True,density025=.6832613126859651<=den[0]<=1.1912107318890732,density1=.08459845861894824<=den[1]<=.3727261892016027,confluences=len(jun)==2,qualified_both_roots=all(v>=1 for v in qualified.values()),all_qualified_angles=bool(angles) and all(45<=v['angle_deg']<=114 for v in angles));wall=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;gates['budget']=wall+log[-1]['generator_wall_s']<=60. and rss<=262144
 out=dict(status='PASS_GRAPH_ONLY' if all(gates.values()) else 'HOLD_GRAPH',gates=gates,source_sha256=sha(Path('graph.cpp')),audit_sha256=sha(Path('audit.py')),initial_sha256=sha(P/'initial-receiver.bin'),final_sha256=sha(P/'final-receiver.bin'),accepted_trace_sha256=sha(P/'accepted.csv'),area_sha256=sha(P/'final-area-units.bin'),source_units='nominal projected barycentric integer area',accepted=accepted,proposals=270400,initial_energy_interval=[str(initial_lo),str(initial_hi)],final_energy_interval=[str(lo),str(hi)],min_certified_margin_extra_scaled=str(min_cert),energy_decrease_lower_fraction=(initial_lo-hi)/initial_hi,root_area_units={str(q):a[q] for q in ROOTS},root_area_fraction={str(q):a[q]/UNITS for q in ROOTS},thresholds=sh,confluences=len(jun),confluence_nodes=jun,qualified_by_root=qualified,angles=angles,segments=segments,sinuosity_median=float(np.median([x['sinuosity'] for x in segments])) if segments else None,generator_wall_s=log[-1]['generator_wall_s'],audit_wall_s=wall,peak_rss_kib=rss,graph_only=True,actual_height_generated=False,actual_drained_terrain_claim=False)
 with (P/'evidence.json').open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(out['status'],json.dumps({k:v for k,v in out.items() if k in ['gates','accepted','energy_decrease_lower_fraction','root_area_fraction','thresholds','confluences','qualified_by_root','angles','sinuosity_median','generator_wall_s','audit_wall_s']}),flush=True)
if __name__=='__main__':main()
