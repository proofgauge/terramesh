from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import json,hashlib,importlib.util,time,resource,traceback
P=Path(__file__).resolve().parent;OR=P.parent/'terramesh-t6-raster-spill-fixture-private-20261225'/'raster_spill_unit.py';OR_SHA='f66b900b3641c5ddc064fd663e19f5990a724ad691762e2b86c965989bcc3cb3'

def req(c,msg):
 if not c:raise ValueError(msg)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gh(g):return hashlib.sha256(json.dumps(g,separators=(',',':')).encode()).hexdigest()
def grid(n,vals,bg=8):return tuple(tuple(vals.get((x,y),bg) for x in range(n)) for y in range(n))
def fixtures():
 old=grid(9,{(3,4):0,(5,4):1,(4,4):4,(2,4):6,(1,4):6,(0,4):6});expanded=grid(9,{(3,4):0,(5,4):1,(4,4):4,(2,4):6,(1,4):6,(0,4):6,(6,6):2,(7,6):3,(6,5):5})
 req(gh(old)=='befd69327301aff6e352a083cf2783c86c5813ad42e67eebd98cb2fc38fe35d4','old fixture hash');req(gh(expanded)=='bddc4f334cca5cdcca78d15bfe4902a136ffe254508c150930f1ce02eada117b','expanded fixture hash')
 off=grid(5,{(1,2):0,(2,1):0},9);same=grid(5,{(1,1):0,(2,2):0},9)
 a={(2,3):0,(3,2):1,(4,4):2,(3,3):4};multi=grid(7,a|{(3,y):6 for y in (4,5,6)});external=grid(7,a|{(3,y):4 for y in (4,5,6)})
 dual=grid(7,{(2,y):0 for y in (2,3,4)}|{(4,y):1 for y in (2,3,4)}|{(3,2):4,(3,4):4,(4,5):6,(4,6):6})
 return dict(original=old,expanded=expanded,opposite_diagonal=off,true_diagonal=same,multiway=multi,multiway_external=external,double_saddle_flat_minima=dual)
def hv(g,p):return g[p[1]][p[0]]
def boundary(g,p):return p[0] in (0,len(g)-1) or p[1] in (0,len(g)-1)
def topo(g):
 n=len(g);pts=tuple((x,y) for y in range(n) for x in range(n));nbr={p:tuple(q for dx,dy in ((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)) for q in [(p[0]+dx,p[1]+dy)] if 0<=q[0]<n and 0<=q[1]<n) for p in pts};tris=[]
 for y in range(n-1):
  for x in range(n-1):tris.extend((((x,y),(x+1,y),(x+1,y+1)),((x,y),(x+1,y+1),(x,y+1))))
 req(all(v in nbr[u] for t in tris for u,v in combinations(t,2)),'mesh incidence');return pts,nbr,tuple(tris)
class DSU:
 def __init__(self):self.p={};self.rank={}
 def add(self,x):req(x not in self.p,'duplicate activation');self.p[x]=x;self.rank[x]=0
 def find(self,x):
  while self.p[x]!=x:self.p[x]=self.p[self.p[x]];x=self.p[x]
  return x
 def join(self,x,y):
  a,b=self.find(x),self.find(y)
  if a==b:return
  if self.rank[a]<self.rank[b]:a,b=b,a
  self.p[b]=a
  if self.rank[a]==self.rank[b]:self.rank[a]+=1
 def snap(self):
  d=defaultdict(set)
  for p in self.p:d[self.find(p)].add(p)
  return tuple(sorted((frozenset(x) for x in d.values()),key=lambda z:sorted(z)))
def label(g,c):return min(c,key=lambda p:(hv(g,p),p))
def closed(g,c):return not any(boundary(g,p) for p in c)
def triangle_positive(g,t,L):
 a,b,c=map(F,sorted(hv(g,p) for p in t));area=F(1,2)
 if L<=a:return F(0)
 if L>=c:return area*((L-c)+((c-a)+(c-b))/3)
 den=c-a;u=(L-a)/den;f=(b-a)/den
 if L<=b:return area*den*u**3/(3*f)
 q=(L-b)/(c-b)
 return area*den*(f*f/3+(1-f)*(f*q+(1-f)*q*q*(1-q/3)))
def vols(g,tris,groups,L):
 own={v:i for i,C in enumerate(groups) for v in C};v=[F(0)]*len(groups)
 for t in tris:
  # Every wet vertex belongs to one strict PL component; min vertex ties are actual edges.
  wet={own[p] for p in t if p in own};req(len(wet)<=1,'triangle assigned to two components');a=triangle_positive(g,t,L);req(a>=0,'negative exact volume')
  if wet:req(a>0,'positive wet component zero volume');v[next(iter(wet))]+=a
  else:req(a==0,'dry triangle positive volume')
 return {label(g,c):x for c,x in zip(groups,v)}
def normal_groups(x):return tuple(sorted((frozenset(y) for y in x),key=lambda z:sorted(z)))
def event(g,L,before,after):
 out=[]
 for C in after:
  par=[p for p in before if p<=C];inside=[p for p in par if closed(g,p)];tags=tuple(sorted(label(g,p) for p in inside));ext=not closed(g,C);birth=not par and not ext;merge=len(inside)>1;spill=ext and bool(inside)
  if birth or merge or spill:out.append(dict(level=int(L),birth=label(g,C) if birth else None,merge=tags if merge else None,spill=tags if spill else None,new_equal_vertices=tuple(sorted(p for p in C if hv(g,p)==L))))
 return out

def exact_run(g,oracle,reverse):
 pts,adj,tris=topo(g);od=oracle.graph(g);req(all(set(adj[p])==od[p] for p in pts),'independent actual edge-set mismatch');levels=sorted(set(hv(g,p) for p in pts));queries=sorted(set(map(F,levels))|{F(a+b,2) for a,b in zip(levels,levels[1:])}|{F(4)});d=DSU();ev=[];states={};tested=0;seen=set()
 for L in queries:
  # all lower levels precede L in queries; never activate level-L vertices until strict checks
  before=d.snap();ref=normal_groups(oracle.components(g,od,L,True,reverse));req(before==ref,f'strict BFS disagreement {L}');vp=vols(g,tris,before,L);ov=oracle.volumes(g,L);req(vp=={k:r['pl'] for k,r in ov.items()},f'exact volume disagreement {L}');tested+=len(tris)
  new=sorted((p for p in pts if hv(g,p)==L),reverse=reverse)
  for p in new:d.add(p);seen.add(p)
  for p in new:
   for q in sorted(adj[p],reverse=reverse):
    if q in d.p:d.join(p,q)
  after=d.snap();req(after==normal_groups(oracle.components(g,od,L,False,reverse)),f'nonstrict BFS disagreement {L}');ev.extend(event(g,L,before,after));states[str(L)]=dict(before=before,after=after,volume=vp)
 req(len(seen)==len(pts),'activation incomplete');req(ev==oracle.extraction(g,reverse=reverse),'independent events mismatch');return dict(events=ev,states=states,triangle_comparisons=tested,vertices=len(pts),edges=sum(map(len,adj.values()))//2,triangles=len(tris))
def route_ambiguity(g,run,start,expected_targets,expected_ext,expect_hold):
 pts,adj,tris=topo(g);state=run['states']['4'];roots={label(g,C):C for C in state['before']};src=roots[start];owner={v:k for k,C in roots.items() for v in C};eq={p for p in pts if hv(g,p)==4};front=sorted({p for x in src for p in adj[x] if p in eq});seen=set(front);targets=set();external=False
 while front:
  x=front.pop();external|=boundary(g,x)
  for y in adj[x]:
   if y in eq and y not in seen:seen.add(y);front.append(y)
   if y in owner and owner[y]!=start:
    r=owner[y]
    if closed(g,roots[r]):targets.add(r)
    else:external=True
 req(targets==set(expected_targets) and external==expected_ext,'actual plateau spill connectivity');caps=state['volume'];eps=F(1,10**6);req(all(caps[p]>eps for p in targets),'siblings are not genuinely underfilled');partial_input=caps[start]+eps;hold=(len(targets)>1 or (external and bool(targets)));req(hold==expect_hold,'ambiguity classification');return dict(source=start,actual_plateau_vertices=sorted(seen),reachable_closed_targets=sorted(targets),external=external,source_cap_m3=caps[start],sibling_caps_m3={str(k):caps[k] for k in targets},input_m3=partial_input,overflow_m3=eps,status='HOLD_AMBIGUOUS_PARTIAL_SPILL' if hold else 'ONE_RECEIVER_DESTINATION_ONLY_NO_EVENT_SOLVED')
def enc(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,(list,tuple)):return [enc(y) for y in x]
 if isinstance(x,(set,frozenset)):return [enc(y) for y in sorted(x)]
 if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
 return x

def main():
 start=time.monotonic();rows={};failure=None
 try:
  req(sha(OR)==OR_SHA,'oracle sha mismatch');sp=importlib.util.spec_from_file_location('quality_oracle',OR);o=importlib.util.module_from_spec(sp);sp.loader.exec_module(o);gr=fixtures()
  for name,g in gr.items():
   pre=gh(g);f=exact_run(g,o,False);r=exact_run(g,o,True);req(f==r,'reverse order mismatch '+name);req(pre==gh(g),'fixture altered');f['sha256']=pre;f['reverse_order_exact']=True;rows[name]=f;print(name,'events',len(f['events']),'exact triangle comparisons',2*f['triangle_comparisons'],flush=True)
  o0=rows['original']['states'];req(o0['4']['volume'][(3,4)]==F(13,9) and o0['4']['volume'][(5,4)]==F(39,49) and o0['6']['volume'][(3,4)]==F(9805,1176),'old original capacity')
  e0=rows['expanded']['states'];req(e0['4']['volume'][(3,4)]==F(13,9) and e0['4']['volume'][(5,4)]==F(183,196) and e0['5']['volume'][(3,4)]==F(141305,28224) and e0['5']['volume'][(6,6)]==F(447,200) and e0['6']['volume'][(3,4)]==F(3599189,264600),'old expanded capacity')
  for name,expect in [('opposite_diagonal',[2,2,1]),('true_diagonal',[1,2,1])]:
   g=gr[name];v=[len(o.components(g,o.graph(g,k),4,True)) for k in ('PL','D4','D8')];req(v==expect and len(rows[name]['states']['4']['before'])==expect[0],'phantom diagonal');rows[name]['PL_D4_D8_at4']=v
  for name in ('multiway','multiway_external'):
   r=rows[name];q=[e for e in r['events'] if e['level']==4 and e['merge'] is not None];req(len(q)==1 and set(q[0]['merge'])=={(2,3),(3,2),(4,4)},'3-way merge');req(bool(q[0]['spill'])==(name=='multiway_external'),'simultaneous exterior')
   r['ambiguity']=route_ambiguity(gr[name],r,(2,3),[(3,2),(4,4)],name=='multiway_external',True)
  r=rows['double_saddle_flat_minima'];q=[e for e in r['events'] if e['level']==4 and e['merge'] is not None];req(len(q)==1 and set(q[0]['new_equal_vertices'])=={(3,2),(3,4)},'same-level double saddle merge grouped');req([len(c) for c in r['states']['4']['before']]==[3,3],'flat minima separate');r['ambiguity']=route_ambiguity(gr['double_saddle_flat_minima'],r,(2,2),[(4,2)],False,False)
 except Exception as e:failure=str(e);traceback.print_exc()
 out=dict(status='PASS_SMALL_PL_DSU_EXACT_WITH_EXPECTED_BRANCH_HOLDS' if failure is None else 'HOLD_FAILURE',failure=failure,oracle_sha256=sha(OR),source_sha256=sha(Path(__file__)),rows=rows,fixture_count=len(rows),actual_triangle_level_comparisons=sum(2*x['triangle_comparisons'] for x in rows.values()),wall_s=time.monotonic()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,actual_terrain=False,event_solver=False,rendered=False)
 with (P/'actual.json').open('x') as fh:json.dump(enc(out),fh,indent=2,allow_nan=False);fh.write('\n')
 print(out['status'],'actual fixtures',len(rows),'time',out['wall_s'],'RSS',out['peak_rss_kib']);return 0 if failure is None else 1
if __name__=='__main__':raise SystemExit(main())
