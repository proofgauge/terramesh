"""Independent tiny finite heightfield fixture: exact continuous PL storage vs dual-cell.
Fixed 9x9 grid, pitch 1m; no terrain synthesis/alteration, no physical dynamics.
"""
from fractions import Fraction as F
from collections import Counter
import itertools,hashlib,json,time,resource
N=9;A=(3,4);B=(5,4);S=(4,4);OUT=(0,4)
GRID=tuple(tuple({A:0,B:1,S:4,(2,4):6,(1,4):6,OUT:6}.get((x,y),8) for x in range(N)) for y in range(N))
FROZEN=json.dumps(GRID,separators=(',',':')).encode()
def h(G,p):return G[p[1]][p[0]]
def boundary(G,p):return 0 in p or len(G)-1 in p
def mesh(G):
 n=len(G);faces=[]
 for y in range(n-1):
  for x in range(n-1):
   a,b,c,d=(x,y),(x+1,y),(x+1,y+1),(x,y+1)
   faces.extend(((a,b,c),(a,c,d)))
 return tuple(faces)
def graph(G,kind='PL'):
 pts=[(x,y) for y in range(len(G)) for x in range(len(G))];D={p:set() for p in pts}
 if kind=='PL':
  for t in mesh(G):
   for a,b in zip(t,t[1:]+t[:1]):D[a].add(b);D[b].add(a)
 else:
  assert kind in ('D4','D8')
  for x,y in pts:
   for dx,dy in ((-1,0),(1,0),(0,-1),(0,1),(-1,-1),(-1,1),(1,-1),(1,1))[:4 if kind=='D4' else 8]:
    if (x+dx,y+dy) in D:D[x,y].add((x+dx,y+dy))
 return D
def components(G,D,level,strict=False,reverse=False):
 P={v for v in D if h(G,v)<level or (not strict and h(G,v)==level)}
 out=[]
 for p in sorted(P,reverse=reverse):
  if p not in P:continue
  q=[p];P.remove(p);C={p}
  while q:
   v=q.pop()
   for u in sorted(D[v],reverse=reverse):
    if u in P:P.remove(u);q.append(u);C.add(u)
  out.append(frozenset(C))
 return sorted(out,key=lambda C:sorted(C))
def component_label(G,C):return tuple(sorted(C,key=lambda v:(h(G,v),v))[:1])
def extraction(G,kind='PL',reverse=False):
 D=graph(G,kind);rows=[]
 for level in sorted({h(G,v) for v in D}):
  before=components(G,D,level,True,reverse);after=components(G,D,level,False,reverse)
  for C in after:
   parents=[Q for Q in before if Q<=C];interior=[Q for Q in parents if not any(boundary(G,p) for p in Q)]
   now_external=any(boundary(G,p) for p in C)
   tags=tuple(sorted(tuple(component_label(G,Q)[0]) for Q in interior))
   born=(not parents and not now_external)
   merged=len(interior)>1
   spilled=now_external and bool(interior)
   if born or merged or spilled:
    rows.append(dict(level=level,birth=component_label(G,C)[0] if born else None,merge=tags if merged else None,spill=tags if spilled else None,
                     new_equal_vertices=tuple(sorted(p for p in C if h(G,p)==level))))
 return rows
def triangle_poly_volume(G,t,L):
 # Actual exact clipped triangle: depth at three vertices, clip d>=0, fan integration.
 poly=[(F(x),F(y),L-F(h(G,(x,y)))) for x,y in t];out=[]
 for p,q in zip(poly,poly[1:]+poly[:1]):
  pin=p[2]>=0;qin=q[2]>=0
  if pin:out.append(p)
  if pin!=qin:
   k=p[2]/(p[2]-q[2]);z=tuple(p[i]+k*(q[i]-p[i]) for i in range(3));assert z[2]==0;out.append(z)
 V=F(0)
 if len(out)<3:return V
 p=out[0]
 for q,r in zip(out[1:-1],out[2:]):
  area=abs((q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]))/2
  V+=area*(p[2]+q[2]+r[2])/3
 return V
def triangle_closed(triple,L):
 a,b,c=map(F,sorted(triple));area=F(1,2)
 if L<=a:return F(0)
 if L>=c:return area*(L-(a+b+c)/3)
 if L<=b:return area*(L-a)**3/(3*(b-a)*(c-a))
 return area*(L-(a+b+c)/3)+area*(c-L)**3/(3*(c-a)*(c-b))
def volumes(G,L):
 D=graph(G);C=components(G,D,L,True);by={p:i for i,c in enumerate(C) for p in c}
 pl=[F(0)]*len(C);dual=[F(0)]*len(C);trip=[Counter() for c in C];closed=[F(0)]*len(C)
 for i,c in enumerate(C):
  for x,y in c:
   w=F(1,2) if x in (0,len(G)-1) else F(1);w*=F(1,2) if y in (0,len(G)-1) else F(1)
   dual[i]+=w*(L-h(G,(x,y)))
 for t in mesh(G):
  wet={by[p] for p in t if p in by}
  # Triangle graph all pairs edges; no distinct positive-wet component inside one triangle.
  assert len(wet)<=1
  q=triangle_poly_volume(G,t,L);z=triangle_closed([h(G,p) for p in t],L);assert q==z and q>=0
  if wet:
   i=next(iter(wet));assert q>0;pl[i]+=q;closed[i]+=z;trip[i][tuple(sorted(h(G,p) for p in t))]+=1
  else:assert q==0
 assert pl==closed
 return {component_label(G,c)[0]:dict(pl=pl[i],dual=dual[i],tri=trip[i],external=any(boundary(G,p) for p in c)) for i,c in enumerate(C)}
# Independent hand-derived counts and exact capacities were predeclared from the fixed grid's six-triangle incidence.
CHILD_A={(0,4,8):2,(0,6,8):2,(0,8,8):2}
CHILD_B={(1,4,8):2,(1,8,8):4}
PARENT=Counter(CHILD_A)+Counter(CHILD_B)+Counter({(4,8,8):2})
CA=F(13,9);CB=F(39,49);MERGE=F(988,441);V5=F(132089,28224);V6=F(9805,1176);INC=F(439,72)
def actual_events(levels):
 # Analytic fixture inversion restricted to predeclared exact levels, not a general continuous solver.
 # Fill from only A before sibling; spill uses water surface head at saddle, no bed elevation raised.
 # Children exact same-height merge volume; root volume includes children, never add them twice.
 capA=levels[4][A]['pl'];capB=levels[4][B]['pl'];maxP=levels[6][A]['pl']
 lookupA={F(0):F(0),levels[2][A]['pl']:F(2),capA:F(4)}
 lookupB={F(0):F(1),levels[2][B]['pl']:F(2),capB:F(4)}
 lookupP={MERGE:F(4),levels[5][A]['pl']:F(5),maxP:F(6)}
 cases=[('underflow_A_h2',F(13,72),F(0),F(2),F(1),None,F(0)),
        ('A_spill_B_h2',CA+F(13,441),F(0),F(4),F(2),None,F(0)),
        ('merge_exact',CA,CB,F(4),F(4),F(4),F(0)),
        ('merged_h5',V5,F(0),F(5),F(5),F(5),F(0)),
        ('outlet_exact',V6,F(0),F(6),F(6),F(6),F(0)),
        ('outlet_overflow',V6+2,F(0),F(6),F(6),F(6),F(2)),
        ('reverse_merge',F(0),V5,F(5),F(5),F(5),F(0))]
 out=[]
 for name,wa,wb,ea,eb,ep,eo in cases:
  ra=min(wa,capA);rb=min(wb,capB);rem=wa+wb-ra-rb
  # Equal saddle lets overflow first occupy sibling residual deficit.
  x=min(rem,capA-ra);ra+=x;rem-=x;x=min(rem,capB-rb);rb+=x;rem-=x
  if ra==capA and rb==capB:
   keep=min(rem,maxP-capA-capB);export=rem-keep;total=ra+rb+keep
   p=lookupP[total];la=lb=p
  else:
   assert rem==0;keep=export=F(0);total=ra+rb;p=None;la=lookupA[ra];lb=lookupB[rb]
  assert (la,lb,p,export)==(ea,eb,ep,eo)
  assert wa+wb==total+export and total<=maxP and (not export or total==maxP)
  os=(wa+wb)/100;so=export/100;kept=total/100;assert os==so+kept
  out.append(dict(name=name,input_m3=str(wa+wb),lake_a_level_m=str(la),lake_b_level_m=str(lb),merged_level_m=None if p is None else str(p),retained_m3=str(total),export_m3=str(export),passive_solid_in=str(os),passive_solid_retained=str(kept),passive_solid_export=str(so)))
 return out
def run():
 t=time.monotonic()
 D=graph(GRID);E=extraction(GRID);R=extraction(GRID,reverse=True);assert E==R
 assert [(r['level'],r['birth'],r['merge'],r['spill']) for r in E]==[(0,A,None,None),(1,B,None,None),(4,None,(A,B),None),(6,None,None,(A,))]
 assert E[2]['new_equal_vertices']==(S,) and E[3]['new_equal_vertices']==((0,4),(1,4),(2,4))
 assert extraction(GRID,'D4')==E and extraction(GRID,'D8')==E
 lev={l:volumes(GRID,F(l)) for l in (2,4,5,6)}
 assert lev[4][A]['tri']==CHILD_A and lev[4][B]['tri']==CHILD_B
 for l in (5,6):assert lev[l][A]['tri']==PARENT
 assert lev[2][A]['pl']==F(13,72) and lev[2][B]['pl']==F(13,441)
 assert lev[4][A]['pl']==CA and lev[4][B]['pl']==CB and CA+CB==MERGE
 assert lev[5][A]['pl']==V5 and lev[6][A]['pl']==V6 and V6-MERGE==INC
 assert lev[4][A]['dual']==4 and lev[4][B]['dual']==3 and lev[6][A]['dual']==13 and lev[6][A]['dual']-7==6
 assert all(not x['external'] for level in lev.values() for x in level.values())
 # At equality level6, strict wet comp has no external; non-strict graph is connected to the boundary.
 assert any(A in c and OUT in c for c in components(GRID,D,6))
 events=actual_events(lev)
 # Opposite-diagonal counterexample: renderer edges do NOT connect two lows under positive-water threshold4;
 # D8 does, because it adds the other diagonal. Same-diagonal positive control.
 def diag_fixture(low):
  return tuple(tuple(0 if (x,y) in low else 9 for x in range(5)) for y in range(5))
 opposite=diag_fixture({(1,2),(2,1)});same=diag_fixture({(1,1),(2,2)})
 def ncomp(g,k):return len(components(g,graph(g,k),4,True))
 assert [ncomp(opposite,k) for k in ('PL','D4','D8')]==[2,2,1]
 assert [ncomp(same,k) for k in ('PL','D4','D8')]==[1,2,1]
 assert json.dumps(GRID,separators=(',',':')).encode()==FROZEN
 print(json.dumps(dict(grid_sha256=hashlib.sha256(FROZEN).hexdigest(),vertices=N*N,triangles=len(mesh(GRID)),graph_edges=sum(map(len,D.values()))//2,birth_merge_spill=E,reverse_batch_exact=True,
   levels={str(l):{str(k):dict(pl=str(v['pl']),dual=str(v['dual']),triples={str(t):c for t,c in v['tri'].items()}) for k,v in z.items()} for l,z in lev.items()},
   child_caps=[str(CA),str(CB)],merged_total_h6=str(V6),parent_increment=str(INC),exact_triangle_level_comparisons=4*len(mesh(GRID)),events=events,diag_ambiguity=dict(opposite=[2,2,1],same=[1,2,1]),geometry_unchanged=True,wall_s=time.monotonic()-t,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2))
