"""Single W1 protected corridor; full 65² field forbidden unless all gates pass."""
from pathlib import Path
from fractions import Fraction
import math, json, hashlib, time
import numpy as np
START=time.monotonic();OUT=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
N=65;D=8000./255.;S=.042;MU=.002;J=(30,32);SEED=20261225;PAT=(1,1,0,1,1)
NB=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1))
render=OUT.parent/'terramesh-judea-controlled-20261225'/'render_frozen.py';assert sha(render.read_bytes())=='0fcced1a602fc9d200bf2555bf1a928cacf2959082105dc22c753b671bd3ecb8'
def neigh(p):return tuple((p[0]+dy,p[1]+dx) for dy,dx in NB if 0<=p[0]+dy<N and 0<=p[1]+dx<N)
def edge_length(p,q):return D*math.hypot(p[0]-q[0],p[1]-q[1])
# Exact prescribed graph topology, numeric arc bed; no real terrain data.
bed={(0,32):0.};parent={};segments=[];arm_info={}
for row in range(1,J[0]+1):
 q=(row,32);p=(row-1,32);bed[q]=bed[p]+S*edge_length(q,p);parent[q]=p;segments.append((p,q));arm_info[q]='trunk'
for sign in (-1,1):
 p=J
 for k in range(30):
  q=(p[0]+1,p[1]+sign*PAT[k%len(PAT)]);assert q not in bed
  bed[q]=bed[p]+S*edge_length(q,p);parent[q]=p;segments.append((p,q));arm_info[q]='left' if sign==-1 else 'right';p=q
assert len(bed)==91 and len(parent)==90 and len(segments)==90
nodes=set(bed);graph_edges={frozenset((q,p)) for q,p in parent.items()}
near_edges={frozenset((q,p)) for q in nodes for p in neigh(q) if p in nodes}
graph_extra=[sorted(e) for e in near_edges-graph_edges];graph_missing=[sorted(e) for e in graph_edges-near_edges]
pre_channel=[];offbounds={}
for i,p in parent.items():
 si=(bed[i]-bed[p])/edge_length(i,p)
 for k in neigh(i):
  if k==p:continue
  bound=bed[i]-(si-MU)*edge_length(i,k)
  if k in bed:
   sk=(bed[i]-bed[k])/edge_length(i,k);pre_channel.append({'donor':i,'intended':p,'competing_channel':k,'margin':si-sk,'pass':si-sk>MU})
  else:offbounds.setdefault(k,[]).append((i,bound))
channel_prepass=not graph_extra and not graph_missing and all(v['pass'] for v in pre_channel)
base={'plan_sha256':sha((OUT/'PLAN.md').read_bytes()),'source_sha256':sha(Path(__file__).read_bytes()),'renderer_source_sha256':sha(render.read_bytes()),'seed_unused':SEED,'grid_concept_only':[N,N], 'dx_m':D,'grade':S,'strict_margin':MU,'pattern':list(PAT),'nodes':len(bed),'edges':len(parent),'extra_channel_adjacencies':graph_extra,'missing_channel_adjacencies':graph_missing,'planned_channel_neighbor_checks':pre_channel,'planned_channel_prepass':bool(channel_prepass),'full_grid_generated':False,'rendered':False,'changed_existing':False}
if not channel_prepass:
 base['status']='HOLD_PLANNED_GRAPH_INFEASIBLE_NO_FIELD'
 (OUT/'preflight-evidence.json').write_text(json.dumps(base,indent=2)+'\n');print(json.dumps({k:v for k,v in base.items() if k!='planned_channel_neighbor_checks'},indent=2));raise SystemExit(0)
# Corridor only. All required nonedge-midpoint corners are already in this union.
points=sorted(nodes|{k for q in nodes for k in neigh(q)});assert len(points)<N*N//4
ix={p:i for i,p in enumerate(points)};Q=np.asarray(points,dtype=np.float64)*D
A=np.asarray([p for p,q in segments],dtype=np.float64)*D;B=np.asarray([q for p,q in segments],dtype=np.float64)*D;E=B-A
hA=np.array([bed[p] for p,q in segments]);hB=np.array([bed[q] for p,q in segments]);L2=np.einsum('ij,ij->i',E,E)
V=Q[:,None,:]-A[None,:,:];t=np.clip(np.einsum('nki,ki->nk',V,E)/L2[None,:],0.,1.)
dist=np.linalg.norm(V-t[:,:,None]*E[None,:,:],axis=2)
P=1.4*(-np.expm1(-((dist/25.)**2)))+.14*(np.sqrt(dist*dist+35.**2)-35.)
Z=hA[None,:]+(hB-hA)[None,:]*t+P
winner=np.argmin(Z,axis=1);val64=Z[np.arange(len(points)),winner];val32=val64.astype(np.float32)
assert np.isfinite(val64).all() and np.isfinite(val32).all()
H={'f64':{p:float(val64[i]) for i,p in enumerate(points)},'f32':{p:float(val32[i]) for i,p in enumerate(points)}}
# Full stored corridor table, with intended arc beds and source edge winner.
field=[]
for q in points:
 i=ix[q];w=int(winner[i]);a,z=segments[w];entry={'row_col':q,'height_f64_m':float(val64[i]),'height_f32_m':float(val32[i]),'active_segment':w,'active_edge_endpoints':[a,z],'active_projection_t':float(t[i,w]),'active_crossfall_distance_m':float(dist[i,w]),'protected':q in bed}
 if q in bed:
  entry['intended_bed_m']=float(bed[q]);entry['f64_error_m']=float(val64[i]-bed[q]);entry['f32_error_vs_cast_bed_m']=float(np.float64(val32[i])-np.float64(np.float32(bed[q])))
 if q in offbounds:
  bnd=max(z[1] for z in offbounds[q]);entry['offchannel_minimum_from_planned_neighbors_m']=bnd;entry['planned_bound_slack_f64_m']=entry['height_f64_m']-bnd;entry['planned_bound_slack_f32_m']=entry['height_f32_m']-bnd
 field.append(entry)
prot64=[x for x in field if x['protected'] and abs(x['f64_error_m'])>1e-10];prot32=[x for x in field if x['protected'] and np.float32(x['height_f32_m']).tobytes()!=np.float32(x['intended_bed_m']).tobytes()]
# No geometric constraint repair. Compare every actual slope at each donor.
checks={};receiver_summary={};pl={};pl_summary={}
for prec,h in H.items():
 rows=[];bad=[];all_margins=[];actual_lower_bounds=[];pl_rows=[];pl_bad=[];pl_existing_bad=[]
 for i,p in parent.items():
  di=p[0]-i[0];dj=p[1]-i[1];s=(h[i]-h[p])/edge_length(i,p);neighbors=[];others=[]
  for k in neigh(i):
   ss=(h[i]-h[k])/edge_length(i,k)
   row={'neighbor':k,'is_intended':k==p,'height_m':h[k],'slope':ss,'channel':k in bed}
   if k!=p:
    margin=s-ss;bound=h[i]-(s-MU)*edge_length(i,k);slack=h[k]-bound
    row.update({'margin':margin,'required_min_height_m':bound,'height_slack_m':slack,'strict_margin_pass':margin>MU and abs(margin-MU)>1e-12})
    others.append(row);all_margins.append(margin)
    if k not in bed:actual_lower_bounds.append(slack)
   neighbors.append(row)
  best=max(neighbors,key=lambda q:q['slope']);valid=s>0 and all(q['strict_margin_pass'] for q in others)
  r={'donor':i,'arm':arm_info[i],'intended':p,'intended_slope':s,'actual_steepest_neighbor':best['neighbor'] if best['slope']>0 else None,'actual_steepest_slope':max(0.,best['slope']),'min_margin':min(q['margin'] for q in others),'margin_pass':valid,'all_neighbors':neighbors};rows.append(r)
  if not valid:bad.append(r)
  fi=Fraction.from_float(h[i]);fp=Fraction.from_float(h[p])
  if di*dj<0:
   u=(i[0],p[1]);v=(p[0],i[1]);assert u in h and v in h
   # exact f64/f32 stored dyadics; midpoint interpolates actual a-c PL edge.
   mid=(Fraction.from_float(h[u])+Fraction.from_float(h[v]))/2
   up=fi-mid;down=mid-fp;ok=up>0 and down>0
   q={'donor':i,'intended':p,'off_corners':[u,v],'height_i_m':h[i],'height_p_m':h[p],'height_u_m':h[u],'height_v_m':h[v],'midpoint_exact_rational':str(mid),'midpoint_m':float(mid),'i_minus_mid_exact':str(up),'mid_minus_p_exact':str(down),'i_minus_mid_m':float(up),'mid_minus_p_m':float(down),'strict_monotone_pass':bool(ok)};pl_rows.append(q)
   if not ok:pl_bad.append(q)
  elif fi<=fp:pl_existing_bad.append({'donor':i,'intended':p,'height_i_m':h[i],'height_p_m':h[p]})
 checks[prec]=rows;receiver_summary[prec]={'checked_donors':len(rows),'failed_donors':len(bad),'failed_competing_neighbor_inequalities':sum(not o['strict_margin_pass'] for r in rows for o in r['all_neighbors'] if not o['is_intended']),'nonpositive_intended_slopes':sum(r['intended_slope']<=0 for r in rows),'actual_winner_differs':sum(r['actual_steepest_neighbor']!=r['intended'] for r in rows),'min_margin':min(all_margins),'max_margin':max(all_margins),'min_actual_offchannel_height_slack_m':min(actual_lower_bounds),'min_abs_tolerance_distance':min(abs(v-MU) for v in all_margins),'failed_donor_examples':[{'donor':r['donor'],'intended':r['intended'],'min_margin':r['min_margin'],'actual_winner':r['actual_steepest_neighbor']} for r in bad[:12]]}
 pl[prec]=pl_rows;pl_summary[prec]={'missing_diagonal_checked':len(pl_rows),'missing_diagonal_failed':len(pl_bad),'existing_edge_nonpositive':len(pl_existing_bad),'min_i_minus_mid_m':min(r['i_minus_mid_m'] for r in pl_rows),'min_mid_minus_p_m':min(r['mid_minus_p_m'] for r in pl_rows),'max_midpoint_overshoot_above_donor_m':max(max(0.,-r['i_minus_mid_m']) for r in pl_rows),'max_midpoint_undershoot_below_receiver_m':max(max(0.,-r['mid_minus_p_m']) for r in pl_rows),'failed_examples':pl_bad[:8],'existing_bad_examples':pl_existing_bad[:8]}
# Any failure means no full terrain and no repair. Preserve every corridor result.
gate=not prot64 and not prot32 and all(r['failed_donors']==0 for r in receiver_summary.values()) and all(r['missing_diagonal_failed']==0 and r['existing_edge_nonpositive']==0 for r in pl_summary.values())
base.update({'status':'PREFLIGHT_PASS_FULL_GRID_NOT_YET_GENERATED' if gate else 'HOLD_PREFLIGHT_NO_FULL_GRID_NO_REPAIR','protected_corridor_points':len(points),'fraction_of_conceptual_grid_evaluated':len(points)/(N*N),'protected_height_fail_f64':len(prot64),'protected_height_fail_f32':len(prot32),'protected_max_abs_f64_bed_error_m':max(abs(x['f64_error_m']) for x in field if x['protected']),'protected_max_abs_f32_bed_error_m':max(abs(x['f32_error_vs_cast_bed_m']) for x in field if x['protected']),'protected_f64_failure_examples':prot64[:12],'protected_f32_failure_examples':prot32[:12],'all_preflight_receiver_summary':receiver_summary,'all_preflight_pl_summary':pl_summary,'corridor_field_table':field,'all_receiver_tables':checks,'all_missing_diagonal_midpoint_tables':pl,'gate_pass':bool(gate),'wall_s':time.monotonic()-START})
(OUT/'preflight-evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n')
summary={k:v for k,v in base.items() if k not in ['planned_channel_neighbor_checks','corridor_field_table','all_receiver_tables','all_missing_diagonal_midpoint_tables','protected_f64_failure_examples','protected_f32_failure_examples']}
print(json.dumps(summary,indent=2,allow_nan=False),flush=True)
