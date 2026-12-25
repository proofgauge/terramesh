"""W2 exact opposite-face transverse gradient check on saved W1 corridor only."""
from pathlib import Path
from fractions import Fraction
import json,hashlib,math,time
START=time.monotonic();OUT=Path(__file__).resolve().parent
SRC=OUT.parent/'terramesh-w1-thalweg-fixture-private-20261225'/'preflight-evidence.json'
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=='1be7c6cf2acf61fce2078d8c419085d0d5f15598ebea9f5d03cf275542f13c3a'
e=json.loads(SRC.read_text());assert e['full_grid_generated'] is False;N=65;D=e['dx_m']
rows=e['all_receiver_tables']['f64'];parent={tuple(z['donor']):tuple(z['intended']) for z in rows};assert len(parent)==90
prot={frozenset((i,p)) for i,p in parent.items()};F=e['corridor_field_table'];H={prec:{tuple(z['row_col']):Fraction.from_float(z[f'height_{prec}_m']) for z in F} for prec in ['f64','f32']};assert len(H['f64'])==371
# Coordinates are integer (row,col). Orientation uses x=col, y=row.
def ccell(r,c):return (r,c),(r,c+1),(r+1,c+1),(r+1,c)
def orient(a,b,c):return (b[1]-a[1])*(c[0]-a[0])-(b[0]-a[0])*(c[1]-a[1])
def cell_diag(r,c):
 a,b,cc,d=ccell(r,c);ac=frozenset((a,cc)) in prot;bd=frozenset((b,d)) in prot
 return None if ac and bd else (False if bd else True)
def cell_faces(r,c):
 a,b,cc,d=ccell(r,c);diag=cell_diag(r,c)
 assert diag is not None
 return ((a,b,cc),(a,cc,d)) if diag else ((a,b,d),(b,cc,d))
# Inspect only cells adjacent to a protected edge, not full grid geometry.
local_cells=set();conflicts=[];flips=set();tri_checks=[];side_rows=[];opp_count_fail=[];seen=set()
for i,p in parent.items():
 candidate=[]
 for r in range(min(i[0],p[0])-1,max(i[0],p[0])+1):
  for c in range(min(i[1],p[1])-1,max(i[1],p[1])+1):
   if not(0<=r<N-1 and 0<=c<N-1):continue
   verts=ccell(r,c)
   if i not in verts or p not in verts:continue
   local_cells.add((r,c));diag=cell_diag(r,c)
   if diag is None:conflicts.append((r,c));continue
   if not diag:flips.add((r,c))
   for f in cell_faces(r,c):
    if f not in seen:
     seen.add(f);tri_checks.append({'cell':[r,c],'triangle':f,'projected_double_area_grid_units':orient(*f),'ccw':orient(*f)>0})
    if i in f and p in f:candidate.append(((r,c),f,next(q for q in f if q!=i and q!=p)))
 if len(candidate)!=2:opp_count_fail.append({'edge':[i,p],'face_count':len(candidate),'faces':candidate});continue
 sides=[orient(i,p,q) for _,_,q in candidate];opp=bool(sides[0]*sides[1]<0)
 for (r,c),f,q in candidate:
  u=(p[0]-i[0],p[1]-i[1]);w=(q[0]-i[0],q[1]-i[1]);t=Fraction(u[0]*w[0]+u[1]*w[1],u[0]*u[0]+u[1]*u[1]);d_perp=abs(orient(i,p,q))*D/math.hypot(*u)
  row={'donor':i,'receiver':p,'opposite':q,'cell':[r,c],'triangle':f,'actual_two_faces':True,'opposite_sides':opp,'side_orientation':orient(i,p,q),'projection_t_exact':str(t),'projection_t_in_segment':0<=t<=1,'orthogonal_distance_m':d_perp}
  for prec,h in H.items():
   assert i in h and p in h and q in h
   hz=(1-t)*h[i]+t*h[p];diff=h[q]-hz;slope=float(diff)/d_perp
   row[prec]={'hi_m':float(h[i]),'hp_m':float(h[p]),'hq_m':float(h[q]),'bed_projection_exact':str(hz),'bed_projection_m':float(hz),'transverse_delta_exact':str(diff),'transverse_delta_m':float(diff),'transverse_gradient':slope,'downstream_strict':h[i]>h[p],'transverse_strict':diff>0}
  row['pass']=bool(opp and 0<=t<=1 and all(row[k]['downstream_strict'] and row[k]['transverse_strict'] for k in H))
  side_rows.append(row)
checks={k:{'min_transverse_bed_difference_m':min(r[k]['transverse_delta_m'] for r in side_rows),'max_transverse_bed_difference_m':max(r[k]['transverse_delta_m'] for r in side_rows),'min_transverse_gradient':min(r[k]['transverse_gradient'] for r in side_rows),'max_transverse_gradient':max(r[k]['transverse_gradient'] for r in side_rows),'transverse_nonpositive':sum(not r[k]['transverse_strict'] for r in side_rows),'bed_nonpositive':sum(not r[k]['downstream_strict'] for r in side_rows)} for k in H}
passed=bool(len(side_rows)==180 and len(flips)==24 and not conflicts and not opp_count_fail and all(r['ccw'] for r in tri_checks) and all(r['pass'] for r in side_rows))
base={'status':'W2_CORRIDOR_PASS_FULL_PENDING' if passed else 'HOLD_W2_CORRIDOR_NO_FULL_NO_REPAIR','source_w1_sha256':sha(SRC.read_bytes()),'plan_sha256':sha((OUT/'PLAN.md').read_bytes()),'preflight_source_sha256':sha(Path(__file__).read_bytes()),'corridor_points_read':371,'protected_edges':90,'local_adjacent_cells':len(local_cells),'local_triangle_ccw_checks':len(tri_checks),'flipped_cells':sorted(flips),'conflicting_diag_cells':conflicts,'not_exactly_two_incident_faces':opp_count_fail,'two_face_side_checks':len(side_rows),'failed_side_count':sum(not r['pass'] for r in side_rows),'precisions':checks,'boundary_trunk_edge_two_faces':sum(r['donor']==(1,32) and r['receiver']==(0,32) for r in side_rows)==2,'all_side_checks':side_rows,'all_local_triangle_checks':tri_checks,'pass':passed,'full_generated':False,'rendered':False,'wall_s':time.monotonic()-START}
(OUT/'corridor-evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in base.items() if k not in ['all_side_checks','all_local_triangle_checks','flipped_cells']},indent=2),flush=True)
if not passed:print('failure_samples',json.dumps([r for r in side_rows if not r['pass']][:10],indent=2))
