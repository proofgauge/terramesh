"""Synthetic crop/parent accumulation and actual five-edge branch tests, no terrain."""
import hashlib,json,pathlib,numpy as np
from crop_graph import mask_crop,area_weights,parent_inside_weights,accumulate,confluences
p=pathlib.Path(__file__).resolve().parent;sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest();r=np.array([2,3,4,4,5,6,-1,2,3]);o=np.array([6,5,4,2,3,0,1,7,8]);a=accumulate(r,o,np.ones(9,int));b=accumulate(r,o,np.array([0,0,1,1,1,1,1,0,0]));assert a[2]==a[3]==3 and b[2]==b[3]==1 and a[4]==7 and b[4]==3
n=13;id=lambda r,c:r*n+c;R=np.full(n*n,-1,int);A=[id(i,6) for i in range(1,7)];B=[id(6,i) for i in range(1,7)];C=[id(i,6) for i in range(6,12)]
for L in (A,B,C):
 for x,y in zip(L,L[1:]):R[x]=y
acc=np.ones(n*n,int)*10;strh=np.ones(n*n,int);strh[id(6,6)]=2;active=np.ones(n*n,bool);strict=mask_crop(n,0,0,13,True);cnt,v=confluences(R,acc,strh,strict,active,n);assert cnt==1 and len(v)==1 and len(v[0]['arms'][0])==6 and len(v[0]['outgoing'])==6
strict[A[0]]=False;assert len(confluences(R,acc,strh,strict,active,n)[1])==0
strict=mask_crop(n,0,0,13,True);strict[C[-1]]=False;assert len(confluences(R,acc,strh,strict,active,n)[1])==0
spec=json.loads((p/'spec.json').read_text());ms=[mask_crop(257,r,c,65,True) for r,c in spec['crops'].values()];assert all(m.sum()==3969 for m in ms) and np.max(np.sum(ms,axis=0))==1
for pl in (False,True):assert area_weights(65,pl).sum()==(6 if pl else 4)*64**2 and parent_inside_weights(257,96,96,65,pl).sum()==area_weights(65,pl).sum()
out=dict(status='PASS_SYNTHETIC_CROP_GRAPH_ONLY',crop_graph_sha256=sha(p/'crop_graph.py'),selftest_sha256=sha(pathlib.Path(__file__)),same_parent_A_global=a.tolist(),same_parent_A_inside=b.tolist(),threshold2_global_arms=True,threshold2_inside_arms=False,actual_five_edge_branch_positive=True,outside_arm_negative=True,outside_outgoing_negative=True,five_fixed_crop_interiors_no_overlap=True,area_weights_exact=True,real_terrain_generated=False)
(p/'crop-selftest.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
