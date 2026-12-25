"""Independent exact serialized-result comparator. No import of solver."""
from fractions import Fraction as F
from pathlib import Path
import json,hashlib
p=Path('actual.json');j=json.loads(p.read_text());d={r['name']:r for r in j['rows']};assert len(d)==len(j['rows'])==17
s_expect={'underflow':([6,0,0],['3/50','0','0'],0,'0'), 'at_saddle':([10,0,0],['1/10','0','0'],0,'0'), 'serial_spill14':([10,4,0],['1/10','1/25','0'],0,'0'), 'serial_outlet26':([10,6,4],['1/10','3/50','1/25'],6,'3/50'), 'serial_confluence':([10,6,2],['1/10','3/50','1/50'],0,'0')}
for n,(wet,dep,wo,so) in s_expect.items():
 r=d[n];rr=r['rows'];assert [F(x['retained']) for x in rr]==wet and [F(x['deposited_solid']) for x in rr]==list(map(F,dep));assert F(r['water_export'])==wo and F(r['solid_export'])==F(so)
 assert F(r['water_in'])==sum(wet)+wo and F(r['solid_in'])==sum(map(F,dep))+F(so)
 for x in rr:assert F(x['w_in'])==F(x['retained'])+F(x['w_out']) and F(x['s_in'])==F(x['deposited_solid'])+F(x['s_out']) and F(x['bulk_deposit'])==F(x['deposited_solid'])/F(13,20)<=F(x['retained'])
for n,v,wo in [('nested_partial',[3,3,0],0),('nested_merge',[3,5,4],0),('nested_spill',[3,5,7],5),('nested_reverse',[3,5,4],0),('nested_joint',[3,5,4],0)]:
 r=d[n];assert list(map(F,r['retained']))==v and F(r['water_export'])==wo and F(r['solid_export'])==F(wo,100)
 assert list(map(F,r['deposited_solid']))==[F(x,100) for x in v] and F(r['water_in'])==sum(v)+wo and F(r['solid_in'])==F(sum(v)+wo,100)
expect={'excess':['1/2','1/5','0','0','1/2','1/5'],'deficit':['1/2','0','1/4','3/20','1/2','0'],'dry':['0','0','0','0','0','1/4'],'flat':['0','1/10','0','0','0','7/20']}
keys=['capacity','deposited_solid','entrained_solid','bedrock_solid','solid_out','stock1']
for n,v in expect.items():
 r=d[n];assert [F(r[k]) for k in keys]==list(map(F,v));assert F(r['m'])+F(r['stock0'])+F(r['bedrock_solid'])==F(r['solid_out'])+F(r['stock1']);assert F(r['bedrock_dz'])==-F(r['bedrock_solid'])/F(r['area']);assert F(r['alluvium_dz'])==(F(r['stock1'])-F(r['stock0']))/(F(r['area'])*F(13,20))
for n in ['adverse','negative','no_water_sediment']:assert d[n]['rejected'] is True
out=dict(passed=True,actual_rows=17,serial=5,nested=5,channel=4,negative=3,actual_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),exact_fraction_balances=True,scope='analytical static known-graph units only; no landscape or coefficients calibrated')
with Path('independent.json').open('x') as f:json.dump(out,f,indent=2);f.write('\n')
print(out)
