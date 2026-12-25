from fractions import Fraction as F
from pathlib import Path
import json,time,hashlib
Z=F(0); CMAX=F(1,100); SREF=F(1,10); PHI=F(7,20)
q=F

def require(x,msg):
 if not x: raise ValueError(msg)
def capacity(w,s):
 require(w>=0 and s>=0,'negative water/adverse route')
 return CMAX*w*min(F(1),s/SREF)
def validate_feed(w,m):
 require(w>=0 and m>=0 and m<=CMAX*w,'invalid incoming water/sediment volume')
def reservoir(w,m,cap):
 validate_feed(w,m);require(cap>=0,'capacity')
 keep=min(w,cap);out=w-keep;out_s=min(m,capacity(out,SREF));dep=m-out_s
 require(dep/(1-PHI)<=keep,'deposition exceeds stored wet volume')
 require(w==keep+out and m==dep+out_s,'local reservoir ledger')
 return dict(w_in=w,s_in=m,capacity=cap,retained=keep,w_out=out,deposited_solid=dep,s_out=out_s,bulk_deposit=dep/(1-PHI))
def serial(name,local):
 rows=[];w=m=Z
 for k,cap in enumerate((F(10),F(6),F(4))):
  a,b=local[k];validate_feed(a,b);r=reservoir(w+a,m+b,cap);rows.append(r);w=r['w_out'];m=r['s_out']
 wi=sum(a for a,b in local);mi=sum(b for a,b in local)
 require(wi==sum(r['retained'] for r in rows)+w,'water total')
 require(mi==sum(r['deposited_solid'] for r in rows)+m,'solid total')
 return dict(name=name,type='serial',local=[[a,b] for a,b in local],rows=rows,water_in=wi,solid_in=mi,water_export=w,solid_export=m)
def nested(name,a,b):
 require(a>=0 and b>=0,'nested water negative')
 c0,c1,cp=F(3),F(5),F(7);r0=min(a,c0);r1=min(b,c1);overflow=a-r0+b-r1
 # At common sibling saddle, surplus must fill any remaining sibling gap before parent volume.
 u=min(overflow,c0-r0);r0+=u;overflow-=u
 u=min(overflow,c1-r1);r1+=u;overflow-=u
 require(overflow==0 or (r0==c0 and r1==c1),'premature parent fill')
 rp=min(overflow,cp);wo=overflow-rp;wi=a+b;si=CMAX*wi;so=capacity(wo,SREF);dep=si-so;wet=r0+r1+rp
 ds=[dep*r/wet if wet else Z for r in (r0,r1,rp)]
 require(wi==wet+wo and si==sum(ds)+so and all(d/(1-PHI)<=r for d,r in zip(ds,(r0,r1,rp))),'nested balance')
 return dict(name=name,type='nested',local_water=[a,b],retained=[r0,r1,rp],deposited_solid=ds,water_in=wi,solid_in=si,water_export=wo,solid_export=so)
def channel(name,w,m,s,stock,area=F(1)):
 validate_feed(w,m);require(stock>=0 and area>0 and s>=0,'negative stock/area/adverse route')
 c=capacity(w,s);dep=max(Z,m-c);gap=max(Z,c-m);es=min(stock,gap);eb=gap-es;out=m+es+eb-dep;new=stock-es+dep
 require(new>=0 and out<=c and m+stock+eb==out+new and m+es+eb==dep+out,'channel solid budget')
 return dict(name=name,type='channel',w=w,m=m,slope=s,stock0=stock,area=area,capacity=c,deposited_solid=dep,entrained_solid=es,bedrock_solid=eb,solid_out=out,stock1=new,bedrock_dz=-eb/area,alluvium_dz=(new-stock)/(area*(1-PHI)),water_out=w)
def reject(name,args):
 try: channel(name,*args)
 except ValueError as e:return dict(name=name,type='negative',rejected=True,reason=str(e))
 raise ValueError('negative accepted: '+name)
def enc(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,list):return [enc(v) for v in x]
 return x

def main():
 t=time.perf_counter();rows=[]
 for n,w in [('underflow',6),('at_saddle',10),('serial_spill14',14),('serial_outlet26',26)]:rows.append(serial(n,[(F(w),CMAX*w),(Z,Z),(Z,Z)]))
 rows.append(serial('serial_confluence',[(F(14),F(14,100)),(F(4),F(4,100)),(Z,Z)]))
 for n,a,b in [('nested_partial',6,0),('nested_merge',12,0),('nested_spill',20,0),('nested_reverse',0,12),('nested_joint',4,8)]:rows.append(nested(n,F(a),F(b)))
 rows += [channel('excess',F(100),F(7,10),F(1,20),Z),channel('deficit',F(100),F(1,10),F(1,20),F(1,4)),channel('dry',Z,Z,F(1,10),F(1,4)),channel('flat',F(100),F(1,10),Z,F(1,4)),reject('adverse',(F(100),Z,F(-1,100),Z)),reject('negative',(F(-1),Z,F(1,10),Z)),reject('no_water_sediment',(Z,F(1,100),F(1,10),Z))]
 out=dict(model='authored event ledger, known depression topology; not physical calibration',phi=str(PHI),capacity_concentration=str(CMAX),slope_reference=str(SREF),rows=rows,wall_s=time.perf_counter()-t,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),geometry_generated=False)
 with Path('actual.json').open('x') as f:json.dump(enc(out),f,indent=2,allow_nan=False);f.write('\n')
 print(len(rows),'actual case rows',out['wall_s'],'s')
if __name__=='__main__':main()
