from pathlib import Path
import json,hashlib,time,resource,math,statistics
import numpy as np
P=Path(__file__).resolve().parent;SRC=P.parent/'terramesh-judea-dem-reference-private-20261225'/'spectral-statistics.json';N=1024;M=N*N;DX=8000/255;SEED=20261225
EXPECTED_HASH='6275dbc0d6da03286659346d65696d80c74c0ee95bdd9d2ca1833968fb20bfc7'
EXPECTED_COUNTS=[4,148,608,2436,9724,38924,155600,615982,225105]
EXPECTED_E=[281.55847720183726,475.81011092325093,957.967773998707,427.32725291988936,270.16927956747094,100.54294429493564,12.46384170092718,.5506327892160007,.010899929015401233]
EXPECTED_BETA=[0,-1.160333806105843,-2.1822489833060605,-2.9520579993383764,-3.0641872689735052,-4.218724790961487,-5.754875506175848,-6.13166976321403,-5.636314174671155]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def req(b,m):
 if not b:raise ValueError(m)
def pl(h,x,y):
 a=np.arange(640,dtype=np.float64)-192;a*=DX;i=int(np.searchsorted(a,x,side='right'))-1;j=int(np.searchsorted(a,y,side='right'))-1
 req(0<=i<639 and 0<=j<639,'camera outside');u=(x-a[i])/(a[i+1]-a[i]);v=(y-a[j])/(a[j+1]-a[j]);z0,z1,z2,z3=h[j,i],h[j,i+1],h[j+1,i+1],h[j+1,i];return z0+(z1-z0)*u+(z2-z1)*v if v<=u else z0+(z2-z3)*u+(z3-z0)*v

def main():
 start=time.perf_counter();req(sha(SRC)==EXPECTED_HASH,'source aggregate hash');r=list(json.loads(SRC.read_text()).values());req(len(r)==3,'source windows');b=r[0]['bands'];edges=[a['freq_per_m'][0] for a in b]+[b[-1]['freq_per_m'][1]]
 e=np.array([statistics.median([x['bands'][i]['variance_m2'] for x in r]) for i in range(9)]);rms=statistics.median([x['detrended_height_RMS'] for x in r]);g=statistics.median([math.hypot(*x['planar_slope_xy']) for x in r]);scale=rms**2/float(sum(e));tar=e*scale
 f=[1/(256*DX)]+[math.sqrt(a['freq_per_m'][0]*min(a['freq_per_m'][1],math.sqrt(.5)/DX)) for a in b[1:]];D=[v/a['modes'] for v,a in zip(e,b)];beta=[0.]
 for k in range(1,9):
  lo=max(1,k-1);hi=min(8,k+1);beta.append((math.log(D[hi])-math.log(D[lo]))/(math.log(f[hi])-math.log(f[lo])))
 req(np.allclose(tar,EXPECTED_E,rtol=1e-13,atol=0) and np.allclose(beta,EXPECTED_BETA,rtol=1e-13,atol=0),'predeclared spectral constants');req(g==.0394787855246879,'fixed trend')
 k=np.fft.fftfreq(N,DX);freq=np.hypot(k[:,None],k[None,:]);amp=np.zeros((N,N));band_masks=[];counts=[]
 for i in range(9):
  m=(freq>=max(edges[i],1/(256*DX)))&(freq<edges[i+1]);count=int(m.sum());counts.append(count);req(count==EXPECTED_COUNTS[i],f'band {i} count')
  w=(freq[m]/f[i])**beta[i];amp[m]=M*np.sqrt(tar[i]*w/np.sum(w));band_masks.append(m)
 req(amp[0,0]==0 and not np.any(amp[freq<1/(256*DX)]),'unsupported mode');req(np.isfinite(amp).all(),'finite amplitudes')
 ids=np.arange(M,dtype=np.int64)
 partner=((-(ids//N))%N)*N+((-(ids%N))%N);a=amp.ravel();req(np.array_equal(a,a[partner]),'conjugate amplitudes');canonical=np.flatnonzero((ids<partner)&(a>0));selfids=np.flatnonzero((ids==partner)&(a>0));rng=np.random.Generator(np.random.PCG64(SEED));theta=rng.uniform(0.,2*np.pi,len(canonical));coeff=np.zeros(M,np.complex128);coeff[canonical]=a[canonical]*(np.cos(theta)+1j*np.sin(theta));coeff[partner[canonical]]=np.conj(coeff[canonical]);coeff[selfids]=a[selfids]*(2*rng.integers(0,2,len(selfids))-1);req(np.array_equal(coeff,np.conj(coeff[partner])),'exact conjugacy');req(coeff[0]==0,'DC');self_count=len(selfids);pair_count=len(canonical);del ids,partner,a,amp,canonical,selfids,theta
 y=np.fft.ifft2(coeff.reshape(N,N));imag=float(np.max(abs(y.imag)));req(imag<=1e-10,'real inverse');r0=y.real.copy();del y,coeff;regen=np.fft.fft2(r0);power=(abs(regen)/M)**2;recovered=np.array([float(power[m].sum()) for m in band_masks]);error=float(np.max(abs(recovered-tar)/tar));req(error<=1e-11,'actual recovered spectral powers');req(abs(float(r0.std())-rms)<=1e-9,'parent RMS');dc=float(r0.mean());req(abs(dc)<=1e-10,'parent DC');del freq,power,band_masks,regen
 h=np.ascontiguousarray(r0[192:832,192:832]);del r0;xy=(np.arange(640,dtype=np.float64)-192)*DX;h+=g*xy[:,None];anchor=55.23241362517157-pl(h,4000.,600.);h+=anchor;req(abs(pl(h,4000.,600.)-55.23241362517157)<=1e-10 and np.isfinite(h).all(),'fixed datum');elapsed=time.perf_counter()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
 with (P/'actual'/'initial.npy').open('xb') as ff:np.save(ff,h,allow_pickle=False)
 out=dict(scope='one initial-only source aggregate statistical surrogate; no erosion/physical claim',source_aggregate_sha256=EXPECTED_HASH,source_sha256=sha(Path(__file__)),seed=SEED,parent_n=N,dx_m=DX,crop=[192,832],inner_crop=[192,448],wide_crop=[128,512],xy_formula='(index−192)*dx',trend_g=g,prior_median_RMS=rms,prior_scale=scale,prior_band_energy=tar.tolist(),prior_beta=beta,band_counts=counts,canonical_pairs=pair_count,self_conjugate_modes=self_count,actual_parent_energy=recovered.tolist(),parent_relative_error=error,parent_imaginary_max_m=imag,parent_dc_m=dc,datum_shift_m=float(anchor),actual_initial_sha256=sha(P/'actual'/'initial.npy'),height_data_sha256=hashlib.sha256(h.tobytes()).hexdigest(),shape=list(h.shape),minmax_m=[float(h.min()),float(h.max())],generation_wall_s=elapsed,peak_rss_kib=rss,generation_gate=bool(elapsed<=5. and rss<=262144),new_geometry_only=True,source_raw_read=False,eroded=False,rendered=False)
 with (P/'actual'/'generation.json').open('x') as ff:json.dump(out,ff,indent=2,allow_nan=False);ff.write('\n')
 print('generation',out['actual_initial_sha256'],elapsed,'s, RSS KiB',rss,'band error',error,'range',out['minmax_m'],flush=True)
if __name__=='__main__':main()
