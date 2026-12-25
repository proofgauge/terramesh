import hashlib,json,math,pathlib,time
import numpy as np
BASE=pathlib.Path(__file__).resolve().parent; OLD=BASE.parent/'terramesh-measured-nasadem-private-20261225'
G=OLD/'actual'/'geometry.npz'; GLB=OLD/'actual'/'measured.glb'
GSHA='01f4b37d9615b2b65d782d092cb92df354b5d56d9a27155eb5fafb3c9a8c4481'
MSHA='68d9e4f5f39360295e067f3807fde33bd97c6e459d954b055e29d308cccdff2d'
CAMSHA='5a6288b5dacb4d764849dc5143528ed20f714bd22a21cece3f8945d2854d22e9'
RENDERSHA='dbc2d9c9ed1d64691e13105bce6c7042a05eefbd21e70200a982d076b098b19e'
SEED=20261225
SALTS=[0xA92F5D31C8E4B607,0x71C38DEFF4A2B159,0xC53D8F6A19BE2741,0x2F94A30B6DC581E7]
PALETTE=np.array([[.36,.29,.20],[.55,.52,.43],[.25,.19,.13]],dtype=np.float64)
Y=np.array([.2126,.7152,.0722])
t0=time.monotonic()
def require(x,msg):
 if not bool(x):raise ValueError(msg)
def sha(p):return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def save(name,q):
 with (BASE/name).open('x') as f:json.dump(q,f,indent=2,allow_nan=False);f.write('\n')
def uint_hash(ix,iy,salt):
 with np.errstate(over='ignore'):
  z=np.asarray(ix,dtype=np.int64).astype(np.uint64)*np.uint64(0x9E3779B97F4A7C15)
  z^=np.asarray(iy,dtype=np.int64).astype(np.uint64)*np.uint64(0xD1B54A32D192ED03)
  z^=np.uint64(salt)^np.uint64(SEED)
  z+=np.uint64(0x9E3779B97F4A7C15);z=(z^(z>>np.uint64(30)))*np.uint64(0xBF58476D1CE4E5B9)
  z=(z^(z>>np.uint64(27)))*np.uint64(0x94D049BB133111EB); z^=z>>np.uint64(31)
 return (z>>np.uint64(11)).astype(np.float64)*(2./9007199254740992.)-1.
def noise(x,y,scale,angle,salt):
 c=math.cos(math.radians(angle));s=math.sin(math.radians(angle))
 X=(c*x-s*y)/scale; U=(s*x+c*y)/scale
 i=np.floor(X).astype(np.int64);j=np.floor(U).astype(np.int64);a=X-i;b=U-j
 a=a*a*a*(a*(a*6.-15.)+10.);b=b*b*b*(b*(b*6.-15.)+10.)
 q00=uint_hash(i,j,salt);q10=uint_hash(i+1,j,salt);q01=uint_hash(i,j+1,salt);q11=uint_hash(i+1,j+1,salt)
 return (1-b)*((1-a)*q00+a*q10)+b*((1-a)*q01+a*q11)
def ss(lo,hi,x):
 v=np.clip((x-lo)/(hi-lo),0.,1.);return v*v*(3-2*v)
def smooth(a):
 q=np.pad(a,((1,1),(1,1)),mode='edge')
 w=q[:-2,:]+2*q[1:-1,:]+q[2:,:]
 return (w[:,:-2]+2*w[:,1:-1]+w[:,2:])/16.
def main():
 require(sha(G)==GSHA and sha(GLB)==MSHA and sha(OLD/'actual'/'camera-evidence.json')==CAMSHA and sha(OLD/'render.py')==RENDERSHA,'measured inputs immutable')
 synthetic=np.array([-1000.3,-.2,.3,1000.2]); a=noise(synthetic,synthetic[::-1],780.,17.,SALTS[0])
 require(np.array_equal(a,noise(synthetic,synthetic[::-1],780.,17.,SALTS[0])) and np.all((a>=-1.)&(a<=1.)) and not np.array_equal(a,noise(synthetic+1234.5,synthetic[::-1],780.,17.,SALTS[0])),'hash continuity/range')
 with np.load(G,allow_pickle=False) as z:
  W=z['V_world']; F=z['F']; Ng=z['N_glb']; H,J=z['raw_z'].shape
 require((H,J)==(513,609) and len(W)==312417 and len(F)==622592 and np.isfinite(W).all() and np.isfinite(Ng).all(),'exact measured geometry')
 x=W[:,0].astype(float); y=W[:,1].astype(float)
 us=.65*noise(x,y,780.,17.,SALTS[0])+.35*noise(x,y,210.,61.,SALTS[1])
 vs=.70*noise(x,y,470.,-23.,SALTS[2])+.30*noise(x,y,140.,37.,SALTS[3])
 slope=np.degrees(np.arccos(np.clip(Ng[:,1].astype(float),0.,1.))).reshape(H,J)
 e=ss(10.,28.,smooth(slope).ravel()); c=ss(-.35,.45,us); g=ss(-.4,.5,vs)
 wc=.05+.14*c+.26*e*(.35+.65*c); wg=.08+.20*g; ws=1.-wc-wg
 weights=np.column_stack((ws,wc,wg)); require(np.isfinite(weights).all() and np.all(weights>=0.) and np.max(np.abs(weights.sum(axis=1)-1.))<=1e-14,'convex material')
 rgb=(weights@PALETTE).astype('<f4'); require(np.isfinite(rgb).all() and np.all(rgb>=0.) and np.all(rgb<=1.),'finite linear color')
 w64=W.astype(np.float64); areas=np.linalg.norm(np.cross(w64[F[:,1]]-w64[F[:,0]],w64[F[:,2]]-w64[F[:,0]]),axis=1)*.5
 Varea=np.zeros(len(W),dtype=np.float64)
 for col in range(3):np.add.at(Varea,F[:,col],areas/3.)
 require(np.all(Varea>0.),'surface area weights')
 mean=np.sum(rgb.astype(float)*Varea[:,None],axis=0)/np.sum(Varea); mean_a=mean.astype('<f4')
 mean_error=float(np.max(np.abs(mean-mean_a.astype(float))))
 luma=rgb.astype(float)@Y; ym=float(mean@Y); pp=np.quantile(luma,[.01,.1,.5,.9,.99]); Z=luma.reshape(H,J)
 var=float(np.var(Z));require(var>0.,'nonuniform material field')
 xy=W[:,:2].reshape(H,J,2).astype(float)
 pitches=[float(np.median(np.linalg.norm(np.diff(xy,axis=i),axis=2))) for i in (1,0)]
 vario={}
 for k in (1,2,4,8,16,32):
  a=Z[:,k:]-Z[:,:-k]; b=Z[k:,:]-Z[:-k,:]
  vario[str(k)]=dict(EW_m=pitches[0]*k,NS_m=pitches[1]*k,EW_gamma_over_var=float(np.mean(a*a)/2/var),NS_gamma_over_var=float(np.mean(b*b)/2/var))
 # Spectrum is diagnostic on almost regular native grid; do not claim actual metric isotropic samples.
 hz=np.hanning(H)[:,None]*np.hanning(J)[None,:]; ft=np.fft.rfft2((Z-float(np.mean(Z)))*hz)
 fx=np.fft.rfftfreq(J,pitches[0]);fy=np.fft.fftfreq(H,pitches[1]); ff=np.sqrt(fy[:,None]**2+fx[None,:]**2)
 power=np.abs(ft)**2; power[:,1:-1 if J%2==0 else None]*=2
 high=float(power[ff>1/80.].sum()/power.sum())
 corr={}
 for k in (16,32,64,128):
  x1=Z[:,k:].ravel();x0=Z[:,:-k].ravel();y1=Z[k:,:].ravel();y0=Z[:-k,:].ravel()
  corr[str(k)]=[float(np.corrcoef(x1,x0)[0,1]),float(np.corrcoef(y1,y0)[0,1])]
 gates=dict(mean_Y=.26<=ym<=.38,range=float(pp[-1]-pp[0])>=.025,nearest_vario=max(vario['1']['EW_gamma_over_var'],vario['1']['NS_gamma_over_var'])<=.25,hi_spectrum=high<=.15,mean_equal=mean_error<=3e-8)
 with (BASE/'field.npz').open('xb') as f:np.savez(f,rgb_B=rgb,rgb_A_uniform=mean_a,areas=Varea,weights=weights,slope_deg=slope,u=us,v=vs,exposure=e.reshape(H,J))
 fieldsha=sha(BASE/'field.npz');save('FIELD-RECEIPT.json',dict(field_sha256=fieldsha,source_GLBSHA=MSHA,source_geometrySHA=GSHA,source_positions_sha=digest(W),source_faces_sha=digest(F),source_normals_sha=digest(Ng),recorded_before_images=True))
 report=dict(status='PASS' if all(gates.values()) else 'HOLD',gates=gates,weights_min=weights.min(axis=0).tolist(),weights_max=weights.max(axis=0).tolist(),
    weights_surface_area_mean=(np.sum(weights*Varea[:,None],axis=0)/np.sum(Varea)).tolist(),palette_Y=(PALETTE@Y).tolist(),mean_B_linear_RGB=mean.tolist(),A_uniform_f32=mean_a.tolist(),mean_rgb_error=mean_error,
    mean_Y=ym,Y_p01_p10_p50_p90_p99=pp.tolist(),Y_variance=var,variogram=vario,highfreq_shorter_80m_fraction=high,correlation_EW_NS=corr,elapsed_s=time.monotonic()-t0,field_sha256=fieldsha)
 save('field-evidence.json',report);print(json.dumps(report,allow_nan=False),flush=True)
 require(all(gates.values()),'field fixed preflight gate failed')
if __name__=='__main__':
 try:main()
 except Exception as e:
  try:save('failure.json',dict(status='HOLD',error=f'{type(e).__name__}: {e}',elapsed_s=time.monotonic()-t0))
  except Exception:pass
  raise
