"""Frozen one-shot T2 predeclared independent numeric-only terrain experiment."""
from pathlib import Path
import hashlib,json, subprocess,time, resource, numpy as np
from scipy.ndimage import gaussian_filter
out=Path(__file__).resolve().parent
root=out.parent
sha=lambda b:hashlib.sha256(b).hexdigest()
raw=root/'H0.npy';meta=json.loads((root/'H0.json').read_text());base_file=sha(raw.read_bytes())
H=np.load(raw,allow_pickle=False);data=sha(H.tobytes(order='C'));assert H.shape==(256,256) and H.dtype==np.dtype('float64') and np.isfinite(H).all()
assert base_file=='10db77ba6c0984b5837512416946a5681e09de9df88e08291b0544f8f4202792' and data=='b9b776969813535a6b62e145582db09a010e14227265e41cc2c97cd6dc173045'
assert meta['file_sha256']==base_file and meta['data_sha256']==data and meta['cell_step_m']==8000/255
src=out/'probe_t2.cpp'; exe=out/'probe_t2'; c0=time.monotonic();subprocess.run(['g++','-O3','-fno-fast-math','-std=c++17',str(src),'-o',str(exe)],check=True);compile_s=time.monotonic()-c0

def run():
 t=time.monotonic();p=subprocess.run([str(exe)],input=H.tobytes(order='C'),capture_output=True,check=True,timeout=20);elapsed=time.monotonic()-t
 r=np.frombuffer(p.stdout,dtype=np.float64);assert len(r)==3*H.size
 return r.reshape(3,*H.shape),json.loads(p.stderr),elapsed
X,passes,seconds=run();Y,passes2,seconds2=run();H2,A0,A2=X;D=H-H2;ca=meta['cell_step_m']**2
edge=np.zeros(H.shape,dtype=bool);edge[[0,-1],:]=True;edge[:,[0,-1]]=True
ridge=(A0<=4*ca)&(H>gaussian_filter(H,6.,mode='nearest'))
low0=gaussian_filter(H,8.,mode='nearest');low2=gaussian_filter(H2,8.,mode='nearest');lo_rms=float(np.sqrt(np.mean((low2-low0)**2)));relief_err=float(abs(np.ptp(low2)-np.ptp(low0))/np.ptp(low0));ridge_frac=float(np.mean(D[ridge]<=.25))
removed=float(D.sum()*ca);ex=float(sum(k['exported_m3'] for k in passes));reld=abs(removed-ex)/max(abs(removed),abs(ex),1.)
max_step=max(k['budget_relative_error'] for k in passes);max_area=max(k['area_relative_error'] for k in passes);branch=sum(k['eroded_confluences'] for k in passes)
dirs=np.sum([k['eroded_direction_counts'] for k in passes],axis=0);max_dir=float(dirs.max()/max(dirs.sum(),1))
rss_parent=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;rss_children=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss # compiler included; only interpretation limit
checks=dict(finite=bool(np.isfinite(H2).all()),boundary_exact=bool(np.array_equal(H[edge],H2[edge])),deterministic=bool(X.tobytes()==Y.tobytes() and passes==passes2),cut_only=bool(np.min(D)>=-1e-12),max_25m=bool(np.max(D)<=25+1e-10),routing_area_1e_minus_10=max_area<=1e-10,each_sediment_1e_minus_6=max_step<=1e-6,cumulative_sediment_1e_minus_6=reld<=1e-6,ridge_99percent_under_025m=bool(ridge_frac>=.99),coarse_rms_under_8m=lo_rms<=8.,coarse_relief_under_3pct=relief_err<=.03,at_least_one_eroded_confluence=branch>=1,runtime_2s=seconds<=2.)
np.save(out/'H2.npy',H2,allow_pickle=False);np.savez_compressed(out/'diagnostic_fields.npz',A0_m2=A0,A2_m2=A2,incision_m=D)
evidence=dict(status='numeric PASS; art/production HOLD' if all(checks.values()) else 'numeric HOLD; no retuning/render',H0_file_sha256=base_file,H0_data_sha256=data,H2_file_sha256=sha((out/'H2.npy').read_bytes()),H2_data_sha256=sha(H2.tobytes()),source_sha256=sha(src.read_bytes()),parameters_ours=dict(iterations=10,m=.5,n=1.,coefficient_m_per_iteration=20.,area_scale_m2=1e6,area_gate_min_m2=25000.,area_gate_max_m2=100000.,max_cut_m_per_iteration=2.5,drop_cap=.35,grid_step_m=meta['cell_step_m'],rain_uniform_sample_control_area_m2=ca,discrete_domain_area_m2=H.size*ca,no_wrap=True,no_deposition=True,fixed_boundary=True),notes=['Routing fill is diagnostic only; never changes real terrain. Detachment limited with all removed volume transported on routing DAG to open border sinks; no sediment-load feedback, physical times, measured region rates, or actual water visualization.', 'Uniform sample control area dx² weights all samples including edge; discrete rain support area differs from exact 8km square by half-cell border convention. No claim actual regional rain or mass. Source slope from unfilled H; physical uphill/level route not carved. Priority order+index tie deterministic D8; directional bias reported, no D∞ claim.', 'C++ internal binary output includes H2, initial A0 and final A2; compile outside algorithm timer. Parent process resource children peak includes compiler, not a valid isolated generation RSS; generation RSS to be measured separately without rerunning physics if OS record available.', 'Art not rendered or assessed. No DEM/model photo copied. No production/main changes.'],references=['https://doi.org/10.1016/j.cageo.2013.04.024','https://digitalcommons.usu.edu/cee_facpub/2507/','https://sseh.uchicago.edu/doc/Whipple_and_Tucker_1999.pdf','https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2001JB000162'],checks=checks,pass_evidence=passes,ridge_cells=int(ridge.sum()),ridge_fraction_under_025m=ridge_frac,coarse_sigma8_rms_m=lo_rms,coarse_relief_difference_fraction=relief_err,removed_m3=removed,exported_m3=ex,cumulative_budget_relative=reld,initial_area_max_m2=float(A0.max()),final_area_max_m2=float(A2.max()),max_all_erosion_direction_fraction=max_dir,eroded_confluence_events=branch,incision_stats_m=dict(max=float(D.max()),mean=float(D.mean()),p99=float(np.percentile(D,99)),nonzero_cells=int(np.count_nonzero(D>0))),H2_range_m=[float(H2.min()),float(H2.max())],compile_s=compile_s,generation_wall_s=seconds,deterministic_repeat_s=seconds2,parent_peak_rss_KiB=rss_parent,children_peak_rss_KiB_compiler_included=rss_children)
assert sha(raw.read_bytes())==base_file
(out/'evidence.json').write_text(json.dumps(evidence,indent=2,allow_nan=False)+'\n')
print(json.dumps({k:evidence[k] for k in ['status','H2_data_sha256','checks','ridge_fraction_under_025m','coarse_sigma8_rms_m','coarse_relief_difference_fraction','removed_m3','exported_m3','cumulative_budget_relative','eroded_confluence_events','incision_stats_m','generation_wall_s','deterministic_repeat_s','max_all_erosion_direction_fraction','parent_peak_rss_KiB']},indent=2))
