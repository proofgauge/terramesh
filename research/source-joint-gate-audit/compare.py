from pathlib import Path
import json,numpy as np,hashlib
p=Path(__file__).resolve().parent;base=p.parent
paths=[base/'terramesh-local-scale-diagnostic-private-20261225/evidence.json',base/'terramesh-source-pl-local-scale-private-20261225/evidence.json',base/'terramesh-w4-nonperiodic-ribbons-private-20261225/source-spectral-65.json']
d,pl,sp=[json.loads(x.read_text()) for x in paths]
windows={}
for r,v in d['source'].items():
 for ij,w in v['aggregate_windows'].items():windows[(r,*map(int,ij.split(',')))]={'d':w}
for x in pl['windows']:windows[(x['region'],x['row'],x['col'])]['pl']=x
for x in sp['window_statistics']:windows[(x['region'],x['row'],x['col'])]['sp']=x
assert len(windows)==27 and all(set(v)=={'d','pl','sp'} for v in windows.values())
gkeys=['relief_m','slope_med_deg','slope_p90_deg','lap_p10_per_m','lap_p90_per_m','r5_m','r16_m']
def between(x,a,b):return a<=x<=b
def qs(a,p=1,q=3):return a[p],a[q]
def screen(v):
 d0=v['d'];p0=v['pl'];s0=v['sp'];g={}
 for k in gkeys:g[k]=between(d0[k],*qs(d['summary'][k]['source_min_p10_median_p90_max']))
 g['spectral_RMS']=between(s0['rms'],*qs(sp['rms_p0_p10_p50_p90_p100']))
 for i in range(2,7):g[f'PSD{i}']=between(s0['bands_m2'][i],sp['bandpower_p10_p50_p90_m2'][0][i],sp['bandpower_p10_p50_p90_m2'][2][i])
 hyd={}
 for k in ('density025','density1'):hyd['D8_'+k]=between(d0[k],*qs(d['summary'][k]['source_min_p10_median_p90_max']))
 for t in ('250000','1000000'):hyd['PL_'+t]=between(p0['conditioned']['streams'][t]['density_km_km2'],*qs(pl['summary'][t+'_density_km_km2']))
 hyd['D8_branches']=1<=d0['branches025']<=2
 hyd['PL_branches']=1<=p0['conditioned']['streams']['250000']['branches']<=2
 st={}
 for k in ('fill_fraction','mean_fill_m','max_fill_m'):st['D8_'+k]=d0[k]<=d['summary'][k]['source_min_p10_median_p90_max'][3]
 st['PL_fill_fraction']=p0['fill_fraction']<=pl['summary']['fill_fraction'][3]
 st['PL_mean']=p0['dual_mean_depth_not_true_PL_volume']<=.015303701162338257
 st['PL_max']=p0['max_depth']<=3.4386352539062504
 for k in ('NS','EW','same_sign_diag','opposite_sign_diag'):st['PL_direction_'+k]=between(p0['conditioned']['streams']['250000']['length_fractions'][k],*qs(pl['summary']['250000_'+k]['q']))
 return g,hyd,st
rows=[]
for k,v in sorted(windows.items()):
 a,b,c=screen(v);rows.append({'region':k[0],'row':k[1],'col':k[2],'shape':a,'flow':b,'storage_direction':c,'pass_shape':all(a.values()),'pass_shape_flow':all(a.values()) and all(b.values()),'pass_subset':all(a.values()) and all(b.values()) and all(c.values()),'failed_total':sum(not q for group in (a,b,c) for q in group.values())})
sumry={'N':len(rows),'shape_count':len(rows[0]['shape']),'flow_count':len(rows[0]['flow']),'storage_direction_count':len(rows[0]['storage_direction']),'pass_shape':sum(r['pass_shape'] for r in rows),'pass_shape_flow':sum(r['pass_shape_flow'] for r in rows),'pass_subset':sum(r['pass_subset'] for r in rows),'failed_count_dist':np.quantile([r['failed_total'] for r in rows],[0,.1,.5,.9,1]).tolist(),'all_individual_pass':{k:sum(row[grp][k] for row in rows) for grp in ('shape','flow','storage_direction') for k in rows[0][grp]}}
out={'scope':'in-sample quantile intersection audit; partial existing screen, no gate changed; actual D8 direction/crosssection omitted','source_hashes':[hashlib.sha256(x.read_bytes()).hexdigest() for x in paths],'summary':sumry,'rows':rows}
(p/'evidence.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(sumry,indent=2))
