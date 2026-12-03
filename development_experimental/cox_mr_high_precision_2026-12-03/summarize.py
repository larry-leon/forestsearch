"""Pair fitted results to archived intervals only after all inference has returned."""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

out, prior = map(Path, sys.argv[1:3])
def read(name):
    return pd.read_csv(out / name)
def save(frame,name):
    frame.to_csv(out/name,index=False)
status=read('status.csv')
assert len(status)==90 and status.pid.nunique()==90 and (status.status=='ok').all()
high=read('intervals.csv')
old=pd.read_csv(prior/'results/trial_method_results.csv')
keys=['design','trial_id','target','method']
points=['estimate_mr','ij_se']
ends=['lower_95','upper_95','lower_95_two_sided','upper_95_two_sided']
fields=points+ends
d=high.merge(old[keys+fields+['truth_log_hr','selected_index','estimate_naive','model_se']],on=keys,suffixes=('','_small'),validate='one_to_one')
assert len(d)==900 and d.groupby(['design','target','method']).size().eq(30).all()
t=read('timing.csv').merge(status,on=['design','trial_id'],validate='one_to_one')
td=pd.read_csv(prior/'trial_diagnostics.csv')
tc=t.merge(td,on=['design','trial_id'],suffixes=('','_small'),validate='one_to_one')
for a,b in [('winner','observed_selected'),('events','events_small'),('n1','candidate_n1'),('n2','candidate_n2')]:
    assert (tc[a]==tc[b]).all()
assert np.max(np.abs(d.estimate_naive-d.estimate_naive_small))<1.e-12
assert np.max(np.abs(d.model_se-d.model_se_small))<1.e-12
for f in fields:
    d['delta_'+f]=d[f]-d[f+'_small']
for suffix in ['','_small']:
    d['cover_lower'+suffix]=d['lower_95'+suffix]<=d.truth_log_hr
    d['cover_upper'+suffix]=d['upper_95'+suffix]>=d.truth_log_hr
    d['cover_two'+suffix]=(d['lower_95_two_sided'+suffix]<=d.truth_log_hr)&(d['upper_95_two_sided'+suffix]>=d.truth_log_hr)
save(d,'paired_trial_results.csv')
def stats(x):
    return dict(n=len(x),mean=x.mean(),paired_mcse=x.std(ddof=1)/np.sqrt(len(x)),median=x.median(),mean_abs=x.abs().mean(),max_abs=x.abs().max())
summ=[]; coverage=[]; quant=[]
for key,g in d.groupby(['design','target','method']):
    ident=dict(zip(['design','target','method'],key))
    for f in fields:
        summ.append(dict(**ident,quantity=f,**stats(g['delta_'+f])))
    c=dict(**ident,n=len(g))
    for ep in ['lower','upper','two']:
        v=g['cover_'+ep]; c[ep+'_n']=v.sum(); c[ep+'_p']=v.mean(); c[ep+'_mcse']=np.sqrt(v.mean()*(1-v.mean())/len(v))
        c[ep+'_small_n']=g['cover_'+ep+'_small'].sum()
    coverage.append(c)
    if key[-1]=='Nested MR calibrated IJ':
        for f,p in zip(ends,[.95,.05,.975,.025]):
            for _,x in g.iterrows():
                q=(x.estimate_mr-x[f])/x.ij_se
                q0=(x.estimate_mr_small-x[f+'_small'])/x.ij_se_small
                quant.append(dict(design=key[0],target=key[1],trial_id=x.trial_id,p=p,q=q,q_small=q0,delta=q-q0))
q=pd.DataFrame(quant).merge(read('quantiles.csv').rename(columns={'ind':'target'}),on=['design','trial_id','target','p'],validate='one_to_one')
assert len(q)==720 and np.max(np.abs(q.q-q['values']))<1e-12
save(q,'paired_quantiles.csv')
save(pd.DataFrame([dict(design=k[0],target=k[1],p=k[2],**stats(v.delta)) for k,v in q.groupby(['design','target','p'])]),'paired_quantile_summary.csv')
save(pd.DataFrame(summ),'paired_change_summary.csv')
save(pd.DataFrame(coverage),'coverage_counts.csv')
tim=[]
for group,g in [('all',t),*t.groupby('design')]:
    for stage in ['prepare','fit','observed','calibration','intervals','elapsed','cpu']:
        tim.append(dict(design=group,stage=stage,n=len(g),mean=g[stage].mean(),median=g[stage].median(),maximum=g[stage].max()))
save(pd.DataFrame(tim),'timing_summary.csv')
s=read('resource_samples.csv')
perf=json.loads((out/'process_totals.json').read_text())
conf=read('run_config.csv').iloc[0]
resources=json.loads((out/'resources.json').read_text())
cpu=t.cpu.sum()
perf.update(map_seconds=conf.map_wall,dataset_cpu_seconds=cpu,average_busy_cores=cpu/conf.map_wall,
            percent_worker_capacity=100*cpu/conf.map_wall/conf.workers,
            percent_affinity=100*cpu/conf.map_wall/len(resources['affinity']),
            elapsed_mean=t.elapsed.mean(),elapsed_median=t.elapsed.median(),elapsed_max=t.elapsed.max(),
            peak_sampled_pss_gib=s.sum_pss.max()/2**30,peak_sampled_rss_gib=s.sum_rss.max()/2**30,
            min_host_available_gib=s.host_available.min()/2**30,
            elapsed_calibration_share=t.calibration.sum()/t.elapsed.sum(),
            max_sample_gap=s.elapsed.diff().max(),active_workers=int(conf.unique_pids))
(out/'performance.json').write_text(json.dumps(perf,indent=2))
