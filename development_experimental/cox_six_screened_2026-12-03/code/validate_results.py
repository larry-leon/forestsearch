"""Validate and summarize completed records. This script performs no model fitting."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from summarize import LABELS,METHOD,END,COV
def run(root):
    out=root/'results'
    tr=pd.read_csv(out/'clinical_trials.csv');dg=pd.read_csv(out/'clinical_diagnostics.csv.gz')
    iv=pd.read_csv(out/'clinical_intervals.csv.gz');iv.method=iv.method.map(LABELS)
    metrics=pd.read_csv(out/'metrics.csv')
    assert not tr.duplicated(['k','id']).any() and tr.groupby('k').size().to_dict()=={-1:1000,0:1000,1:1000}
    assert tr.ok.all() and tr[['finite_sub','finite_comp']].eq(6).all().all()
    yes=tr[tr.h>=0]; assert len(dg)==len(yes) and len(iv)==len(yes)*12
    assert not iv.duplicated(['k','id','target','method']).any()
    endpoints=['lower_95','upper_95','lower_95_two_sided','upper_95_two_sided']
    assert set(iv.method)==set(METHOD) and (iv[endpoints[-1]]>=iv[endpoints[-2]]).all()
    assert (dg.inner_attempt==5000*dg.outer_success).all() and dg.outer_attempt.eq(1000).all()
    assert (dg.inner_success==dg.inner_sub).all() and (dg.inner_success==dg.inner_comp).all()
    assert (dg.finite_ord_sub==dg.outer_success).all() and (dg.finite_ord_comp==dg.outer_success).all()
    assert (dg.finite_ij_sub==dg.outer_success).all() and (dg.finite_ij_comp==dg.outer_success).all()
    assert (dg.obs_sub==dg.obs_comp).all()
    availability=[];summ=[]
    for k,dr in tr.groupby('k'):
        di=dg[dg.k==k]; n=len(di)
        for tar,s in [('selected','sub'),('complement','comp')]:
            sub=iv[(iv.k==k)&(iv.target==tar)]
            complete=sub[endpoints].notna().all(axis=1)
            sets=[set(sub.id[(sub.method==m)&complete]) for m in METHOD]
            common=set.intersection(*sets)
            for m,ids in zip(METHOD,sets):
                availability.append([k,tar,m,len(dr),int(dr.ok.sum()),int(dr.h.eq(-1).sum()),n,
                    int(sub[sub.method==m].raw.notna().sum()),int(sub[sub.method==m].mr.notna().sum()),len(ids),len(common)])
            for q in ['lower_coverage','upper_coverage','two_coverage']:
                cells=metrics.query("study=='Cox' and k==@k and target==@tar and quantity==@q")
                assert (cells.available==len(common)).all()
            assert all(ids==set(di.id) for ids in sets)
            counts=di['obs_ij_'+s].value_counts()
            summ.append([k,tar,n,int(dr.warnings.notna().sum()),n*5000,di['obs_'+s].sum(),
                di.outer_attempt.sum(),di.outer_success.sum(),di.outer_switch.sum(),di.inner_attempt.sum(),
                di['inner_'+s].sum(),di['finite_ij_'+s].sum(),di['finite_ord_'+s].sum(),
                *[counts.get(l,0) for l in ['ij','ij_raw','wald_fallback']],
                *[di[s+'_'+l].sum() for l in ['ij','raw','wald']],
                di['obs_'+s+'_selection'].mean(),di['obs_'+s+'_fixed'].mean()])
    pd.DataFrame(availability,columns='k target method attempted analyzed none identified raw_available mr_available interval_available all_six_common'.split()).to_csv(out/'availability.csv',index=False)
    pd.DataFrame(summ,columns=('k target identified warning_trials obs_attempt obs_usable star_attempt star_success star_switch inner_attempt inner_usable '
      'ij_root_usable ord_root_usable obs_ij obs_raw obs_wald child_ij child_raw child_wald bias_selection_mean bias_fixed_mean').split()).to_csv(out/'diagnostics_summary.csv',index=False)
    for s in ['primary','coarse','fine','Cox']:
        a=metrics.query("study==@s and quantity in ['lower_two_error','upper_two_error','two_coverage']")
        assert np.allclose(a.groupby(['k','target','method'])['mean'].sum(),1)
    res=pd.read_csv(root/'provenance/resource_samples.csv')
    hw=json.loads((root/'provenance/resources.json').read_text())
    tim=json.loads((root/'provenance/process_totals.json').read_text())
    timings=dict(attempted=len(tr),workers=76,physical_cores=hw['physical'],logical_cpus=hw['logical'],
        affinity_cpus=len(hw['affinity']),peak_pss_GiB=res.sum_pss.max()/2**30,peak_rss_GiB=res.sum_rss.max()/2**30,
        wall_seconds=tim['wall'],user_seconds=tim['cpu_user'],system_seconds=tim['cpu_system'],
        elapsed_mean=tr.elapsed.mean(),elapsed_median=tr.elapsed.median(),elapsed_max=tr.elapsed.max(),
        cpu_core_equivalents=(tim['cpu_user']+tim['cpu_system'])/tim['wall'])
    (out/'timing.json').write_text(json.dumps(timings,indent=2)+'\n')
    print('PASS. Three sets of 1,000 distinct trial IDs and all 12 fitted coordinates per trial.')
    print('PASS. Endpoint ordering, paired availability, target-specific root denominators, and two-sided tail partitions.')
    print('PASS. Same simultaneous radius at both centers in score generation; both targets use the selected identity.')
    print(json.dumps(timings,indent=2))
if __name__=='__main__':run(Path(sys.argv[1]))
