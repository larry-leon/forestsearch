"""Paired integration-resolution checks on identical outer Gaussian states."""
from pathlib import Path
import sys
from collections import defaultdict
import numpy as np
import pandas as pd
from summarize import gaussian,add_scores
out,banks=map(Path,sys.argv[1:])
pop={k:(z['beta'],np.sqrt(np.diag(z['V']))) for k in [-1,0,1] for z in [np.load(out/f'pop_{k}.npz')]}
_,base,_=gaussian(banks,'primary',pop)
key=['k','target','method','rep','id']
cols=['lower_coverage','upper_coverage','two_coverage','lower_two_error','upper_two_error','L1_from_raw','width']
base=add_scores(base,pop).set_index(key)[cols]
rows=[]
for label in ['coarse','fine']:
    _,f,_=gaussian(banks,label,pop);f=add_scores(f,pop).set_index(key)[cols]
    d=f-base.loc[f.index]
    assert len(d)==len(f)
    for (k,t,m),blk in d.groupby(level=['k','target','method']):
        n=blk.groupby(level='rep').count(); a=blk.groupby(level='rep').sum()
        vals=a.sum()/n.sum();unc=(a-n*vals).std()/n.mean()/np.sqrt(len(n))
        for q in cols:rows.append([label,k,t,m,q,vals[q],unc[q],int(n[q].sum())])
pd.DataFrame(rows,columns=['alternative','k','target','method','quantity','alternative_minus_primary','rqmc_se','paired_outer']).to_csv(out/'resolution.csv',index=False)
