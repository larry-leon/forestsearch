"""Operating characteristics from frozen clinical and Gaussian records."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.special import ndtri

LABELS={'Naive unadjusted':'Unadjusted','Simultaneous':'Simultaneous','MR-shifted simultaneous':'MR-shifted simultaneous',
        'Original normal MR-IJ':'Original IJ','Nested MR calibrated IJ':'Calibrated IJ','Ordinary robust-SE MR':'Calibrated ordinary'}
METHOD=list(LABELS.values())
SIZE=np.array([60,100,340,300,80,260])
END=['L1','U1','L2','U2']
COV=['lower_coverage','upper_coverage','two_coverage','lower_two_error','upper_two_error']
MEAS=['raw','mr','bias_raw','bias_mr',*COV,*END,'width']+[f'{e}_from_{c}' for c in ['raw','mr'] for e in END]
def stats(frame,cols,reference):
    x=frame[cols]
    n=x.count(); avg=x.mean(); summed=x.sum()
    if reference:
        g=x.groupby(frame.rep)
        den=g.count(); num=g.sum()
        err=(num-den*avg).std(ddof=1)/den.mean()/np.sqrt(len(den))
    else:err=x.std(ddof=1)/np.sqrt(n)
    return pd.DataFrame({'quantity':cols,'available':n,'mean':avg,'se':err,'sum':summed}).reset_index(drop=True)

def gaussian(folder,label,pop):
    trials=[]; methods=[]; diag=[]
    for path in sorted(folder.glob(label+'_k*_r*.npz')):
        z=np.load(path);k,rep=int(z['k']),int(z['rep']); h=z['h']; x=z['x']; a=z['results']
        tr=pd.DataFrame(dict(k=k,rep=rep,id=np.arange(len(x)),h=h,ok=True));trials.append(tr)
        keep=np.where(h>=0)[0]; w=h[keep]
        for t,name in enumerate(['selected','complement']):
            coord=w+6*t; raw=x[keep,coord]; mr=raw-a[keep,t,0];ij=a[keep,t,1]
            se=pop[k][1][coord];zero=ndtri(.95); two=ndtri(.975); sl,su,st=z['sim'][t]
            for j,m in enumerate(METHOD):
                center=raw if j<2 else mr
                if j in [0,3]:
                    scale=se if j==0 else ij
                    limits=np.array([center-zero*scale,center+zero*scale,center-two*scale,center+two*scale]).T
                elif j in [1,2]:
                    limits=np.array([center-sl*se,center+su*se,center-st*se,center+st*se]).T
                else:
                    idx=4 if j==4 else 8;scale=ij if j==4 else se
                    limits=center[:,None]-scale[:,None]*a[keep,t,idx:idx+4]
                df=pd.DataFrame(limits,columns=END)
                df=df.assign(k=k,rep=rep,id=keep,h=w,target=name,method=m,raw=raw,mr=mr)
                methods.append(df)
            diag.append(dict(k=k,rep=rep,target=name,identified=len(w),observed_success=a[keep,t,2].mean(),
                             first_success=a[keep,t,3].mean(),outer=len(x),B=int(z['b']),M=int(z['m'])))
    return pd.concat(trials,ignore_index=True),pd.concat(methods,ignore_index=True),pd.DataFrame(diag)

def add_scores(iv,pop):
    iv['truth']=np.nan
    for k,(b,se) in pop.items():
        for t,off in [('selected',0),('complement',6)]:
            keep=(iv.k==k)&(iv.target==t)
            iv.loc[keep,'truth']=b[iv.loc[keep,'h'].to_numpy(dtype=int)+off]
    y=iv.truth
    for center in ['raw','mr']:
        iv['bias_'+center]=iv[center]-y
        for e in END:
            iv[e+'_from_'+center]=(iv[e]-iv[center])*(1 if e[0]=='U' else -1)
    iv['width']=iv.U2-iv.L2
    for c,e,ev in [('lower_coverage','L1',iv.L1<=y),('upper_coverage','U1',iv.U1>=y),
                   ('lower_two_error','L2',iv.L2>y),('upper_two_error','U2',iv.U2<y)]:
        iv[c]=np.where(np.isfinite(iv[e])&np.isfinite(y),ev.astype(float),np.nan)
    iv['two_coverage']=1-iv.lower_two_error-iv.upper_two_error
    assert iv.two_coverage.min()>=0
    return iv
def evaluate(tr,iv,pop,reference):
    iv=add_scores(iv,pop)
    zs=[]; ps=[]; ss=[]
    for keys,d in iv.groupby(['k','target','method'],sort=False):
        z=stats(d,MEAS,reference);z['k'],z['target'],z['method']=keys;zs.append(z)
    for (k,t),d in iv.groupby(['k','target']):
        a=d[d.method==METHOD[5]].set_index(['rep','id'])
        b=d[d.method==METHOD[4]].set_index(['rep','id'])
        assert a.index.equals(b.index)
        cols=COV+END+['width']
        dx=(a[cols]-b[cols]).reset_index()
        z=stats(dx,cols,reference);z['k']=k;z['target']=t
        z['ordinary_only']=[int((dx[c]==1).sum()) if c in COV else np.nan for c in cols]
        z['ij_only']=[int((dx[c]==-1).sum()) if c in COV else np.nan for c in cols];ps.append(z)
        # Original and shifted simultaneous limits use identical radii.
        sim=d[d.method==METHOD[1]].set_index(['rep','id'])
        shift=d[d.method==METHOD[2]].set_index(['rep','id'])
        discrepancy=shift[END].sub(sim[END]).sub(shift.mr-shift.raw,axis=0)
        assert discrepancy.abs().max().max()<1e-11
    for k,d in tr.groupby('k'):
        d=d.copy()
        cols=['none']+['g'+str(i+1) for i in range(6)]
        for i,c in enumerate(cols):d[c]=(d.h==i-1).astype(float)
        d['size']=np.where(d.h.fillna(-1)>=0,SIZE[np.maximum(d.h.fillna(-1).astype(int),0)],np.nan)
        z=stats(d,cols+['size'],reference);z['k']=k;ss.append(z)
    return pd.concat(zs),pd.concat(ps),pd.concat(ss)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('out',type=Path);ap.add_argument('banks',type=Path)
    ap.add_argument('--labels',nargs='+',default=['coarse','primary','fine']);ap.add_argument('--no-clinical',action='store_true')
    args=ap.parse_args();out=args.out
    pop={k:(z['beta'],np.sqrt(np.diag(z['V']))) for k in [-1,0,1] for z in [np.load(out/f'pop_{k}.npz')]}
    complete=[[],[],[]]; diagnostics=[]
    for label in args.labels+([] if args.no_clinical else ['Cox']):
        if label=='Cox':
            tr=pd.read_csv(out/'clinical_trials.csv').assign(rep=0)
            iv=pd.read_csv(out/'clinical_intervals.csv.gz').assign(rep=0)
            iv=iv.rename(columns=dict(zip(['lower_95','upper_95','lower_95_two_sided','upper_95_two_sided'],END)))
            iv.method=iv.method.map(LABELS)
            assert tr.groupby('k').size().eq(1000).all() and iv.method.notna().all()
        else:
            tr,iv,diag=gaussian(args.banks,label,pop)
            diag['study']=label;diagnostics.append(diag)
        for i,x in enumerate(evaluate(tr,iv,pop,label!='Cox')):
            x['study']=label;complete[i].append(x)
    for name,arr in zip(['metrics','paired','selection'],complete):
        pd.concat(arr,ignore_index=True).to_csv(out/(name+'.csv'),index=False)
    pd.concat(diagnostics).to_csv(out/'gaussian_diagnostics.csv',index=False)
if __name__=='__main__':main()
