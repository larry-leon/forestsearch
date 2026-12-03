"""Independent one-level reproduction of historical reference quantities."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtri
from gaussian import factors,normals,rule,kernel

def main(pop,banks,out):
    lib=kernel(banks/'moments.so'); records=[]
    for k in [-1,0,1]:
        z=np.load(pop/f'pop_{k}.npz'); beta=z['beta'];V=z['V']
        load,rem,full=factors(V);se=np.sqrt(np.diag(V));c=ndtri(.95)*se[:6]
        for r in range(8):
            seed=394082+(k+1)*10000+r*8
            x=np.ascontiguousarray(beta+normals(15,full.shape[1],seed)@full.T)
            Z=normals(11,6,seed+1); nodes=np.ascontiguousarray(np.column_stack((Z@load.T,Z)))
            blank=np.empty((0,12));a=np.full((len(x),2,12),np.nan)
            lib.six_integrate(len(x),0,len(Z),20,x,blank,nodes,c,load,rem,se,a)
            h=rule(x[:,:6],c);i=np.where(h>=0)[0]; w=h[i]; error=x[i,w]-beta[w]
            vals=[(h==-1).mean()*100,*[(h==j).mean()*100 for j in [0,1,4]],
                  np.mean(np.array([60,100,340,300,80,260])[w]),error.mean(),
                  (error-a[i,0,0]).mean(),(error<=ndtri(.95)*se[w]).mean()*100,
                  ((error-a[i,0,0])<=ndtri(.95)*a[i,0,1]).mean()*100]
            records.append([k,r,*vals])
    cols=['none','g1','g2','g5','size','bias_raw','bias_mr','naive_lower','original_ij_lower']
    raw=pd.DataFrame(records,columns=['k','rep',*cols]);raw.to_csv(out/'historical_scrambles.csv',index=False)
    supplied=np.array([[4.71,12.32,39.59,41.66,89.8,.159,-.006,88.66,99.80],
                       [30.64,27.77,23.05,10.34,103.2,.313,.072,81.15,99.74],
                       [12.10,69.64,7.36,6.91,75.6,.187,-.001,89.08,99.83]])
    rows=[]
    for k,d in raw.groupby('k'):
        for j,v in enumerate(cols):
            a=d[v].mean();old=supplied[int(k)+1,j]
            rows.append([k,v,old,a,d[v].sem(),a-old])
    pd.DataFrame(rows,columns=['k','quantity','reported','reproduced','rqmc_se','difference']).to_csv(out/'historical_checks.csv',index=False)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
