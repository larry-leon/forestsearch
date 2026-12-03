"""Scrambled Sobol integration of the ideal two-term Gaussian MR/IJ functional."""
from pathlib import Path
import argparse, ctypes, time
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
from numpy.ctypeslib import ndpointer
import subprocess
from concurrent.futures import ProcessPoolExecutor

def normals(count,dim,seed):
    return ndtri(qmc.Sobol(dim,scramble=True,seed=seed).random_base2(count))
def rule(x,c):
    eligible=x>=c
    return np.where(eligible.any(axis=1),np.argmax(np.where(eligible,x,-np.inf),axis=1),-1)
def factors(V):
    L=np.linalg.cholesky(V[:6,:6]); C=np.linalg.solve(L,V[:6,6:]).T
    load=np.vstack((L,C)); rem=V[6:,6:]-C@C.T
    eig,P=np.linalg.eigh((rem+rem.T)/2)
    assert eig.min()>-1e-10
    keep=eig>1e-12
    extra=P[:,keep]*np.sqrt(eig[keep])
    E=np.vstack((np.zeros((6,extra.shape[1])),extra))
    assert np.max(abs(load@load.T+E@E.T-V))<1e-11
    return load,np.ascontiguousarray(extra@extra.T),np.column_stack((load,E))
def kernel(path):
    lib=ctypes.CDLL(str(path.resolve())); arr=ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.six_integrate.argtypes=[ctypes.c_int]*4+[arr]*8
    lib.six_moment.argtypes=[arr,ctypes.c_int,arr,arr,ctypes.c_int,arr,arr,arr]
    return lib
def validate(lib,load,rem,c,seed):
    # Moment-match nodes for this unit test so the analytic control variate and
    # naive direct quadrature coincide exactly on the same integration sample.
    z=normals(9,6,seed);z-=z.mean(axis=0)
    z=np.linalg.solve(np.linalg.cholesky(z.T@z/len(z)),z.T).T
    d=z@load.T; nodes=np.ascontiguousarray(np.column_stack((d,z)))
    for x in [c.copy(),c+np.array([.15,-.02,.03,-.2,0,.1])]:
        h=rule(x[None,:],c)[0]; w=rule(x+d[:,:6],c); ok=w>=0
        direct=[]
        for t in range(2):
            idx=t*6
            F=(d[ok,idx+h]+d[np.flatnonzero(ok),idx+w[ok]])
            cov=(z[ok]-z[ok].mean(axis=0)).T@F/len(F)
            freq=np.bincount(w[ok],minlength=6)/sum(ok);freq[h]+=1
            var=cov@cov+(freq@rem@freq if t else 0.)
            direct.append((F.mean(),np.sqrt(var)))
        out=np.zeros(5);lib.six_moment(x,h,c,nodes,len(z),load,rem,out)
        assert np.allclose(out,[direct[0][0],direct[1][0],direct[0][1],direct[1][1],sum(ok)],rtol=1e-11,atol=1e-12)
def run(args,k,rep):
    start=time.monotonic()
    path=args.out/f'{args.label}_k{k}_r{rep}.npz'
    if path.is_file():return
    pop=np.load(args.pop/f'pop_{k}.npz');V=pop['V'];beta=pop['beta']
    load,rem,full=factors(V); se=np.sqrt(np.diag(V)); c=ndtri(.95)*se[:6]
    lib=kernel(args.lib); seed=674910+(k+1)*100000+rep*10
    validate(lib,load,rem,c,seed+6)
    x=np.ascontiguousarray(beta+normals(args.n,full.shape[1],seed)@full.T)
    star=np.ascontiguousarray(normals(args.b,full.shape[1],seed+1)@full.T)
    Z=normals(args.m,6,seed+2)
    nodes=np.ascontiguousarray(np.column_stack((Z@load.T,Z)))
    h=rule(x[:,:6],c)
    result=np.full((len(x),2,12),np.nan)
    lib.six_integrate(len(x),len(star),len(Z),args.threads,x,star,nodes,c,load,rem,se,result)
    simz=(normals(17,full.shape[1],seed+3)@full.T)/se
    def sim(a):
        lower=np.quantile(a.max(axis=1),.95,method='inverted_cdf')
        upper=np.quantile((-a).max(axis=1),.95,method='inverted_cdf')
        two=np.quantile(abs(a).max(axis=1),.95,method='inverted_cdf')
        return [lower,upper,two]
    tmp=path.with_suffix('.writing.npz')
    np.savez_compressed(tmp,k=k,rep=rep,h=h,x=x,results=result,sim=[sim(simz[:,:6]),sim(simz[:,6:])],
                       n=len(x),b=len(star),m=len(Z),seconds=time.monotonic()-start)
    tmp.replace(path)
    print(path.name,round(time.monotonic()-start,1),'s',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for key in ['n','b','m','threads','reps','jobs']:ap.add_argument('--'+key,type=int,required=True)
    for key in ['pop','out','lib']:ap.add_argument('--'+key,type=Path,required=True)
    ap.add_argument('--label',required=True);args=ap.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        jobs=[pool.submit(run,args,k,r) for r in range(args.reps) for k in [-1,0,1]]
        for job in jobs:job.result()
