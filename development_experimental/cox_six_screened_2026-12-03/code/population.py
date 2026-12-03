"""Fixed-design partial-likelihood targets and population sandwich. Design and scoring only."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import simpson, cumulative_trapezoid
from scipy.optimize import brentq
import pandas as pd
D=np.array([[.8,.21337017,.74531939,.1],[.8,.21337017,.3,.1],[.8,.73678881,.3,.1]])
groups=np.array([[1,1,0,0],[1,0,1,0],[0,0,1,1],[0,1,0,1],[0,0,1,0],[0,0,0,1]])
def population(k,steps):
    t=np.linspace(0,800,steps+1)
    a=np.tile([0,1],4)[:,None]
    strata=np.repeat(np.arange(4),2)
    p=np.repeat(np.array([20,40,80,260])/800,2)[:,None]
    lam=.035*np.exp(a*D[k+1,strata,None])
    risk=np.exp(-(lam+.025)*t)
    event=lam*risk
    integ=lambda y: simpson(y,x=t,axis=-1)
    u=[];v=[]; beta=[]
    for g in np.vstack((groups,1-groups)):
        w=p*g[strata,None]
        d=(w*event).sum(axis=0)
        def parts(b):
            y=w*risk*np.exp(b*a)
            return (y*a).sum(axis=0)/y.sum(axis=0),y.sum(axis=0)
        b=brentq(lambda x:integ((w*a*event).sum(axis=0)-parts(x)[0]*d),-4,4,xtol=1e-14)
        e,y=parts(b)
        J=integ(e*(1-e)*d)
        drift=cumulative_trapezoid((a-e)*np.exp(a*b)*d/y,t,initial=0)
        u.append(g[strata,None]*(a-e-drift)/J); v.append(-g[strata,None]*drift/J)
        beta.append(b)
    u,v=np.array(u),np.array(v)
    mu=integ(event*u+.025*risk*v)
    V=np.array([[np.sum(p[:,0]*(integ(event*ug*uh+.025*risk*vg*vh)-mg*mh))/400
                 for uh,vh,mh in zip(u,v,mu)] for ug,vg,mg in zip(u,v,mu)])
    return np.array(beta),V

if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    targets=[]; cov=[]; checks=[]
    for k in [-1,0,1]:
        b,V=population(k,16384); b0,V0=population(k,8192)
        assert np.max(abs(b-b0))<1e-8 and np.max(abs(V-V0))<2e-7
        names=['g'+str(i) for i in range(1,7)]; names+= [s+'c' for s in names]
        for i,n in enumerate(names):
            targets.append([k,n,b[i],np.exp(b[i]),np.sqrt(V[i,i])])
            for j,m in enumerate(names):cov.append([k,n,m,V[i,j]])
        ev=np.linalg.eigvalsh(V);ec=np.linalg.eigvalsh(V[:6,:6])
        checks.append([k,max(abs(b-b0)),np.max(abs(V-V0)),sum(ev>ev[-1]*1e-12),
                       sum(ec>ec[-1]*1e-12),*ec])
        np.savez(out/f'pop_{k}.npz',beta=b,V=V)
    for a,c,n in [(targets,'k coordinate beta hr se','population'),(cov,'k row col covariance','covariance'),
                   (checks,'k target_change covariance_change rank_joint rank_candidates eig1 eig2 eig3 eig4 eig5 eig6','integration_checks')]:
        pd.DataFrame(a,columns=c.split()).to_csv(out/(n+'.csv'),index=False)
