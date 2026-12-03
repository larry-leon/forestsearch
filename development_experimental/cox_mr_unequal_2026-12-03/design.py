"""Build scenario targets and full subject-score sandwich. Design and scoring only."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, simpson
from scipy.optimize import brentq


def population(delta, intervals):
    t = np.linspace(0, 8, intervals+1)
    effects = .2 + delta*np.array([0.,1.,-1.,0.])
    strata = np.repeat(np.arange(4),2)
    arm = np.tile([0,1],4)[:,None]
    weight = np.repeat([.4,.1,.3,.2],2)[:,None]/2
    lam = .04*np.exp(arm*effects[strata,None])
    risk = np.exp(-(lam+.025)*t)
    event = lam*risk
    sets = [(1,3),(2,3),(0,2),(0,1)]
    targets, scores, means = [], [], []
    for ix in sets:
        keep = np.isin(strata,ix)[:,None]
        w = weight*keep
        total_event = (w*event).sum(axis=0)
        treated_event = (w*arm*event).sum(axis=0)
        def parts(theta):
            wrisk = w*np.exp(arm*theta)*risk
            total = wrisk.sum(axis=0)
            e = (arm*wrisk).sum(axis=0)/total
            return e,total
        def equation(theta):
            e,_ = parts(theta)
            return simpson(treated_event-e*total_event,x=t)
        theta = brentq(equation,-8,8,xtol=1e-13)
        e,total = parts(theta)
        bread = simpson(total_event*e*(1-e),x=t)
        integrand = np.exp(arm*theta)*(arm-e)*total_event/total
        drift = cumulative_trapezoid(integrand,t,axis=1,initial=0)
        u_event = keep*(arm-e-drift)/bread
        u_cens = -(keep*drift)/bread
        means.append((weight*(simpson(event*u_event+.025*risk*u_cens,x=t,axis=1)[:,None]
                               +risk[:,-1:]*u_cens[:,-1:])).sum())
        scores.append((u_event,u_cens))
        targets.append(theta)
    cov = np.empty((4,4))
    for j,(a,b) in enumerate(scores):
        for l,(c,d) in enumerate(scores):
            moment = simpson(event*a*c+.025*risk*b*d,x=t,axis=1)[:,None]+risk[:,-1:]*b[:,-1:]*d[:,-1:]
            cov[j,l] = (weight*moment).sum()/500
    sd = np.sqrt(cov[0,0]+cov[1,1]-2*cov[0,1])
    # At the homogeneous tie, the two subgroup/complement partitions give
    # the same overall influence, so the full 4-by-4 matrix is singular.
    assert max(abs(np.array(means))) < 1e-6 and sd > 0
    assert np.linalg.eigvalsh(cov).min() >= -1e-12
    return effects,targets,cov,sd,(targets[0]-targets[1])/sd


def write_csv(path, fields, rows):
    with path.open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n'); writer.writerow(fields); writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('previous_configuration',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    cfg=json.loads(args.previous_configuration.read_text())
    cfg.update(study="Unequal-size overlapping Cox candidates",stratum_probabilities=[.4,.1,.3,.2],
               stream_offset=3600,designs={},predecessor="5b5e1aa99c5322ca391e09f794f772a6a6d3a106")
    ids=['minus2','minus1','tie','plus1','plus2']
    truth=[]; targets=[]; covs=[]
    for k,name in zip(range(-2,3),ids):
        delta=brentq(lambda d:population(d,512)[-1]-k,-1.6,1.6,xtol=1e-12) if k else 0.
        effects,b,c,sd,achieved=population(delta,2048)
        assert abs(achieved-k)<2e-6
        if k==0:
            assert np.allclose(b,.2)
            def information(t):
                risk0 = .5*np.exp(-(.04+.025)*t)
                risk1 = .5*np.exp(.2-(.04*np.exp(.2)+.025)*t)
                return .04*risk0*risk1/(risk0+risk1)
            info = quad(information,0,8)[0]
            membership = np.array([[0,1,0,1],[0,0,1,1],[1,0,1,0],[1,1,0,0]])
            joint = (membership * [.4,.1,.3,.2]) @ membership.T
            mass = np.diag(joint)
            exact = joint / np.outer(mass,mass) / (500*info)
            assert np.allclose(c,exact,atol=1e-12,rtol=0)
            assert np.allclose(c @ [.3,-.5,.7,-.5],0,atol=1e-12)
        cfg['designs'][name]={'beta':effects.tolist()}
        truth.append([name,*b,b[0]-b[1]])
        targets.append([name,k,delta,*effects,*b,sd,achieved])
        covs.extend([name,i+1,j+1,c[i,j]] for i in range(4) for j in range(4))
    args.output.mkdir(parents=True,exist_ok=True)
    fields=['beta_g1','beta_g2','beta_g1_complement','beta_g2_complement']
    write_csv(args.output/'population_targets.csv',['design',*fields,'candidate_gap_g1_minus_g2'],truth)
    write_csv(args.output/'design_validation.csv',['design','k','delta','s00','s10','s01','s11',*fields,'contrast_se','achieved_k'],targets)
    write_csv(args.output/'design_covariance.csv',['design','row','col','covariance'],covs)
    (args.output/'configuration.json').write_text(json.dumps(cfg,indent=2)+'\n')

if __name__=='__main__': main()
