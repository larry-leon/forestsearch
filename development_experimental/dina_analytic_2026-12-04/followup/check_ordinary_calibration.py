"""Closed forms, native-bank traces and independent ideal endpoint convergence checks."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri
from scipy.stats import norm

from ordinary_calibration import OrdinaryCalibration

HERE = Path(__file__).resolve().parent
RESULT = HERE / "results"
checks = []


def check(case, target, metric, actual, ref, tolerance):
    error = abs(actual-ref)
    checks.append(dict(case=case, target=target, metric=metric, value=actual,
                       reference=ref, absolute_error=error, absolute_tolerance=tolerance))
    if not error <= tolerance:
        raise AssertionError(checks[-1])


def known_answers():
    z95 = ndtri(.95)
    eng = OrdinaryCalibration([[1.]], [[-.5]], floor=None, cal_power=14)
    for target, theta, sd in [('selected', .53, 1.), ('complement', 1.74, .5)]:
        out = eng.evaluate([[.53]], [[1.74]])[target]
        check("stable selection", target, "q95", out["q95"][0], z95, .001)
        check("stable selection", target, "lower", out["lower"][0], theta-sd*z95,.001)
        check("stable selection", target, "IJ variance / ordinary variance",
              (out["ij"][0]/sd)**2, 4., 1e-12)
    # At an active singleton floor, each of the two biases is the inverse
    # Mills ratio. The parent root is monotone in its admitted Gaussian shift.
    a = .12
    lam = lambda v: norm.pdf(v)/ndtr(v)
    zq = ndtri(1-.05*ndtr(a))
    qref = zq-2*lam(a+zq)
    eng = OrdinaryCalibration([[1.]], [[-.5]], floor=3, cal_power=15, seed=12332)
    out = eng.evaluate([[3+a]], [[1.6]])['selected']
    check("active singleton", "selected", "p_usable", out["p_usable"][0], ndtr(a), 1e-12)
    check("active singleton", "selected", "MR", out["mr"][0], 3+a-2*lam(a), 1e-12)
    check("active singleton", "selected", "q95", out["q95"][0], qref, .002)
    check("active singleton", "selected", "lower",out["lower"][0],3+a-2*lam(a)-qref,.002)
    # Independent, equally variable, unrestricted candidates at an observed tie.
    # Conditional on |d1-d2|/sqrt(2)=v, max(d1,d2) is N(v/sqrt(2), 1/2).
    tau = np.sqrt(2.)
    def cdf(q):
        return quad(lambda v: 2*norm.pdf(v)*ndtr(tau*(q+tau*norm.pdf(v))-v),
                    0, np.inf, epsabs=2e-12)[0]
    qref = brentq(lambda q: cdf(q)-.95, 0., 4., xtol=1e-12)
    eng = OrdinaryCalibration(np.eye(2), np.eye(2)[::-1], floor=None, cal_power=16)
    out = eng.evaluate([[0.,0.]], [[0.,0.]])['selected']
    check("two candidates, observed tie","selected","MR",out['mr'][0],-tau*norm.pdf(0.),1e-12)
    check("two candidates, observed tie","selected","q95",out['q95'][0],qref,.004)
    check("two candidates, observed tie","selected","lower",out['lower'][0],
          -tau*norm.pdf(0.)-qref,.004)


def native_trace():
    coord = pd.read_csv(RESULT/"native_root_coordinates.csv")
    centers = coord.center.to_numpy()
    scales = coord.ordinary_scale.to_numpy()
    g = len(centers)//2
    outer = pd.read_csv(RESULT/"native_root_outer_increments.csv").iloc[:,1:].to_numpy()
    inner = pd.read_csv(RESULT/"native_root_inner_increments.csv").iloc[:,1:].to_numpy()
    ref = pd.read_csv(RESULT/"native_root_expected.csv")
    y = centers + outer
    win = np.argmax(y[:,:g],axis=1)
    win[np.max(y[:,:g],axis=1)<0] = -1
    assert np.array_equal(win,ref.selected_index.fillna(0).to_numpy()-1)
    for label, suffix, off in [('selected','sub',0),('complement','comp',g)]:
        n = np.full(len(y), np.nan)
        mr = n.copy()
        roots = n.copy()
        for i in np.flatnonzero(win>=0):
            child = y[i,:g] + inner[:,:g]
            h = np.argmax(child,axis=1)
            admissible = child[np.arange(len(h)),h]>=0
            fixed_id = off+win[i]
            chosen = inner[np.arange(len(h)),off+h]
            fixed = inner[:,fixed_id]
            use = admissible & np.isfinite(centers[off+h]+chosen) & np.isfinite(centers[fixed_id]+fixed)
            n[i] = use.sum()
            if n[i] >= 2:
                mr[i] = y[i,fixed_id]-chosen[use].mean()-fixed[use].mean()
                roots[i] = (mr[i]-centers[fixed_id])/scales[fixed_id]
        for quantity, actual in [('n_inner_'+suffix,n),('mr_'+suffix,mr),('root_'+label,roots)]:
            expected = ref[quantity].to_numpy()
            assert np.array_equal(np.isnan(actual),np.isnan(expected)), (quantity,actual,expected)
            err = np.nanmax(abs(actual-expected))
            check("identical native 40 outer × 32 inner", label,
                  quantity+" max absolute discrepancy",err,0.,2e-11)


def convergence():
    sizes = np.array([20,40,80,260])
    mask = pd.read_csv(HERE.parent/"inputs/family.csv").iloc[:,2:].to_numpy()
    w = mask*sizes
    c = (1-mask)*sizes
    w = w/w.sum(axis=1)[:,None]
    c = np.divide(c,c.sum(axis=1)[:,None],out=np.full(c.shape,np.nan),
                  where=c.sum(axis=1)[:,None]>0)
    s = np.sqrt(400/sizes)
    a,b = w*s,c*s
    # First two states put competing memberships near a tie and at the floor.
    # Last state lies close to a four-dimensional anchor-grid corner.
    examples = np.array([[8.,2.,3.,1.], [2.1,-.5,.035,-.15], [2.93, .91, .92, 1.03]*np.array(s)])
    x = examples@w.T
    cm = examples@c.T
    records = []
    for label, power, inner, seed, width, spread in [
        ("pilot anchored",10,7,120731,2.,1.5), ("mid anchored",13,8,120731,2.,1.5),
        ("fine anchored",15,9,41327,2.,1.5),
        ("unit proposal sensitivity",15,9,41327,2.,1.), ("fine direct",15,9,814763,0.,1.),
        ("fine direct replicate",15,9,912963,0.,1.)]:
        out = OrdinaryCalibration(a,b,floor=0,cal_power=power,inner_power=inner,
                                  seed=seed,anchor_width=width,proposal_sd=spread).evaluate(x,cm)
        for target, values in out.items():
            for i,case in enumerate(["clinical tie","near floor","anchor corner"]):
                row = dict(method=label, case=case, target=target, cal_power=power,
                           inner_power=inner, seed=seed, anchor_width=width, proposal_sd=spread)
                row.update({k:values[k][i] for k in ['winner','p_usable','mr','q95','lower',
                                                       'root_mass','root_ess','anchor_distance']})
                records.append(row)
    dat = pd.DataFrame(records)
    dat.to_csv(RESULT/"ordinary_quantile_resolution.csv",index=False,float_format="%.17g")
    for (case,target), r in dat.groupby(['case','target']):
        r = r.set_index('method')
        for metric,tol in [('q95',.045),('lower',.10)]:
            for meth in ('fine anchored','fine direct replicate'):
                check(case+" "+meth,target,metric,r.loc[meth,metric],r.loc['fine direct',metric],tol)


if __name__ == '__main__':
    known_answers()
    native_trace()
    convergence()
    pd.DataFrame(checks).to_csv(RESULT/"ordinary_calibration_checks.csv", index=False, float_format="%.17g")
    print(f"{len(checks)} closed-form, finite-bank and resolution checks passed")
