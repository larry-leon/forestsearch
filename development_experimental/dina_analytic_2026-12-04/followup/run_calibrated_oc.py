"""Resumable conditional Gaussian integration of ordinary calibration and the threshold comparison."""
import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
import time

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from operating_characteristics import BASIS, STRATUM, WEIGHTS, family, gaussian, nodes
from gaussian_moments import GaussianReplay
from ordinary_calibration import OrdinaryCalibration

TARGETS = ("selected", "complement")
FIELDS = ("naive", "mr", "ordinary", "selection_bias", "fixed_bias", "p_usable",
          "q95", "lower", "root_mass", "root_ess", "anchor_distance")
# All resolutions use independent scrambles; nested nodes pair numerical refinements.
LEVELS = {"smoke": (6, 6, 3), "pilot": (9, 8, 5), "base": (11, 9, 6),
          "inner": (11, 9, 8), "cal": (11, 11, 8), "fine": (13, 11, 8),
          "tail": (13, 13, 8), "final": (15, 13, 8)}
CASES = ("dina", "grf", "threshold")
KEY = ["level", "case", "k", "procedure", "target", "condition", "metric"]

def ledger(case):
    if case != "grf":
        names, sizes, weights, comps, labels = family()
        return np.array(names)[labels], sizes[labels], weights, comps
    rows = pd.read_csv(HERE/"grf_ledger.csv")
    mem = rows[["s11", "s10", "s01", "s00"]].to_numpy()
    size = mem @ STRATUM
    return (rows["class"].to_numpy(), size, mem * STRATUM / size[:, None],
            (1-mem) * STRATUM / (400-size[:, None]))

def clinical(state, weights, comp, qual, floor, seed, cal_power, inner_power):
    clinical = state[:, 3:] @ weights.T
    cmean = state[:, 3:] @ comp.T
    load = weights * np.sqrt(400 / STRATUM)
    cload = comp * np.sqrt(400 / STRATUM)
    eligible = qual & (clinical >= floor)
    winner = np.where(eligible, clinical, -np.inf).argmax(axis=1)
    winner[~eligible.any(axis=1)] = -1
    keys = 1 << np.arange(len(weights))
    masks = qual @ keys
    result = {t: {f: np.full(len(state), np.nan) for f in FIELDS} for t in TARGETS}
    for mask in np.unique(masks[winner >= 0]):
        ix = np.flatnonzero((masks == mask) & (winner >= 0))
        a = np.flatnonzero(mask & keys)
        engine = OrdinaryCalibration(load[a], cload[a], floor=floor, cal_power=cal_power,
                                      inner_power=inner_power, seed=seed)
        out = engine.evaluate(clinical[np.ix_(ix,a)], cmean[np.ix_(ix,a)])
        np.testing.assert_array_equal(a[out["selected"]["winner"]], winner[ix])
        for t in TARGETS:
            for f in FIELDS:
                result[t][f][ix] = out[t][f]
    return winner, result

def integrate(case, k, level, scramble):
    outer, cal, inner = LEVELS[level]
    mean, load, shift = gaussian(k)
    names, sizes, weights, comp = ledger(case)
    floor = 3. if case == "threshold" else 0.
    state_parts, w_parts = [], []
    for tilt, mix in enumerate(WEIGHTS):
        z = nodes(load.shape[1], outer - 2*tilt, 1011709+3091*scramble+127*(k+1)+11*tilt)
        if tilt:
            z += shift
        log_ratio = z @ shift - .5*(shift @ shift)
        w_parts.append(mix/len(z)*np.exp(-np.logaddexp(np.log(WEIGHTS[0]),np.log(WEIGHTS[1])+log_ratio)))
        state_parts.append(mean + z @ load.T)
    state = np.concatenate(state_parts)
    w = np.concatenate(w_parts)
    rows = []
    def add(procedure, target, condition, metric, val, include=None):
        v = np.broadcast_to(val, w.shape)
        mask = np.isfinite(v)
        if include is not None:
            mask &= include
        rows.append(dict(procedure=procedure, target=target, condition=condition, metric=metric,
                         numerator=np.dot(w[mask],v[mask]), denominator=w[mask].sum(),
                         n_valid=mask.sum(), total_mass=w.sum(), total_nodes=len(w)))
    seed = 940391 + 3727*scramble + 127*(k+1)
    qualified = ((state[:,:3] @ BASIS.T) @ weights.T) >= floor
    allq = np.ones_like(qualified)
    procedures = {"dina":[("DINA",qualified)], "grf":[("GRF clinical",allq)],
                  "threshold":[("DINA",qualified),("Full clinical",allq)]}[case]
    paired = []
    for proc, qual in procedures:
        winner, result = clinical(state, weights, comp, qual, floor, seed, cal, inner)
        wins = winner >= 0
        safe = np.maximum(winner,0)
        membership = np.where(wins,names[safe],"none")
        for lab in ("g1","g2","other","none"):
            flag = ~np.isin(membership, ["g1","g2","none"]) if lab=="other" else membership==lab
            add(proc,"selected","all","pct_"+lab,100.*flag)
        add(proc,"selected","returned","mean_size",sizes[safe],wins)
        for t, coef in zip(TARGETS, (weights,comp)):
            v = result[t]
            truth = np.where(wins, (coef @ mean[3:])[safe], np.nan)
            v["truth"] = truth
            valid = np.isfinite(v["lower"]) & np.isfinite(truth)
            v["covered"] = np.where(valid,100.*(v["lower"] <= truth),np.nan)
            v["distance"] = v["naive"] - v["lower"]
            v["correction"] = v["naive"]-v["mr"]
            add(proc,t,"all","available_pct",100.*valid)
            add(proc,t,"all","observed_mr_pct",100.*np.isfinite(v["mr"]))
            add(proc,t,"returned","no_observed_target_pct",100.*~np.isfinite(truth),wins)
            add(proc,t,"has_target","root_numerical_failure_pct",100.*~valid,np.isfinite(v["mr"]))
            for metric in ("truth","lower","q95","p_usable","root_mass","root_ess","anchor_distance",
                           "selection_bias","fixed_bias","correction","covered","distance"):
                add(proc,t,"target-specific",metric,v[metric],valid if metric=="truth" else np.isfinite(v["mr"]))
            add(proc,t,"target-specific","mr_bias",v["mr"]-truth)
            add(proc,t,"target-specific","unadjusted_bias",v["naive"]-truth)
        paired.append((winner,membership,result))
    if case == "threshold":
        wn,mn,rn = paired[0]
        wf,mf,rf = paired[1]
        common = (wn>=0)&(wf>=0)
        same = common & (mn==mf)
        order = np.sort(np.unique(names,return_index=True)[1])
        exclude = ~qualified[:,order]
        proc = "Native vs full"
        add(proc,"selected","all","any_membership_excluded_pct",100.*np.any(exclude,axis=1))
        add(proc,"selected","all","mean_excluded_memberships",exclude.sum(axis=1))
        for i,j in enumerate(order):
            add(proc,"selected","all","excluded_pct_"+names[j],100.*exclude[:,i])
        add(proc,"selected","all","changed_winner_or_return_pct",100.*(mn!=mf))
        add(proc,"selected","all","full_only_pct",100.*((wn<0)&(wf>=0)))
        add(proc,"selected","both_selected","changed_membership_pct",100.*~same,common)
        rm = state[:,3:] @ weights.T
        full = GaussianReplay(weights*np.sqrt(400/STRATUM),floor=floor,power=inner,seed=seed+137)
        unconditional, success = np.empty(len(w)), np.empty(len(w))
        for j in range(0,len(w),256):
            cut = slice(j,j+256)
            p = full.winning_moments(rm[cut])[0][:,:-1]
            unconditional[cut] = (p * ~qualified[cut]).sum(axis=1)
            success[cut] = p.sum(axis=1)
        add(proc,"selected","all","excluded_perturb_winner_pct",100.*unconditional)
        add(proc,"selected","all","full_perturb_success_pct",100.*success)
        for cond,sel in (("both_selected",common),("same_membership",same)):
            for t in TARGETS:
                for f in ("truth","selection_bias","fixed_bias","correction","mr","q95","lower","covered","distance"):
                    delta = rn[t][f]-rf[t][f]
                    add(proc,t,cond,"difference_"+f,delta,sel)
                    if f in ("correction","lower"):
                        add(proc,t,cond,"abs_difference_"+f,np.abs(delta),sel)
    return pd.DataFrame(rows).assign(k=k,case=case,level=level,scramble=scramble)

def run_job(params):
    case,k,level,s,path = params
    start = time.monotonic()
    result = integrate(case,k,level,s)
    result["seconds"] = time.monotonic()-start
    part = path.with_suffix(".partial")
    result.to_csv(part,index=False)
    os.replace(part,path)
    return path, round(time.monotonic()-start,1)

def pool_results(raw):
    rows=[]
    for key,g in raw.groupby(KEY,sort=False):
        den = g.denominator
        est = g.numerator.sum()/den.sum() if den.sum() else np.nan
        resid = (g.numerator-est*den)/den.mean() if den.sum() else den*np.nan
        rows.append(dict(zip(KEY,key),estimate=est,valid_mass=den.sum()/g.total_mass.sum(),
                         valid_nodes=int(g.n_valid.sum()),nodes=int(g.total_nodes.sum()),
                         scrambles=len(g),scramble_se=resid.sem()))
    return pd.DataFrame(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels",nargs="+",choices=LEVELS,default=["base","inner","cal","fine"])
    p.add_argument("--cases",nargs="+",choices=CASES,default=list(CASES))
    p.add_argument("--gaps",nargs="+",type=int,default=[-1,0,1])
    p.add_argument("--scrambles",type=int,default=8)
    p.add_argument("--workers",type=int,default=20)
    p.add_argument("--output",type=Path,default=HERE/"results")
    p.add_argument("--cache",type=Path,required=True)
    args=p.parse_args()
    sources=[Path(__file__),HERE/"ordinary_calibration.py",HERE/"grf_ledger.csv",
             *sorted(HERE.glob("*.cpp")), *[HERE.parent/s for s in
             ("operating_characteristics.py","region_moments.cpp","gaussian_moments.py")],
             *sorted((HERE.parent/"inputs").glob("*.csv"))]
    hashes={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sources}
    signature=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest()[:16]
    cache=args.cache/signature
    cache.mkdir(parents=True,exist_ok=True)
    jobs=[(c,k,l,s,cache/f"{c}_{k}_{l}_{s}.csv") for l in args.levels for s in range(args.scrambles)
          for k in args.gaps for c in args.cases if c!="threshold" or k==0]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        todo=[pool.submit(run_job,t) for t in jobs if not t[-1].exists()]
        for f in as_completed(todo):
            path,secs=f.result()
            print(path.name,secs,flush=True)
    raw=pd.concat([pd.read_csv(t[-1]) for t in jobs],ignore_index=True)
    out=args.output
    out.mkdir(parents=True,exist_ok=True)
    raw.to_csv(out/"scrambles.csv",index=False)
    pool_results(raw).to_csv(out/"reference.csv",index=False)
    (out/"settings.json").write_text(json.dumps(dict(levels={l:LEVELS[l] for l in args.levels},
        scrambles=args.scrambles,workers=args.workers,seeds="See integrate(); nominal, tilted, calibration and moment scrambles.",
        source_sha256=hashes,cache_signature=signature),indent=2)+"\n")

if __name__=="__main__":
    main()
