"""Summarize the frozen practical trial records and pair them with the saved Gaussian reference."""
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd


def score(base, folder, n):
    sys.path.insert(0, str(base / "code"))
    from summarize import LABELS, METHOD, END, MEAS, COV, evaluate, add_scores, stats

    truth = {k: (p["beta"], np.sqrt(np.diag(p["V"]))) for k in (-1, 0, 1)
             for p in [np.load(base / "results" / f"pop_{k}.npz")]}
    tr = pd.read_csv(folder / "trials.csv.gz").assign(rep=0)
    iv = pd.read_csv(folder / "intervals.csv.gz").assign(rep=0)
    iv = iv.rename(columns=dict(zip(["lower_95", "upper_95", "lower_95_two_sided", "upper_95_two_sided"], END)))
    iv.method = iv.method.map(LABELS)
    assert iv.method.notna().all() and tr.groupby("k").size().eq(n).all()
    assert np.array_equal(tr.stream, np.r_[1:3001,3007:3*n+7] if n>1000 else np.arange(1,3001))
    metrics, paired, selection = evaluate(tr, iv, truth, False)
    for name, practical in [("metrics",metrics),("paired",paired),("selection",selection)]:
        frozen = pd.read_csv(base / "results" / (name+".csv"))
        ref = frozen[frozen.study=="primary"]
        practical = practical.assign(study="Cox")
        combined = pd.concat([ref,practical],ignore_index=True)
        combined.to_csv(folder / (name+".csv"),index=False)
        if n==1000:
            keys = [k for k in ["target","method","quantity","k"] if k in practical]
            old = frozen[frozen.study=="Cox"].set_index(keys).sort_index()
            new = practical.set_index(keys).sort_index()
            assert old.index.equals(new.index)
            for col in ["mean","se","available","sum"]:
                assert np.allclose(old[col],new[col],equal_nan=True,atol=1e-10)
    scored = add_scores(iv.copy(),truth)
    diag = pd.read_csv(folder / "trial_diagnostics.csv.gz")
    assert (diag.inner_attempt==5000*diag.outer_success).all()
    assert (diag.outer_attempt==1000).all()
    assert (diag.inner_sub<=diag.inner_success).all() and (diag.inner_comp<=diag.inner_success).all()
    availability=[];variance=[];common=[]
    for (k,t),block in scored.groupby(["k","target"]):
        attempts=tr[tr.k==k]; d=diag[diag.k==k]; yes=attempts[attempts.h>=0]
        s="sub" if t=="selected" else "comp"
        reportable={m:set(block.loc[(block.method==m)&np.isfinite(block[END]).all(axis=1),"stream"]) for m in METHOD}
        common_ids=set.intersection(*reportable.values())
        for m in METHOD:
            b=block[block.method==m]
            row=dict(k=k,target=t,method=m,attempted=len(attempts),analyzed=int(attempts.ok.sum()),
                     analysis_failed=int((~attempts.ok).sum()),none=int(attempts.h.eq(-1).sum()),
                     identified=len(yes),raw_available=int(b.raw.notna().sum()),mr_available=int(b.mr.notna().sum()),
                     lower_available=int(b.L1.notna().sum()),upper_available=int(b.U1.notna().sum()),
                     two_available=int(b.two_coverage.notna().sum()),all_limits_available=len(reportable[m]),
                     all_methods_complete=len(common_ids))
            assert row["identified"]+row["none"]+row["analysis_failed"]==n
            availability.append(row)
            common.append(stats(b[b.stream.isin(common_ids)],MEAS,False).assign(k=k,target=t,method=m))
        counts=d["obs_ij_"+s].value_counts()
        variance.append(dict(k=k,target=t,identified=len(d),warning_trials=int(attempts.warnings.notna().sum()),
            trials_incomplete_native_fits=int(((attempts.finite_sub<6)|(attempts.finite_comp<6)).sum()),
            obs_attempt=5000*len(d),obs_usable=d["obs_"+s].sum(),star_attempt=d.outer_attempt.sum(),
            star_success=d.outer_success.sum(),star_switch=d.outer_switch.sum(),inner_attempt=d.inner_attempt.sum(),
            inner_success=d.inner_success.sum(),inner_usable=d["inner_"+s].sum(),ij_root_usable=d["finite_ij_"+s].sum(),
            ord_root_usable=d["finite_ord_"+s].sum(),obs_ij=counts.get("ij",0),obs_raw=counts.get("ij_raw",0),
            obs_wald=counts.get("wald_fallback",0),obs_source_missing=d["obs_ij_"+s].isna().sum(),
            child_ij=d[s+"_ij"].sum(),child_raw=d[s+"_raw"].sum(),child_wald=d[s+"_wald"].sum(),
            bias_selection_mean=d["obs_"+s+"_selection"].mean(),bias_fixed_mean=d["obs_"+s+"_fixed"].mean()))
    pd.DataFrame(availability).to_csv(folder/"availability.csv",index=False)
    pd.DataFrame(variance).to_csv(folder/"variance_sources.csv",index=False)
    pd.concat(common,ignore_index=True).to_csv(folder/"all_methods_common.csv",index=False)
    # Check interval inversion and counts directly from endpoints, independently of the saved summary.
    for (k,t,m),b in scored.groupby(["k","target","method"]):
        c=metrics[(metrics.k==k)&(metrics.target==t)&(metrics.method==m)].set_index("quantity")
        for q in COV:
            assert int(c.at[q,"available"])==b[q].notna().sum()
            assert int(c.at[q,"sum"])==int(b[q].sum())
        valid=np.isfinite(b.L2)&np.isfinite(b.U2)
        assert (b.U2[valid]>=b.L2[valid]).all()
        assert int(c.at["two_coverage","sum"])==((b.L2<=b.truth)&(b.truth<=b.U2)&valid).sum()
    # Coverage and availability are conditional on the target being reportable.
    # Nonselection and errors retain their separate places in the attempted denominator.
    print(f"PASS: {3*n} unique attempts, {len(diag)} identified, {len(iv)} method-target records.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("baseline",type=Path);p.add_argument("folder",type=Path);p.add_argument("per_gap",type=int)
    a=p.parse_args();score(a.baseline.resolve(),a.folder,a.per_gap)
