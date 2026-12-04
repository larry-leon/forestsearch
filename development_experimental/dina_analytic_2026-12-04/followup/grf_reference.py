"""Known-covariance clinical-only GRF reference for the fixed balanced Gaussian design."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy.special import ndtr, ndtri
from scipy.stats import beta

OUT = Path(__file__).resolve().parent
STUDY = OUT.parent
sys.path.insert(0, str(STUDY))
from gaussian_moments import GaussianReplay
from operating_characteristics import STRATUM, KEY, Z95, WEIGHTS, nodes, summarise, summarise_scrambles

# Each scramble is independent across replicates, paired across resolutions.
SETTINGS = {"coarse": (12, 8), "fine": (14, 10)}
SCRAMBLES = 8
SHELL_EPS = np.array([.01, .05, .1, .25, .5])
SDL = np.sqrt(400. / STRATUM)


def inputs(k):
    ledger = pd.read_csv(OUT / "grf_ledger.csv")
    m = ledger[["s11", "s10", "s01", "s00"]].to_numpy(float)
    weights = m * STRATUM / (m @ STRATUM)[:, None]
    comp = (1-m) * STRATUM / ((1-m) @ STRATUM)[:, None]
    means = pd.read_csv(STUDY / "inputs/means.csv").query("k==@k").set_index("coordinate")
    mu = means.loc[["d11","d10","d01","d00"],"mean"].to_numpy()
    names = list(dict.fromkeys(ledger["class"]))
    classes = np.array([names.index(s) for s in ledger["class"]])
    sizes = ledger.drop_duplicates("class")["size"].to_numpy()
    return mu, weights, comp, names, classes, sizes


def boundary(k, scramble):
    # D = mu + diag(SDL) Z. All clinical scores have loading exactly 1
    # along t = sqrt(n_s / n) @ Z. Integrate t analytically, including its rare tail.
    mu, weights, comp, names, classes, sizes = inputs(k)
    unit = np.sqrt(STRATUM / 400.)
    load = weights * SDL
    np.testing.assert_allclose(load @ unit, np.ones(len(load)), atol=2e-15)
    basis = null_space(unit[None,:])
    z = nodes(3, 18, 199601 + 41*(k+1) + 787*scramble)
    residual = mu @ weights.T + z @ (load @ basis).T
    mc = residual.max(axis=1)
    cw = classes[np.argmax(residual, axis=1)]
    rows = []
    for power in (16, 18):
        maximum = mc[:2**power]
        wins = cw[:2**power]
        pr = ndtr(maximum)
        ps = ndtr(-maximum)
        for eps in SHELL_EPS:
            # Use survival-function symmetry for positive lower endpoints
            # to avoid cancellation where both CDF evaluations round to one.
            left = -maximum
            right = eps - maximum
            mass = np.where(left > 0,ndtr(-left)-ndtr(-right),ndtr(right)-ndtr(left))
            rows.append(dict(k=k,scramble=scramble,power=power,metric="shell",label=eps,estimate=np.mean(mass)))
        for s, p in [("none",ps),("any",pr),("g1",pr*(wins==names.index("g1"))),
                     ("g2",pr*(wins==names.index("g2"))),
                     ("other",pr*(wins!=names.index("g1"))*(wins!=names.index("g2")))]:
            rows.append(dict(k=k,scramble=scramble,power=power,metric="selection",label=s,estimate=np.mean(p)))
    return rows


def integrate(job):
    k, s, label = job
    outer, inner = SETTINGS[label]
    mu, weights, comp, names, classes, sizes = inputs(k)
    rank_load = weights * SDL
    engine = GaussianReplay(rank_load, floor=0., power=inner, seed=370297+331*s+13*k)
    shift = -mu/SDL
    outputs = []
    for tilted, mix in enumerate(WEIGHTS):
        z = nodes(4, outer-2*tilted, 605749+1297*s+53*(k+1)+11*tilted)
        if tilted:
            z += shift
        lr = z@shift - .5*(shift@shift)
        wt = mix / len(z) * np.exp(-np.logaddexp(np.log(WEIGHTS[0]), np.log(WEIGHTS[1])+lr))
        state = mu + z*SDL
        rank = state @ weights.T
        h = engine.winners(rank)
        has = h >= 0
        out = dict(weight=wt,winner=np.where(has, classes[h], -1))
        for target, coef in (("selected",weights),("complement",comp)):
            for item in ("truth","naive","mr","lower_naive","lower_mr"):
                out[target+"_"+item] = np.full(len(wt), np.nan)
            out[target+"_truth"][has] = (coef@mu)[h[has]]
        valid = np.flatnonzero(has)
        for ix in np.array_split(valid,max(1,(len(valid)+255)//256)):
            mom = engine.winning_moments(rank[ix])
            results = (engine.evaluate(rank[ix],moments=mom),
                       engine.evaluate(rank[ix], state[ix]@comp.T,target_load=comp*SDL,moments=mom))
            # Eight supported, nonempty complements. Every rank-returning draw is usable for both targets.
            np.testing.assert_allclose(results[0]["p_usable"],1-results[0]["p_no_winner"],atol=1e-11)
            np.testing.assert_allclose(results[0]["p_usable"],results[1]["p_usable"],atol=1e-12)
            for target, res in zip(("selected","complement"), results):
                for name in ("naive","mr"):
                    out[target+"_"+name][ix] = res[name]
                out[target+"_lower_naive"][ix] = res["naive"]-Z95*res["ordinary"]
                out[target+"_lower_mr"][ix] = res["mr"]-Z95*res["ij"]
        outputs.append(pd.DataFrame(out))
    values = pd.concat(outputs,ignore_index=True)
    result = summarise(k,values,names,sizes,practical=False)
    result["total_weight"] = values.weight.sum()
    result["resolution"] = label
    result["scramble"] = s
    result["inner_power"] = inner
    result["outer_power"] = outer
    return result


def export(raw):
    raw.to_csv(OUT/"grf_scrambles.csv",index=False)
    a = summarise_scrambles(raw)
    a.to_csv(OUT/"grf_reference.csv",index=False)
    original = pd.read_csv(STUDY.parent/"learner_table1_2026-12-03/results/summary.csv").query("learner=='GRF'")
    original = original[["k","target","metric","method","estimate","mcse","n_valid","n_attempted","n_success"]]
    original = original.rename(columns={"estimate":"native","mcse":"native_mcse","n_valid":"native_n_valid"})
    counts = pd.read_csv(STUDY.parent/"learner_table1_2026-12-03/results/selection.csv").query("learner=='GRF'")
    none = pd.DataFrame(dict(k=counts.k,target="selected",metric="selection_probability",method="none",
                             native=100*counts.n_none/counts.n_attempted,
                             native_mcse=100*np.sqrt(counts.n_none/counts.n_attempted*(1-counts.n_none/counts.n_attempted)/counts.n_attempted),
                             native_n_valid=counts.n_attempted,n_attempted=counts.n_attempted,n_success=counts.n_none))
    if "none" not in set(original.loc[original.metric.eq("selection_probability"),"method"]):
        original = pd.concat((original,none),ignore_index=True)
    copy = a.query("condition=='all' and resolution=='fine'").merge(original,on=["k","target","metric","method"],validate="one_to_one")
    coarse = a.query("condition=='all' and resolution=='coarse'")[[*KEY,"estimate"]].rename(columns={"estimate":"coarse_reference"})
    copy = copy.merge(coarse,on=KEY,validate="one_to_one")
    copy["fine_minus_coarse"] = copy.estimate-copy.coarse_reference
    copy["reference_minus_native"] = copy.estimate-copy.native
    copy.to_csv(OUT/"grf_reference_vs_native.csv",index=False)


def main():
    from itertools import product
    jobs = list(product((-1,0,1),range(SCRAMBLES),SETTINGS))
    with ProcessPoolExecutor(max_workers=4) as ex:
        shells = [r for block in ex.map(run_boundary, product((-1,0,1),range(SCRAMBLES))) for r in block]
        sh = pd.DataFrame(shells)
        sh.to_csv(OUT/"grf_boundary_scrambles.csv",index=False)
        summary = sh.groupby(["k","power","metric","label"]).estimate.agg(["mean","sem","count"]).reset_index()
        summary.to_csv(OUT/"grf_boundary.csv",index=False)
        raw = pd.concat(ex.map(integrate,jobs,chunksize=1),ignore_index=True)
    export(raw)
    gate_counts()


def gate_counts():
    sel = pd.read_csv(STUDY.parent/"learner_table1_2026-12-03/results/selection.csv").query("learner=='GRF'").copy()
    checked = pd.read_csv(OUT/"grf_six_nonselections.csv")
    assert len(checked)==sel.n_none.sum() and (checked.k==0).all()
    sel["gate_only_veto"] = [sum((checked.k==k)&checked.status.eq("dr_only_closed")) for k in sel.k]
    sel["one_sided_95_upper"] = beta.ppf(.95,sel.gate_only_veto+1,sel.n_attempted-sel.gate_only_veto)
    # Conditional binomial calculation among matched clinical selections, both
    # targets available for these two noncalibrated methods in this design.
    sel["n_clinically_selected"] = sel.n_selected + sel.gate_only_veto
    sel["fraction_lost_given_clinical_selection"] = sel.gate_only_veto / sel.n_clinically_selected
    sel["conditional_one_sided_95_upper"] = beta.ppf(
        .95, sel.gate_only_veto+1, sel.n_clinically_selected-sel.gate_only_veto)
    sel.to_csv(OUT/"grf_gate_counts.csv",index=False)


def run_boundary(job):
    return boundary(*job)


if __name__ == "__main__":
    main()
