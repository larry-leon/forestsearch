"""Integrate conditional DINA operating characteristics and compare archived native results."""

import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
import tempfile

# Limit linear algebra even when launched in the user's ordinary environment.
for thread_var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[thread_var] = "1"
import numpy as np
import scipy
import pandas as pd
from scipy.special import ndtri
from scipy.stats import qmc

STUDY = Path(__file__).resolve().parent
RESULTS = STUDY / "results"
PRODUCTION = STUDY.parent / "learner_table1_2026-12-03/results"
COORDS = ["b0", "b1", "b2", "d11", "d10", "d01", "d00"]
STRATUM = np.array([20, 40, 80, 260])
BASIS = np.array([[1., 1., 1.], [1., 1., 0.], [1., 0., 1.], [1., 0., 0.]])
Z95 = ndtri(.95)
WEIGHTS = (.8, .2)
KEY = ["k", "condition", "target", "metric", "method"]
RESOLUTIONS = {"coarse": (12, 8), "outer_check": (14, 8), "inner_check": (14, 10), "outer16": (16, 10), "fine": (17, 10)}


def family():
    rows = pd.read_csv(STUDY / "inputs/family.csv")
    by = ["s11", "s10", "s01", "s00"]
    # Native discovery, clinical ranking, and inner Gaussian comparisons all
    # retain each rule row, including exact ties in their original order.
    members = rows[by].to_numpy(dtype=float)
    sizes = members @ STRATUM
    if len(np.unique(sizes)) != len(np.unique(members, axis=0)):
        raise ValueError("Size alone does not resolve the observed empirical other winners.")
    weights = members * STRATUM / sizes[:, None]
    comp = 1 - members
    comp = np.divide(comp * STRATUM, (400 - sizes)[:, None], out=np.full_like(comp, np.nan),
                     where=(sizes != 400)[:, None])
    names = ["g1" if np.array_equal(a, [1, 1, 0, 0]) else "g2" if np.array_equal(a, [1, 0, 1, 0])
             else "whole" if n == 400 else f"other_{int(n)}" for a, n in zip(members, sizes)]
    # The seven membership labels are only used to classify the returned
    # native row for reporting and for comparison with the empirical records.
    classes = list(dict.fromkeys(names))
    first = [names.index(c) for c in classes]
    row_to_class = np.array([classes.index(c) for c in names])
    return classes, sizes[first], weights, comp, row_to_class


def gaussian(k):
    means = pd.read_csv(STUDY / "inputs/means.csv").query("k == @k").set_index("coordinate")
    cov = pd.read_csv(STUDY / "inputs/covariance.csv").query("k == @k")
    cov = cov.pivot(index="row", columns="column", values="value").loc[COORDS, COORDS].to_numpy()
    mean = means.loc[COORDS, "mean"].to_numpy()
    eig, vectors = np.linalg.eigh(cov)
    keep = eig > 1e-12 * max(eig)
    load = vectors[:, keep] * np.sqrt(eig[keep])
    np.testing.assert_allclose(load @ load.T, cov, atol=2e-11)
    np.testing.assert_allclose(cov[3:, 3:], np.diag(400. / STRATUM), atol=1e-11)
    # A shift chosen from the design puts the four stratum effects at zero.
    # The fitted-coefficient components shift consistently through Cov(b,D).
    shift = np.linalg.lstsq(load[3:], -mean[3:], rcond=None)[0]
    np.testing.assert_allclose(mean[3:] + load[3:] @ shift, 0, atol=1e-11)
    return mean, load, shift


def nodes(dim, power, seed):
    u = qmc.Sobol(dim, scramble=True, seed=seed).random_base2(power)
    return ndtri(np.clip(u, np.finfo(float).tiny, np.nextafter(1., 0.)))


def integrate(k, outer_power, inner_power, scramble):
    from gaussian_moments import GaussianReplay
    mean, load, shift = gaussian(k)
    names, sizes, weights, comp, row_to_class = family()
    rank_load = weights * np.sqrt(400. / STRATUM)
    comp_load = comp * np.sqrt(400. / STRATUM)
    mode_keys = np.array([1 << i for i in range(len(weights))], dtype=int)
    engines = {}
    outputs = []
    for tilted, mix in enumerate(WEIGHTS):
        n_power = outer_power - 2 * tilted
        z = nodes(load.shape[1], n_power, 1011709 + 3091 * scramble + 127 * (k + 1) + 11 * tilted)
        if tilted:
            z += shift
        log_ratio = z @ shift - .5 * (shift @ shift)
        w = mix / len(z) * np.exp(-np.logaddexp(np.log(WEIGHTS[0]), np.log(WEIGHTS[1]) + log_ratio))
        state = mean + z @ load.T
        discovery = (state[:, :3] @ BASIS.T) @ weights.T
        ranks = state[:, 3:] @ weights.T
        counts = (discovery >= 0) @ mode_keys
        eligible = (discovery >= 0) & (ranks >= 0)
        observed = np.where(eligible, ranks, -np.inf).argmax(axis=1)
        observed[~eligible.any(axis=1)] = -1
        result = {"winner": np.where(observed >= 0, row_to_class[observed], -1), "weight": w}
        for prefix, coord in (("selected", weights), ("complement", comp)):
            for name in ("truth", "naive", "mr", "lower_naive", "lower_mr", "p_usable"):
                result[prefix + "_" + name] = np.full(len(w), np.nan)
            valid = observed >= 0
            result[prefix + "_truth"][valid] = (coord @ mean[3:])[observed[valid]]
        for mask in np.unique(counts[observed >= 0]):
            use = np.flatnonzero((counts == mask) & (observed >= 0))
            active = np.flatnonzero(mask & mode_keys)
            if mask not in engines:
                seed = 510079 + 1861 * scramble + 157 * (k + 1) + int(mask)
                engines[mask] = GaussianReplay(rank_load[active], floor=0., power=inner_power, seed=seed)
            engine = engines[mask]
            for ix in np.array_split(use, max(1, (len(use) + 255) // 256)):
                rm = ranks[np.ix_(ix, active)]
                moments = engine.winning_moments(rm)
                sg = engine.evaluate(rm, moments=moments)
                if not np.array_equal(active[sg["winner"]], observed[ix]) or np.any(sg["winner"] < 0):
                    raise ValueError("Observed native winner and frozen-family engine disagree.")
                cp = engine.evaluate(rm, state[ix, 3:] @ comp[active].T,
                                     target_load=comp_load[active], moments=moments)
                for prefix, group in (("selected", sg), ("complement", cp)):
                    for name in ("naive", "mr", "p_usable"):
                        result[prefix + "_" + name][ix] = group[name]
                    result[prefix + "_lower_naive"][ix] = group["naive"] - Z95 * group["ordinary"]
                    result[prefix + "_lower_mr"][ix] = group["mr"] - Z95 * group["ij"]
        outputs.append(pd.DataFrame(result))
    values = pd.concat(outputs, ignore_index=True)
    answer = summarise(k, values, names, sizes, practical=False)
    answer["rank"] = load.shape[1]
    answer["tilt_norm"] = np.linalg.norm(shift)
    answer["total_weight"] = values.weight.sum()
    answer["nominal_nodes"] = 2 ** outer_power
    answer["tilted_nodes"] = 2 ** (outer_power - 2)
    answer["inner_power"] = inner_power
    answer["scramble"] = scramble
    return answer


def summarise(k, records, names, sizes, practical):
    n = len(records)
    win = records["winner"].to_numpy()
    w = records["weight"].to_numpy()
    nwin = win >= 0
    n_selected = np.where(nwin, sizes[np.maximum(win, 0)], 0)
    out = []
    def add(condition, target, metric, method, v, included, percent=False):
        valid = included & np.isfinite(v)
        den = w[valid].sum()
        if den > 0:
            avg = np.sum(w[valid] * v[valid]) / den
            if percent:
                se = np.sqrt(max(0., avg * (1. - avg)) / valid.sum())
            else:
                se = np.std(v[valid], ddof=1) / np.sqrt(valid.sum()) if valid.sum() > 1 else np.nan
        else:
            avg = se = np.nan
        multiplier = 100 if percent else 1
        out.append(dict(k=k, condition=condition, target=target, metric=metric, method=method,
                        estimate=multiplier * avg, numerator=multiplier * np.sum(w[valid] * v[valid]),
                        valid_mass=den/w.sum(), denominator=den,
                        n_valid=int(valid.sum()), empirical_mcse=multiplier * se if practical else np.nan))
    all_rows = np.ones(n, dtype=bool)
    for name, flag in [(a, win == i) for i, a in enumerate(names)] + [
        ("other", nwin & (win != names.index("g1")) & (win != names.index("g2"))), ("none", ~nwin)]:
        add("all", "selected", "selection_probability", name, flag, all_rows, True)
    add("all", "selected", "mean_selected_size", "selected", n_selected, nwin)
    for cond in ("all", *names, "none"):
        scope = all_rows if cond == "all" else ~nwin if cond == "none" else win == names.index(cond)
        if cond == "none":
            add(cond, "selected", "geometric_size", "subjects", np.zeros(n), scope)
            add(cond, "complement", "geometric_size", "subjects", np.full(n, 400), scope)
        for target in ("selected", "complement"):
            get = lambda name: records[target + "_" + name].to_numpy()
            truth, naive, mr = (get(key) for key in ("truth", "naive", "mr"))
            for label, point in (("Unadjusted", naive), ("MR", mr)):
                add(cond, target, "bias", label, point-truth, scope & nwin)
            for label, endpoint in (("Unadjusted", get("lower_naive")), ("MR-IJ normal", get("lower_mr"))):
                add(cond, target, "lower_coverage", label, endpoint <= truth,
                    scope & nwin & np.isfinite(truth) & np.isfinite(endpoint), True)
                add(cond, target, "lower_distance", label, naive-endpoint, scope & nwin)
    return pd.DataFrame(out)

def empirical():
    # Keep all attempted trial IDs and both native lower endpoints. Reuse records
    # from the completed campaign; no learner or clinical model is fitted here.
    with tempfile.TemporaryDirectory(prefix="dina-analytic-native-") as tmp:
        path = Path(tmp) / "frozen.csv"
        subprocess.run(["Rscript", "--vanilla", str(STUDY / "read_empirical.R"),
                        str(PRODUCTION / "production_records.rds"), str(path)], check=True)
        x = pd.read_csv(path)
    names, sizes, _, _, _ = family()
    lookup = {int(n): i for i, n in enumerate(sizes)}
    lookup[0] = -1
    assert not set(x.n_selected).difference(lookup)
    x["winner"] = x.n_selected.map(lookup)
    x["weight"] = 1.
    assert not x.duplicated(["k", "replicate_id"]).any()
    parts = []
    for k in (-1, 0, 1):
        z = x.query("k == @k")
        assert len(z) == 10000 and set(z.replicate_id) == set(range(1, 10001))
        val = summarise(k, z, names, sizes, practical=True)
        parts.append(val)
    data = pd.concat(parts, ignore_index=True)
    published = pd.read_csv(PRODUCTION / "summary.csv")
    cols = ["k", "target", "metric", "method"]
    base = published.query("learner=='DINA'").merge(data.query("condition=='all'"), on=cols, suffixes=("_original",""))
    assert len(base) == 48
    np.testing.assert_array_equal(base.n_valid_original, base.n_valid)
    np.testing.assert_allclose(base.estimate_original, base.estimate, atol=1e-12)
    np.testing.assert_allclose(base.mcse, base.empirical_mcse, atol=1e-12)
    return data


def summarise_scrambles(raw):
    rows = []
    for key, group in raw.groupby(["resolution", *KEY], sort=False):
        den = group.denominator.to_numpy()
        num = group.numerator.to_numpy()
        pooled = num.sum() / den.sum() if den.sum() else np.nan
        # Linearization of the ratio around the pooled result. This also
        # retains independent scrambles with zero valid mass in rare categories.
        residual = (num - pooled * den) / den.mean() if den.sum() else np.full_like(den, np.nan)
        rows.append(dict(zip(["resolution", *KEY], key), estimate=pooled,
                         valid_mass=den.sum()/group.total_weight.sum(),
                         evaluation_nodes=int(group.n_valid.sum()),
                         qmc_se=np.std(residual, ddof=1)/np.sqrt(len(den)) if len(den)>1 else np.nan,
                         scrambles=len(den)))
    return pd.DataFrame(rows)


def export(raw, empirical_data, out):
    raw.to_csv(out / "integration_scrambles.csv", index=False)
    integrated = summarise_scrambles(raw)
    integrated.to_csv(out / "integration_resolution.csv", index=False)
    fine = integrated.query("resolution=='fine'").drop(columns="resolution")
    if fine.empty:
        return
    sim = empirical_data[[*KEY, "estimate", "empirical_mcse", "valid_mass", "n_valid"]].rename(
        columns={"estimate":"empirical", "valid_mass":"empirical_valid_mass", "n_valid":"empirical_n_valid"})
    comparison = fine.merge(sim, on=KEY, validate="one_to_one")
    comparison["analytic_minus_empirical"] = comparison.estimate - comparison.empirical
    comparisons = [("coarse", "outer_check", "outer_low"),
                   ("outer_check", "inner_check", "inner"), ("inner_check", "outer16", "outer_high"),
                   ("outer16", "fine", "outer_final")]
    for low, high, label in comparisons:
        if not {low, high}.issubset(set(integrated.resolution)):
            continue
        a = raw.query("resolution==@low")
        b = raw.query("resolution==@high")
        paired = a.merge(b, on=[*KEY, "scramble"], suffixes=("_lo", "_hi"),
                         validate="one_to_one")
        deltas = []
        for key, g in paired.groupby(KEY, sort=False):
            means = {}
            resid = {}
            for lev in ("lo", "hi"):
                den = g["denominator_"+lev].to_numpy()
                num = g["numerator_"+lev].to_numpy()
                means[lev] = num.sum()/den.sum() if den.sum() else np.nan
                resid[lev] = ((num-means[lev]*den)/den.mean() if den.sum()
                              else np.full_like(den, np.nan))
            paired_error = np.std(resid["lo"]-resid["hi"], ddof=1)/np.sqrt(len(g))
            deltas.append(dict(zip(KEY, key), **{label+"_change":means["hi"]-means["lo"],
                                                 label+"_paired_se":paired_error}))
        comparison = comparison.merge(pd.DataFrame(deltas), on=KEY, validate="one_to_one")
    comparison.to_csv(out / "comparison.csv", index=False)
    main = comparison.query("condition=='all' and target=='selected'").copy()
    main = main[~(main.metric.eq("selection_probability") & ~main.method.isin(["g1","g2","other","none"]))]
    main.to_csv(out / "main_table.csv", index=False)
    check_slices(main, out)


def check_slices(main, out):
    # The second engine analytically conditions out a common Gaussian
    # direction. Both estimates can be compared in their original units.
    source = RESULTS / "selection_slice.csv"
    if not source.exists():
        raise FileNotFoundError("Run check_selection_slice.py before exporting crosschecks.")
    other = pd.read_csv(source)
    fine = other[other.residual_nodes == other.residual_nodes.max()]
    sliced = fine.groupby(["k", "metric"]).estimate.agg(["mean", "sem", "count"]).reset_index()
    labels = dict(g1_pct=("selection_probability", "g1"), g2_pct=("selection_probability", "g2"),
                  other_pct=("selection_probability", "other"), none_pct=("selection_probability", "none"),
                  mean_selected_size=("mean_selected_size", "selected"), unadjusted_bias=("bias", "Unadjusted"),
                  unadjusted_coverage_pct=("lower_coverage", "Unadjusted"),
                  unadjusted_distance=("lower_distance", "Unadjusted"))
    sliced["method"] = sliced.metric.map(lambda key: labels[key][1])
    sliced["metric"] = sliced.metric.map(lambda key: labels[key][0])
    r = main.merge(sliced, on=["k", "metric", "method"], validate="one_to_one")
    assert len(r) == 24
    r = r.rename(columns={"mean":"slice_estimate", "sem":"slice_qmc_se", "count":"slice_scrambles"})
    r["direct_minus_slice"] = r.estimate - r.slice_estimate
    r["combined_numerical_se"] = np.hypot(r.qmc_se, r.slice_qmc_se)
    r[["k","metric","method","estimate","qmc_se","slice_estimate","slice_qmc_se","slice_scrambles",
       "direct_minus_slice","combined_numerical_se"]].to_csv(out / "selection_crosscheck.csv", index=False)


def configuration(workers, scrambles):
    inputs = [*sorted((STUDY/"inputs").glob("*.csv")), STUDY/"gaussian_moments.py", STUDY/"region_moments.cpp",
              STUDY/"operating_characteristics.py", STUDY/"read_empirical.R", PRODUCTION/"production_records.rds"]
    return dict(worker_limit=workers, linear_algebra_threads=1, scrambles=scrambles,
        levels={k: dict(outer_power=v[0], inner_power=v[1]) for k,v in RESOLUTIONS.items()},
        python_numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__,
        family="22 native ordered rule rows. Seven memberships used for reporting after selection.",
        conditioning="Allocation, baseline and realized cross-fitting folds from native replicate 1 at each k.",
        covariance="Exact conditional seven-coordinate Gaussian operator; known balanced stratum MD covariance.",
        limits="Ideal Gaussian multiplier MR and IJ; compare separately with native finite-bank empirical results.",
        probabilities="Selection and availability over all states. Target quantities conditional on a valid result.",
        mixture=dict(nominal_weight=WEIGHTS[0], tilted_weight=WEIGHTS[1], tilted_node_fraction=.25,
            shift="Minimum-norm Gaussian coordinate shift setting all four clinical MD means to zero.",
            weighting="Averaged mixture importance ratios, normalized target-specific pooled numerator/denominator."),
        seeds=dict(outer="1011709 + 3091*scramble + 127*(k+1) + 11*component",
                   inner="510079 + 1861*scramble + 157*(k+1) + bitmask_of_qualified_native_rows"),
        sources_sha256={str(f.relative_to(STUDY.parent.parent)):hashlib.sha256(f.read_bytes()).hexdigest() for f in inputs})


def run_task(params):
    level, k, r, out = params
    outer, inner = RESOLUTIONS[level]
    answer = integrate(k, outer, inner, r)
    answer["resolution"] = level
    dst = out / f"{level}_k{k}_scramble{r}.csv"
    pending = dst.with_suffix(".tmp.csv")
    answer.to_csv(pending, index=False)
    os.replace(pending, dst)
    return str(dst)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels", nargs="+", choices=RESOLUTIONS, default=list(RESOLUTIONS))
    p.add_argument("--scrambles", type=int, default=8)
    p.add_argument("--workers", type=int, default=10)
    p.add_argument("--output", type=Path, default=RESULTS)
    p.add_argument("--cache", type=Path, help="Persistent checkpoint cache; default is temporary.")
    p.add_argument("--resume", action="store_true", help="Reuse checkpoint files from identical inputs.")
    args = p.parse_args()
    if args.scrambles < 2 or not 1 <= args.workers <= 12:
        p.error("Choose at least two scrambles and one to twelve workers.")
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    config = configuration(args.workers, args.scrambles)
    with tempfile.TemporaryDirectory(prefix="forestsearch-dina-quadrature-") as scratch:
        cache = args.cache if args.cache is not None else Path(scratch)
        if args.resume and args.cache is None:
            p.error("--resume requires an explicit --cache directory.")
        cache.mkdir(parents=True, exist_ok=True)
        signature = {k: config[k] for k in ("levels", "sources_sha256")}
        stamp = cache / "signature.json"
        if stamp.exists():
            if json.loads(stamp.read_text()) != signature:
                raise ValueError("Cache inputs have changed. Choose a fresh cache directory.")
        elif any(cache.iterdir()):
            raise ValueError("An existing checkpoint cache has no input signature.")
        else:
            stamp.write_text(json.dumps(signature, indent=2) + "\n")
        execute(args, out, cache)
    (out/"quadrature_configuration.json").write_text(json.dumps(config, indent=2) + "\n")


def execute(args, out, cache):
    sim = empirical()
    sim.to_csv(out / "empirical_by_winner.csv", index=False)
    tasks = [(level, k, r, cache) for level in args.levels for k in (-1, 0, 1) for r in range(args.scrambles)]
    pending = [t for t in tasks if not args.resume or not (cache / f"{t[0]}_k{t[1]}_scramble{t[2]}.csv").exists()]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for path in pool.map(run_task, pending, chunksize=1):
            print("Completed", Path(path).name, flush=True)
    rows = [pd.read_csv(cache / f"{lv}_k{k}_scramble{r}.csv") for lv,k,r,_ in tasks]
    raw = pd.concat(rows, ignore_index=True)
    export(raw, sim, out)
    settings = raw[["resolution", "k", "scramble", "rank", "tilt_norm", "nominal_nodes",
                    "tilted_nodes", "inner_power", "total_weight"]].drop_duplicates()
    settings.to_csv(out / "integration_settings.csv", index=False)


if __name__ == "__main__":
    main()
