"""Conditional fitted-HC3, native DINA unadjusted one-sided lower bound.

Integrate one Gaussian common treatment shift in closed form. A scrambled
Sobol rule integrates the remaining Gaussian and residual chi-square law.
No learner is fitted at integration nodes.
"""

import argparse
import os
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
import pandas as pd
from scipy.special import gammaincinv, ndtr, ndtri
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
STRATA = ["11", "10", "01", "00"]
SIZES = np.array([20, 40, 80, 260])
COORDS = ["b0", "b1", "b2", "d11", "d10", "d01", "d00"]
X = np.array([[1, 1, 1], [1, 1, 0], [1, 0, 1], [1, 0, 0]])
CRIT = ndtri(.95)
METRICS = ["availability_pct", "lower_coverage_pct", "lower_distance", "bias"]
TARGETS = ["selected", "complement"]


def population(k):
    """Linear conditional coordinate map on means of nonempty design cells."""
    data = pd.read_csv(HERE / "inputs/design.csv", dtype={"stratum": str}).query("k == @k")
    grouped = data.groupby(["stratum", "A", "fold"], sort=True)
    if grouped[COORDS].nunique().to_numpy().max() != 1:
        raise ValueError("Subject outcome weights vary within a design cell")
    cells = grouped[COORDS].first().assign(count=grouped.size()).reset_index()
    n = cells["count"].to_numpy()
    arm = cells.A.to_numpy()
    s = cells.stratum.map(dict(zip(STRATA, range(4)))).to_numpy()
    cell = np.eye(4)[s]
    np.testing.assert_array_equal(n @ cell, SIZES)
    np.testing.assert_array_equal((n * arm) @ cell, SIZES / 2)
    gamma = np.array([8, 2 + 1.5 * np.sqrt(8) * max(k, 0),
                      3 + 1.25 * np.sqrt(8) * max(-k, 0), 1])
    op = cells[COORDS].to_numpy() * n[:, None]
    side = (2 * arm - 1) * np.sqrt(n / 400)
    # Use early Sobol coordinates for clinical contrast differences and DINA
    # scores, then complete an orthonormal basis for all remaining cell means.
    load = 10 * op / np.sqrt(n[:, None])
    axes = np.column_stack([side, load[:, [3, 4, 5, 0, 1, 2]]])
    assert np.linalg.matrix_rank(axes) == 7
    Q, _ = np.linalg.qr(axes, mode="complete")
    np.testing.assert_allclose(abs(Q[:, 0] @ side), 1, atol=1e-12)
    slope = load.T @ side
    np.testing.assert_allclose(slope[3:], 1, atol=1e-13)
    mask = pd.read_csv(HERE / "inputs/family.csv")[["s" + z for z in STRATA]].to_numpy()
    weights = mask * SIZES / (mask @ SIZES)[:, None]
    disc = weights @ X
    ds = disc @ slope[:3]
    if min(ds) <= 0:
        raise ValueError("Cannot use rising entry thresholds on this design")
    dfs = (n - 1) @ cell
    return n, arm, cell, s, op, gamma, Q[:, 1:], mask, weights, disc, ds, dfs


def slice_weights(coef, weights, disc, ds):
    """Disjoint winner intervals in the common shift, including native ties."""
    md = coef[:, 3:] @ weights.T
    enter = np.maximum(-md, -(coef[:, :3] @ disc.T) / ds)
    order = np.argsort(-md, axis=1, kind="stable")
    at = np.take_along_axis(enter, order, axis=1)
    upper = np.column_stack([np.full(len(md), np.inf), np.minimum.accumulate(at, axis=1)[:, :-1]])
    lower = np.minimum(upper, at)
    inv = np.argsort(order, axis=1)
    a = np.take_along_axis(lower, inv, axis=1)
    b = np.take_along_axis(upper, inv, axis=1)
    mass = ndtr(b) - ndtr(a)
    np.testing.assert_allclose(mass.sum(axis=1) + ndtr(enter.min(axis=1)), 1, atol=1e-12)
    first = (np.exp(-.5*a*a) - np.exp(-.5*b*b)) / np.sqrt(2*np.pi)
    return a, b, mass, first


def fitted_point_scale(active, arm_sum, sums2):
    count_arm = (active @ SIZES) / 2
    arm0 = arm_sum[0] @ active.T
    arm1 = arm_sum[1] @ active.T
    md = (arm1 - arm0) / count_arm
    rss_h = sums2 @ active.T - (arm0*arm0 + arm1*arm1) / count_arm
    if rss_h.min() < 0:
        raise ArithmeticError("Negative fitted within-arm residual sum of squares")
    return md, np.sqrt(rss_h) / (count_arm - 1)


def check_norms():
    """Recover the subject-level HC3 influence norm on a deterministic response."""
    data = pd.read_csv(HERE / "inputs/design.csv", dtype={"stratum": str}).query("k == 0")
    y = np.sin(data.id.to_numpy()) + data.A.to_numpy() * (1 + data.id.to_numpy() % 7)
    arm = data.A.to_numpy()
    idx = data.stratum.map(dict(zip(STRATA, range(4)))).to_numpy()
    buckets = np.eye(4)[idx]
    arm_sum = [y[arm == a] @ buckets[arm == a] for a in range(2)]
    mask = pd.read_csv(HERE / "inputs/family.csv")[["s" + z for z in STRATA]].to_numpy()
    target = np.vstack([mask, 1-mask])
    target = target[target.any(axis=1)]
    md, scale = fitted_point_scale(target, arm_sum, (y*y) @ buckets)
    for j, m in enumerate(target):
        v = [y[(arm == a) & (m[idx] == 1)] for a in range(2)]
        raw = np.concatenate([(2*a-1) * (v[a]-v[a].mean())/(len(v[a])-1) for a in range(2)])
        np.testing.assert_allclose([md[j], scale[j]], [v[1].mean()-v[0].mean(), np.linalg.norm(raw)],
                                   atol=5e-14, rtol=0)


def integrate_job(args):
    gap, index, pmin, pmax = args
    n, arm, cell, s, op, gamma, basis, mask, weights, disc, ds, dfs = population(gap)
    seq = qmc.Sobol(basis.shape[1] + 4, scramble=True, seed=3036201 + 401*gap + index)
    # Each stratum has common residual variance. Pool chi-squares from both
    # arms' fold cells because all target arms have the same count within H.
    dims = basis.shape[1]
    counts = np.array([n[arm == j] @ cell[arm == j] for j in range(2)])
    np.testing.assert_array_equal(counts[0], counts[1])
    sets = [mask, 1 - mask]
    tr = [m @ (SIZES * gamma) / np.maximum(1, m @ SIZES) for m in sets]
    valid = [m.sum(axis=1) != 0 for m in sets]
    sum_stats = np.zeros((2, len(METRICS)))
    rows = []
    step = 2**min(pmin, 11)
    eps = np.finfo(float).eps
    for stop in range(step, 2**pmax + 1, step):
        u = np.clip(seq.random(step), eps, 1-eps)
        normal = ndtri(np.column_stack((u[:, :6], u[:, 10:])))
        assert normal.shape[1] == dims
        y = arm * gamma[s] + (normal @ basis.T) * (10 / np.sqrt(n))
        # Residual sum of squares after subtracting each fold-cell mean.
        rss = 200 * gammaincinv(dfs / 2, u[:, 6:10])
        coef = y @ op
        a, b, mass, first = slice_weights(coef, weights, disc, ds)
        arm_sum = [(y[:, arm == j] * n[arm == j]) @ cell[arm == j] for j in range(2)]
        sums2 = (y*y * n) @ cell + rss
        for t, m in enumerate(sets):
            keep = valid[t]
            active = m[keep]
            md, scale = fitted_point_scale(active, arm_sum, sums2)
            dist = CRIT * scale
            a1, b1 = a[:, keep], b[:, keep]
            p = mass[:, keep]
            # The fitted HC3 scale is invariant to a constant shift within
            # arm. Along this axis the lower bound has slope exactly one.
            cap = tr[t][keep] + dist - md
            covered = ndtr(np.clip(cap, a1, b1)) - ndtr(a1)
            sums = [p.sum(), covered.sum(), np.sum(p * dist),
                    np.sum(p * (md - tr[t][keep]) + first[:, keep])]
            sum_stats[t] += sums
        if stop >= 2**pmin and stop & (stop - 1) == 0:
            for t, target in enumerate(TARGETS):
                denom = sum_stats[t, 0]
                for h, method in enumerate(METRICS):
                    den = stop if h == 0 else denom
                    num = sum_stats[t,h] * (100 if h < 2 else 1)
                    rows.append(dict(k=gap, target=target, metric=method, power=int(np.log2(stop)),
                                     scramble=index + 1, nodes=stop, numerator=num/stop,
                                     denominator=den/stop))
    return rows


def export(data, destination):
    output = []
    for (k, target, metric, power), group in data.groupby(["k","target","metric","power"]):
        den = group.denominator.to_numpy()
        num = group.numerator.to_numpy()
        est = sum(num) / sum(den)
        resid = (num - est*den) / den.mean()
        previous = data[(data.k == k) & (data.target == target) & (data.metric == metric) &
                        (data.power == power-1)].sort_values("scramble")
        row = dict(k=k, target=target, method="Unadjusted fitted HC3", metric=metric, power=power,
                   nodes_per_scramble=2**power, scrambles=len(den), estimate=est,
                   scramble_se=resid.std(ddof=1) / np.sqrt(len(den)), valid_mass=den.mean(),
                   preceding_power_change=np.nan, paired_change_se=np.nan)
        if len(previous):
            old_den = previous.denominator.to_numpy()
            old_num = previous.numerator.to_numpy()
            prev = sum(old_num) / sum(old_den)
            old_resid = (old_num - prev*old_den) / old_den.mean()
            row["preceding_power_change"] = est - prev
            row["paired_change_se"] = (resid-old_resid).std(ddof=1) / np.sqrt(len(den))
        output.append(row)
    out = pd.DataFrame(output)
    with tempfile.NamedTemporaryFile(mode="w", dir=destination.parent, delete=False) as tmp:
        out.to_csv(tmp, index=False)
    Path(tmp.name).replace(destination)
    print(out[out.power == out.power.max()].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--scrambles", type=int, default=8)
    parser.add_argument("--min-power", type=int, default=14)
    parser.add_argument("--max-power", type=int, default=17)
    parser.add_argument("--output", type=Path, default=HERE / "results/fitted_ordinary.csv")
    cfg = parser.parse_args()
    if cfg.workers < 1 or cfg.scrambles < 2 or not 10 <= cfg.min_power <= cfg.max_power <= 22:
        parser.error("Require positive worker count, >=2 scrambles, and powers in [10,22].")
    check_norms()
    jobs = [(k,i,cfg.min_power,cfg.max_power) for k in (-1,0,1) for i in range(cfg.scrambles)]
    with ProcessPoolExecutor(max_workers=cfg.workers) as pool:
        data = pd.DataFrame(row for group in pool.map(integrate_job,jobs) for row in group)
    export(data,cfg.output)
