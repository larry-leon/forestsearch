"""Independent Gaussian integration of observed selection and unadjusted selected outcomes."""
import csv
import os
from pathlib import Path

for library in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[library] = "1"

import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri
from scipy.stats import qmc


HERE = Path(__file__).resolve().parent
COORD = ["b0", "b1", "b2", "d11", "d10", "d01", "d00"]
CAP = ndtri(.95)


def integrate_gap(k, seed):
    data = pd.read_csv(HERE / "inputs/design.csv").query("k == @k")
    weights = data[COORD].to_numpy()
    n = len(data)
    arm = data.A.to_numpy()
    side = (2 * arm - 1) / np.sqrt(n)
    sizes = np.array([20, 40, 80, 260])
    masks = pd.read_csv(HERE / "inputs/family.csv")[["s11", "s10", "s01", "s00"]].to_numpy()
    size = masks @ sizes
    q = masks * sizes / size[:, None]
    g1, g2 = np.all(masks == [1, 1, 0, 0], axis=1), np.all(masks == [1, 0, 1, 0], axis=1)
    gamma = np.array([8., 2 + 1.5 * np.sqrt(8.) * max(k, 0),
                      3 + 1.25 * np.sqrt(8.) * max(-k, 0), 1.])
    subject_gamma = data.stratum.map(dict(zip([11, 10, 1, 0], gamma))).to_numpy()
    mu = weights.T @ (arm * subject_gamma)
    load = 10 * weights.T
    slope = load @ side
    # Removing the independent common contrast T leaves at most six normal directions.
    residual = load - np.outer(slope, side)
    u, sv, _ = np.linalg.svd(residual, full_matrices=False)
    keep = sv > sv[0] * max(residual.shape) * np.finfo(float).eps
    basis = u[:, keep] * sv[keep]
    disc_map = q @ np.array([[1, 1, 1], [1, 1, 0], [1, 0, 1], [1, 0, 0]])
    disc_slope = disc_map @ slope[:3]
    if not (np.allclose(slope[3:], 1, atol=1e-12) and np.min(disc_slope) > 0):
        raise ValueError("The common-shift identities do not hold for the chosen design")
    truth = q @ gamma
    distance = CAP * np.sqrt(np.sum((q @ load[3:])**2, axis=1))
    seq = qmc.Sobol(sum(keep), scramble=True, seed=seed)
    z = ndtri(seq.random_base2(16))
    metrics = ["g1_pct", "g2_pct", "other_pct", "none_pct", "mean_selected_size",
               "unadjusted_bias", "unadjusted_coverage_pct", "unadjusted_distance"]
    sums = np.zeros(len(metrics))
    results = []
    block = 2048
    for start in range(0, len(z), block):
        state = mu + z[start:start + block] @ basis.T
        clinical = state[:, 3:] @ q.T
        discovery = state[:, :3] @ disc_map.T
        enter = np.maximum(-clinical, -discovery / disc_slope)
        order = np.argsort(-clinical, axis=1, kind="stable")
        ordered = np.take_along_axis(enter, order, axis=1)
        earliest = np.minimum.accumulate(ordered, axis=1)
        right = np.column_stack((np.full(len(state), np.inf), earliest[:, :-1]))
        left = np.minimum(ordered, right)
        # Express the disjoint intervals back in the original native row order.
        inverse = np.argsort(order, axis=1)
        a = np.take_along_axis(left, inverse, axis=1)
        b = np.take_along_axis(right, inverse, axis=1)
        p = ndtr(b) - ndtr(a)
        nonselection = ndtr(earliest[:, -1])
        if not np.allclose(p.sum(axis=1) + nonselection, 1, atol=5e-14):
            raise ArithmeticError("Winner-region masses do not sum to one")
        first = (np.exp(-a*a/2) - np.exp(-b*b/2)) / np.sqrt(2*np.pi)
        # L_j = clinical_j + T - distance_j on this slice.
        boundary = np.clip(truth + distance - clinical, a, b)
        covered = ndtr(boundary) - ndtr(a)
        sums += [100*p[:, g1].sum(), 100*p[:, g2].sum(), 100*p[:, ~(g1|g2)].sum(),
                 100*nonselection.sum(), (p*size).sum(), (p*(clinical-truth) + first).sum(),
                 100*covered.sum(), (p*distance).sum()]
        count = start + len(state)
        if count in (2**14, 2**16):
            valid = count - sums[3]/100
            estimates = sums / np.array([count]*4 + [valid]*4)
            results.extend(dict(k=k, residual_nodes=count, scramble=seed, metric=m,
                                estimate=x, min_discovery_slope=disc_slope.min(),
                                max_discovery_slope=disc_slope.max(), residual_rank=sum(keep))
                           for m, x in zip(metrics, estimates))
    return results


if __name__ == "__main__":
    rows = [row for k in [-1, 0, 1] for seed in range(63001, 63009) for row in integrate_gap(k, seed)]
    destination = HERE / "results"
    destination.mkdir(exist_ok=True)
    with (destination / "selection_slice.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(pd.DataFrame(rows).groupby(["k", "residual_nodes", "metric"]).estimate.agg(["mean", "sem"]))
