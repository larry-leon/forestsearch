"""Check the ordered 22-row implementation against a seven-identity diagnostic on common nodes."""

import numpy as np
import pandas as pd
from operating_characteristics import BASIS, STRATUM, RESULTS, family, gaussian, nodes
from gaussian_moments import GaussianReplay


def bank_moments(z, which, fixed, coord, center):
    if fixed < 0 or not np.isfinite(center[fixed]):
        return np.full(5, np.nan)
    ok = (which >= 0) & np.isfinite(center[np.maximum(which, 0)])
    usable = z[ok]
    selected = np.einsum("ij,ij->i", usable, coord[which[ok]])
    fixed_bias = usable @ coord[fixed]
    score = selected + fixed_bias
    ij = np.linalg.norm((usable - usable.mean(axis=0)).T @ (score - score.mean()) / len(score))
    return np.array([ok.mean(), selected.mean(), fixed_bias.mean(),
                     center[fixed] - score.mean(), ij])


def run():
    names, _, weights, comp, classes = family()
    first = np.array([np.flatnonzero(classes == j)[0] for j in range(len(names))])
    assert len(first) == 7 and len(weights) == 22
    repeated = np.setdiff1d(np.arange(len(weights)), first)
    z = nodes(4, 15, 19034)
    load = weights * np.sqrt(400. / STRATUM)
    compl = comp * np.sqrt(400. / STRATUM)
    out = []
    for k in (-1, 0, 1):
        mean, outer, _ = gaussian(k)
        states = mean + nodes(7, 5, 48704 + k) @ outer.T
        # Exercise the entire family plus an explicitly enriched no-winner fixture.
        states = np.vstack((states, np.r_[2., 0., 0., -1., -1., -1., -1.], np.r_[-1., 0., 0., 1., 1., 1., 1.]))
        maxerr = 0.
        empty = different = 0
        tied_wins = nonreturn = 0
        for state in states:
            g = (BASIS @ state[:3]) @ weights.T >= 0
            active = np.flatnonzero(g)
            if not len(active):
                empty += 1
                continue
            compact = first[g[first]]
            raw = GaussianReplay(load[active])
            short = GaussianReplay(load[compact])
            score = (weights @ state[3:]) + z @ load.T
            winners = raw.winners(score[:, active])
            winners_short = short.winners(score[:, compact])
            h = raw.winners(state[3:] @ weights[active].T)[0]
            h_short = short.winners(state[3:] @ weights[compact].T)[0]
            raw_rows = np.where(winners < 0, -1, active[winners])
            short_rows = np.where(winners_short < 0, -1, compact[winners_short])
            different += (raw_rows != short_rows).sum()
            assert (active[h] if h >= 0 else -1) == (compact[h_short] if h_short >= 0 else -1)
            assert not np.isin(raw_rows, repeated).any()
            for winner in np.unique(raw_rows[raw_rows >= 0]):
                if (g & (classes == classes[winner])).sum() > 1:
                    tied_wins += (raw_rows == winner).sum()
            nonreturn += (raw_rows < 0).sum()
            for mat, factor in ((weights, load), (comp, compl)):
                centers = mat @ state[3:]
                a = bank_moments(z, winners, h, factor[active], centers[active])
                b = bank_moments(z, winners_short, h_short, factor[compact], centers[compact])
                np.testing.assert_allclose(a, b, atol=1e-13, rtol=1e-13)
                if np.any(np.isfinite(a)):
                    maxerr = max(maxerr, np.nanmax(np.abs(a - b)))
        assert different == 0 and tied_wins > 0 and empty > 0 and nonreturn > 0
        out.append(dict(k=k, test_outer_states=len(states), gaussian_nodes_per_nonempty_family=len(z),
                        raw_rule_rows=22, distinct_memberships=7, empty_families=empty,
                        first_native_row_wins_with_tied_duplicates=tied_wins,
                        no_winner_nodes=nonreturn, differing_node_winners=different,
                        max_fixed_node_two_term_or_ij_difference=maxerr))
    pd.DataFrame(out).to_csv(RESULTS / "duplicate_row_checks.csv", index=False)


if __name__ == "__main__":
    run()
