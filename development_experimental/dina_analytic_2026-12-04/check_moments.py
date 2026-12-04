"""Validate ideal Gaussian MR and IJ against closed forms, adaptive quadrature and direct integration."""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr, ndtri
from scipy.stats import qmc

from gaussian_moments import GaussianReplay


HERE = Path(__file__).resolve().parent
CHECKS = []


def check(case, quantity, actual, reference, atol):
    err = abs(actual - reference)
    CHECKS.append((case, quantity, float(actual), float(reference), float(err), atol))
    if not err <= atol:
        raise AssertionError(f"{case} {quantity}: {actual} vs {reference}, error {err} > {atol}")


def phi(x):
    return np.exp(-x*x/2) / np.sqrt(2*np.pi)


def closed_forms():
    # Native two-candidate unrestricted calculation. Its bias is tau*phi(gap/tau).
    # For the induced target the difference in target loading replaces tau.
    a = np.array([[1.5, .2, 0], [.3, .85, 0]])
    b = np.array([[.4, -.2, .57], [.71, .9, -.31]])
    delta = a[0] - a[1]
    sigma = np.linalg.norm(delta)
    e = delta / sigma
    for gap in (0., .7, -1.3):
        mu = np.array([[gap, 0.]])
        h = int(gap < 0)
        c = -gap / sigma
        p = ndtr(-c)
        engine = GaussianReplay(a, floor=None)
        m = engine.winning_moments(mu)
        for label, load in (("subgroup", a), ("induced target", b)):
            out = engine.evaluate(mu, target_load=load, moments=m)
            case = f"two unrestricted {label}, gap {gap}"
            sb = ((load[0] - load[1]) @ e) * phi(c)
            ij = load[h] + p*load[0] + (1-p)*load[1] + c*phi(c)*((load[0]-load[1]) @ e)*e
            check(case, "first winner probability", m[0][0, 0], p, 1e-12)
            check(case, "selection bias", out["selection_bias"][0], sb, 1e-12)
            check(case, "fixed bias", out["fixed_bias"][0], 0., 1e-12)
            check(case, "MR", out["mr"][0], mu[0,h]-sb, 1e-12)
            check(case, "IJ", out["ij"][0], np.linalg.norm(ij), 1e-12)

    # Stable selection gives exact multiplier variance FOUR times ordinary variance.
    eng = GaussianReplay(a[:1], floor=None)
    out = eng.evaluate([[.1]], target_load=b[:1])
    check("stable identity", "IJ variance / ordinary variance", (out["ij"][0]/out["ordinary"][0])**2, 4., 1e-13)
    # Under an active floor a single candidate is only conditionally identified.
    eng = GaussianReplay([[1.7, 0., 0.]])
    mu = [[.4]]
    lam = phi(-.4/1.7) / ndtr(.4/1.7)
    var = 1 + (-.4/1.7)*lam - lam**2
    out = eng.evaluate(mu, target_load=[[.5, 1., -.2]])
    check("singleton active floor", "usable", out["p_usable"][0], ndtr(.4/1.7), 1e-14)
    check("singleton active floor", "fixed bias", out["fixed_bias"][0], .5*lam, 1e-14)
    check("singleton active floor", "IJ", out["ij"][0], 2*np.sqrt((.5*var)**2 + 1.04), 1e-13)


def independent_integrals(mu, sd, target):
    """Integrate each winner conditional on its own score. Two independent ranking coordinates."""
    total = np.zeros(9)
    fixed = target[np.argmax(mu)]
    for winner in (0,1):
        if not np.isfinite(target[winner]).all():
            continue
        other = 1 - winner

        def integrate(zwin):
            limit = (mu[winner] + sd[winner]*zwin - mu[other]) / sd[other]
            p = ndtr(limit)
            first = np.zeros(3)
            first[winner] = zwin*p
            first[other] = -phi(limit)
            second = np.zeros((3,3))
            second[winner,winner] = zwin*zwin*p
            second[other,other] = p - limit*phi(limit)
            second[winner,other] = second[other,winner] = -zwin*phi(limit)
            second[2,2] = p
            return phi(zwin)*np.r_[p, first@target[winner], first@fixed,
                                    first, second@(fixed+target[winner])]

        area, err = quad_vec(integrate, -mu[winner]/sd[winner], np.inf, epsabs=2e-13, epsrel=2e-13)
        assert err < 2e-12
        total += area
    p = total[0]
    _, sb, fb, *rest = total/p
    cov = np.asarray(rest[3:]) - np.asarray(rest[:3])*(sb+fb)
    return dict(p_usable=p, selection_bias=sb, fixed_bias=fb, ij=np.linalg.norm(cov))


def independent_check():
    mu = np.array([.82, .31])
    sd = np.array([1.1,.77])
    a = np.c_[np.diag(sd), [0.,0.]]
    engine = GaussianReplay(a, power=15, seed=107)
    m = engine.winning_moments(mu)
    for name,t in [("subgroup",a), ("complement",np.array([[.5,-.2,.8],[.2,.3,-.4]])),
                   ("missing rival complement",np.array([[.5,-.2,.8],[np.nan]*3]))]:
        ref = independent_integrals(mu, sd, t)
        val = engine.evaluate(mu, target_load=t, moments=m)
        for metric in ref:
            check("adaptive quadrature "+name, metric, val[metric][0], ref[metric], .001)
    # Missing observed target and absent observed winner must be reported separately.
    out = engine.evaluate(mu, target_load=np.array([[np.nan]*3,[.1,.2,.4]]), moments=m)
    assert np.isnan(out["ij"][0]) and not out["p_usable"][0]
    out = engine.evaluate([[-5., -7.]])
    assert out["winner"][0] == -1 and np.isnan(out["mr"][0]) and out["p_no_winner"][0] > .999


def native_family():
    # Focused numerical integration of one fixed full native clinical family.
    # Check all ordered rows including repeated rules and the empty complement.
    masks = np.loadtxt(HERE/"inputs"/"family.csv", delimiter=",", dtype=int, skiprows=1, usecols=(2,3,4,5))
    sizes = np.array([20,40,80,260])
    proportions = masks*sizes
    proportions = proportions / proportions.sum(axis=1, keepdims=True)
    a = proportions * np.sqrt(400/sizes)
    comp = (1-masks)*sizes
    comp = np.divide(comp, comp.sum(axis=1, keepdims=True), out=np.full(comp.shape, np.nan),
                     where=comp.sum(axis=1,keepdims=True)>0)
    b = comp * np.sqrt(400/sizes)
    beta = np.array([5.3,.2,.7,-.5])
    mu = proportions @ beta
    cm = comp @ beta
    h = np.argmax(mu)
    # Independently classify raw 4-dimensional Sobol points with numpy, then compute
    # the original residual/multiplier covariance directly on each usable set.
    def direct(power, seed, load, vals):
        z = ndtri(qmc.Sobol(4, scramble=True, seed=seed).random_base2(power))
        total = np.zeros(11)
        for block in np.array_split(z, 16):
            score = mu + block @ a.T
            w = np.argmax(score, axis=1)
            ok = (score[np.arange(len(w)), w]>=0) & np.isfinite(vals[w])
            w, block = w[ok], block[ok]
            inc = np.einsum("ij,ij->i", block, load[w])
            fixed = block @ load[h]
            total += np.r_[len(w), inc.sum(), fixed.sum(), block.sum(axis=0),
                           (inc+fixed)@block]
        count, sb, fb, *parts = total
        mean = (sb+fb)/count
        ij = np.linalg.norm((np.asarray(parts[4:])-mean*np.asarray(parts[:4]))/count)
        return count / len(z), sb/count, fb/count, ij

    expected = {}
    for name,load,vals in (("subgroup",a,mu),("complement",b,cm)):
        expected[name] = np.mean([direct(18, j, load, vals) for j in [751,1490,373,296]], axis=0)
    for power in (8,10,12):
        vals_by_target = {name: [] for name in expected}
        for seed in (87,611,357,173):
            engine = GaussianReplay(a, power=power, seed=seed)
            moments = engine.winning_moments(mu)
            p = moments[0][0]
            duplicates = [j for j in range(len(masks)) if np.any(np.all(masks[:j] == masks[j], axis=1))]
            assert np.all(p[duplicates] == 0) and abs(p.sum()-1)<1e-13
            for name,load,vals in (("subgroup",a,mu),("complement",b,cm)):
                out = engine.evaluate(mu, target_mean=vals, target_load=load, moments=moments)
                vals_by_target[name].append([out[k][0] for k in ("p_usable","selection_bias","fixed_bias","ij")])
        for name in expected:
            for metric,value,ref in zip(("p_usable","selection_bias","fixed_bias","ij"),
                                        np.mean(vals_by_target[name],axis=0),expected[name]):
                tol = {8:.065,10:.035,12:.017}[power]
                check(f"22 native rows, {name}, 4 scrambles x 2^{power}",metric,value,ref,tol)


def degeneracy():
    a = [[1.,1.], [1.,1.], [1.,1.]]
    eng = GaussianReplay(a)
    m = eng.winning_moments([[.2,.2,-1],[-.1,-.2,-.1]])
    check("duplicate and parallel lines", "duplicate mass", np.max(m[0][:,1:3]), 0., 0.)
    eng = GaussianReplay(np.zeros((2, 3)))
    out = eng.evaluate([[0,0],[-.1,-.2]], target_load=[[0,2,1],[0,1,1]])
    assert list(out["winner"]) == [0,-1] and list(out["p_usable"]) == [1,0]
    check("rank-zero floor equality", "IJ", out["ij"][0], 2*np.sqrt(5), 1e-13)
    assert np.isnan(out["mr"][1]) and out["p_no_winner"][1] == 1
    emp = GaussianReplay(np.empty((0,3))).evaluate(np.empty((2,0)))
    assert (emp["winner"] == -1).all() and (emp["p_no_winner"] == 1).all()


if __name__ == "__main__":
    closed_forms()
    independent_check()
    degeneracy()
    native_family()
    with (HERE/"results"/"moment_checks.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("check","quantity","integrated","reference","absolute_difference","tolerance"))
        writer.writerows(CHECKS)
    print(f"Passed {len(CHECKS)} numerical comparisons, native tie, no-winner and missing-target checks.")
