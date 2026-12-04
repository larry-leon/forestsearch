"""Gaussian winning-region moments for native fixed-family maxeff and a common floor."""
import ctypes
import functools
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from numpy.ctypeslib import ndpointer
from scipy.special import ndtri
from scipy.stats import qmc


@functools.lru_cache(maxsize=1)
def _kernel():
    directory = tempfile.TemporaryDirectory(prefix="forestsearch-dina-moments-")
    library = Path(directory.name) / "region.so"
    src = Path(__file__).resolve().with_name("region_moments.cpp")
    subprocess.run(["c++", "-O3", "-std=c++11", "-fPIC", "-shared", src, "-o", library], check=True)
    loaded = ctypes.CDLL(str(library))
    function = loaded.dina_region_moments
    array = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    order = ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    function.argtypes = [ctypes.c_int] * 4 + [array] * 4 + [order] + [array] * 3
    function.restype = None
    first_only = loaded.dina_region_first
    first_only.argtypes = function.argtypes[:-1]
    first_only.restype = None
    return function, directory, first_only


def _integration_basis(lines):
    """Orthonormal ranking span with a final direction crossing nonparallel faces."""
    _, singular, right = np.linalg.svd(lines, full_matrices=False)
    if not len(singular):
        return np.empty((lines.shape[1], 0))
    rank = np.sum(singular > max(lines.shape) * np.finfo(float).eps * singular[0])
    basis = right[:rank].T
    if rank < 2:
        return basis
    coords = lines @ basis
    differences = np.array([coords[j] - coords[i] for j in range(len(coords)) for i in range(j)])
    lengths = np.linalg.norm(differences, axis=1)
    usable = lengths > np.finfo(float).eps * max(lines.shape) * singular[0]
    if not np.any(usable):
        return basis
    planes = differences[usable] / lengths[usable, None]
    directions = np.random.default_rng(740315).standard_normal((192, rank))
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    direction = directions[np.argmax(np.min(np.abs(planes @ directions.T), axis=0))]
    # Householder sends the last basis coordinate to +/- the selected direction.
    v = direction.copy()
    v[-1] += 1 if v[-1] >= 0 else -1
    return basis @ (np.eye(rank) - 2 * np.outer(v, v) / (v @ v))


class GaussianReplay:
    """One realized, ordered family. Loadings use the same independent N(0,I) basis."""

    def __init__(self, rank_load, target_load=None, floor=0., power=9, seed=681204):
        self.rank_load = np.array(rank_load, dtype=float, copy=True)
        if self.rank_load.ndim != 2 or not np.isfinite(self.rank_load).all():
            raise ValueError("Expected a finite candidate-by-latent ranking loading matrix.")
        self.groups, self.latents = self.rank_load.shape
        self.floor = floor
        if floor is not None and not np.isfinite(floor):
            raise ValueError("Use a finite common floor or None for an unrestricted maximum.")
        if not isinstance(power, (int, np.integer)) or not 0 <= power <= 24:
            raise ValueError("power must be an integer from 0 to 24")
        self.target_load = self.rank_load if target_load is None else np.asarray(target_load, dtype=float)
        self.origin = np.zeros(self.latents)
        # With no floor, remove the common loading from the ranking inequalities.
        # Target perturbations retain the original common component.
        if floor is None and self.groups:
            self.origin = self.rank_load[0].copy()
        lines = self.rank_load - self.origin
        if floor is not None:
            lines = np.vstack((lines, np.zeros(self.latents)))
        self.basis = _integration_basis(lines)
        self.dimension = self.basis.shape[1]
        self.lines = len(lines)
        if self.dimension:
            projected = lines @ self.basis
            self.slopes = np.ascontiguousarray(projected[:, -1])
            self.order = np.argsort(self.slopes, kind="stable").astype(np.int32)
            if self.dimension == 1:
                self.nodes = np.empty((1, 0))
            else:
                unit = qmc.Sobol(self.dimension - 1, scramble=True, seed=seed).random_base2(power)
                self.nodes = np.ascontiguousarray(ndtri(np.clip(unit, np.finfo(float).eps / 2,
                                                                1 - np.finfo(float).eps / 2)))
            self.offsets = np.ascontiguousarray(self.nodes @ projected[:, :-1].T)

    def _means(self, values):
        values = np.atleast_2d(np.asarray(values, dtype=float))
        if values.ndim != 2 or values.shape[1] != self.groups or not np.isfinite(values).all():
            raise ValueError("Expected a finite state-by-candidate ranking mean matrix.")
        return values

    def winners(self, rank_mean):
        mu = self._means(rank_mean)
        if not self.groups:
            return np.full(len(mu), -1, dtype=int)
        h = np.argmax(mu, axis=1)
        if self.floor is not None:
            h[mu[np.arange(len(h)), h] < self.floor] = -1
        return h

    def winning_moments(self, rank_mean, include_second=True):
        """Return unnormalized region probabilities and first/second projected moments.

        The final region is no winner. Its moments are zero for unrestricted maxima.
        The projected latent vector is u = basis.T @ z in column notation.
        """
        mu = self._means(rank_mean)
        n = len(mu)
        d = self.dimension
        h = self.winners(mu)
        if not self.groups or not d:
            p = np.zeros((n, self.groups + 1))
            p[np.arange(n), h] = 1
            second = np.zeros((n, self.groups + 1, d, d)) if include_second else None
            return p, np.zeros((n, self.groups + 1, d)), second
        means = mu if self.floor is None else np.column_stack((mu, np.full(n, self.floor)))
        p = np.zeros((n, self.lines))
        m = np.zeros((n, self.lines, d))
        args = (n, self.lines, d, len(self.nodes), np.ascontiguousarray(means),
                self.offsets, self.nodes, self.slopes, self.order, p, m)
        q = None
        if include_second:
            q = np.zeros((n, self.lines, d, d))
            _kernel()[0](*args, q)
        else:
            _kernel()[2](*args)
        p /= len(self.nodes)
        m /= len(self.nodes)
        # The total moments of all regions are exactly 0 and I. Use these
        # identities as control variates in the predetermined observed region.
        m[np.arange(n), h] -= m.sum(axis=1)
        if include_second:
            q /= len(self.nodes)
            q[np.arange(n), h] += np.eye(d) - q.sum(axis=1)
        if self.floor is None:
            p = np.pad(p, ((0, 0), (0, 1)))
            m = np.pad(m, ((0, 0), (0, 1), (0, 0)))
            if include_second:
                q = np.pad(q, ((0, 0), (0, 1), (0, 0), (0, 0)))
        return p, m, q

    def evaluate(self, rank_mean, target_mean=None, observed=None, target_load=None, moments=None):
        """Evaluate both MR correction terms and the ideal centered two-term IJ.

        Pass common winning_moments to reuse the expensive integration across targets.
        A missing target mean or loading excludes that winner from its target's usable set.
        """
        mu = self._means(rank_mean)
        n, g = mu.shape
        h = self.winners(mu) if observed is None else np.asarray(observed)
        if h.shape != (n,) or h.dtype.kind not in "iu" or np.any(h < -1) or np.any(h >= g):
            raise ValueError("observed must give one 0-based native row or -1 per state")
        val = mu if target_mean is None else np.atleast_2d(np.asarray(target_mean, dtype=float))
        load = self.target_load if target_load is None else np.asarray(target_load, dtype=float)
        if val.shape != mu.shape or load.shape != self.rank_load.shape:
            raise ValueError("Target means and loadings must align with ranking rows.")
        p, first, second = self.winning_moments(mu) if moments is None else moments
        d = self.dimension
        if p.shape != (n, g + 1) or first.shape != (n, g + 1, d) or second.shape != (n, g + 1, d, d):
            raise ValueError("Supplied region moments do not match this batch.")
        out = {"winner": h, "winner_probability": p[:, :g], "p_no_winner": p[:, g]}
        for key in ("naive", "mr", "ordinary", "ij", "ij_raw", "selection_bias", "fixed_bias"):
            out[key] = np.full(n, np.nan)
        out["p_usable"] = np.zeros(n)
        if not g:
            return out
        finite = np.isfinite(load).all(axis=1)
        valid = np.isfinite(val) & finite
        load = np.where(finite[:, None], load, 0.)
        u = load @ self.basis
        v = load - u @ self.basis.T
        j = np.maximum(h, 0)
        fixed_ok = (h >= 0) & valid[np.arange(n), j]
        valid &= fixed_ok[:, None]
        weights = p[:, :g] * valid
        den = weights.sum(axis=1)
        out["p_usable"] = den
        use = den > 0
        safe = np.where(use, den, 1.)
        first = first[:, :g]
        second = second[:, :g]
        ubar = np.einsum("ngd,ng->nd", first, valid) / safe[:, None]
        selection = np.einsum("ngd,gd,ng->n", first, u, valid) / safe
        fixed = np.einsum("nd,nd->n", ubar, u[j])
        w = (np.einsum("ngab,gb,ng->na", second, u, valid) +
             np.einsum("ngab,nb,ng->na", second, u[j], valid)) / safe[:, None]
        w -= ubar * (selection + fixed)[:, None]
        orthogonal = (weights @ v) / safe[:, None] + v[j]
        scale = np.sqrt(np.einsum("nd,nd->n", w, w) + np.einsum("nr,nr->n", orthogonal, orthogonal))
        ordinary = np.linalg.norm(load[j], axis=1)
        naive = val[np.arange(n), j]
        out["naive"][fixed_ok] = naive[fixed_ok]
        out["ordinary"][fixed_ok] = ordinary[fixed_ok]
        out["selection_bias"][use] = selection[use]
        out["fixed_bias"][use] = fixed[use]
        out["mr"][use] = naive[use] - selection[use] - fixed[use]
        out["ij_raw"][use] = scale[use]
        out["ij"][use] = np.where(scale[use] > 0, scale[use], ordinary[use])
        return out
