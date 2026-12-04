"""Ideal ordinary calibration of the native two-term estimator in a realized family."""
from collections import OrderedDict
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gaussian_moments import GaussianReplay


class OrdinaryCalibration:
    """Vectorized Gaussian reference. A single instance represents ONE ordered family.

    Both loading matrices have rows in native order and columns in a shared
    orthonormal latent basis. Missing complement loadings have all-NaN rows.
    A zero anchor width uses independent-of-x numerical nodes centered at x
    (common standardized displacements across states), without density weights.
    """

    def __init__(self, rank_load, complement_load, floor=0., cal_power=10,
                 inner_power=7, seed=853193, anchor_width=2., cache_size=256, proposal_sd=None):
        self.replay = GaussianReplay(rank_load, floor=floor, power=inner_power,
                                     seed=int(seed) + 137)
        self.rank_load = self.replay.rank_load
        self.comp_load = np.asarray(complement_load, dtype=float)
        if self.comp_load.shape != self.rank_load.shape:
            raise ValueError("Complement loadings must match the clinical ledger.")
        if not 0 <= cal_power <= 24 or anchor_width < 0 or cache_size < 0:
            raise ValueError("Invalid calibration resolution, anchor width, or cache size.")
        unit = qmc.Sobol(self.replay.latents, scramble=True, seed=int(seed)).random_base2(cal_power)
        self.z = ndtri(np.clip(unit, 1e-16, 1-1e-16))
        # A wider proposal gives upper-tail roots support at grid corners.
        if proposal_sd is None:
            proposal_sd = 1.5 if anchor_width else 1.
        if not np.isfinite(proposal_sd) or proposal_sd <= 0:
            raise ValueError("Gaussian proposal scale must be positive and finite.")
        self.z *= proposal_sd
        self.log_shape_ratio = -.5*(1-1/proposal_sd**2)*np.einsum("nd,nd->n", self.z, self.z)
        self.increments = self.z @ self.rank_load.T
        self.anchor_width = anchor_width
        self.cache_size = cache_size
        self.cache = OrderedDict()
        self.pinv = np.linalg.pinv(self.rank_load)
        self.loads = {'selected': self.rank_load, 'complement': self.comp_load}
        self.normalized = {}
        for name, load in self.loads.items():
            scales = np.linalg.norm(load, axis=1)
            ok = np.isfinite(scales) & (scales > 0)
            self.normalized[name] = np.divide(load, scales[:, None], where=ok[:, None],
                                               out=np.zeros_like(load))

    def _parent_roots(self, anchor_means):
        """At the proposal center compute parent-selected increment minus both biases."""
        y = anchor_means + self.increments
        h = self.replay.winners(y)
        first_moments = self.replay.winning_moments
        buffers = {name: np.full(len(y), np.nan) for name in self.loads}
        for start in range(0, len(y), 256):
            cut = slice(start, min(start + 256, len(y)))
            pp, mm, _ = first_moments(y[cut], include_second=False)
            first = mm[:, :self.replay.groups]
            j = np.maximum(h[cut], 0)
            for name, load in self.loads.items():
                valid = np.isfinite(load).all(axis=1)
                p = pp[:, :self.replay.groups][:, valid].sum(axis=1)
                reporting = np.where(valid[:, None], load, 0.)
                projected = reporting @ self.replay.basis
                b1 = np.einsum("ngd,gd->n", first, projected)
                b2 = np.einsum("nd,nd->n", first[:, valid].sum(axis=1), projected[j])
                scale = np.linalg.norm(reporting[j], axis=1)
                use = (h[cut] >= 0) & valid[j] & (scale > 0) & (p > 0)
                increment = np.einsum('nd,nd->n', self.z[cut], reporting[j])
                roots = buffers[name][cut]
                roots[use] = (increment[use] - (b1[use] + b2[use])/p[use])/scale[use]
        return h, buffers

    def evaluate(self, rank_mean, complement_mean):
        """Evaluate both targets for a batch of observed states using the ideal law.

        Returned winner indices use the supplied rows (0-based; -1 = none).
        p_usable and winner_probability concern observed-state replay; root_mass
        is the Gaussian mass of finite parent roots. root_ess describes numerical
        importance weights; it is neither a usable multiplier count nor an SE.
        """
        x = self.replay._means(rank_mean)
        c = np.atleast_2d(np.asarray(complement_mean, dtype=float))
        if c.shape != x.shape:
            raise ValueError("Complement means must match observed clinical coordinates.")
        if np.any(np.isfinite(c) != np.isfinite(self.comp_load).all(axis=1)[None, :]):
            raise ValueError("Supply a fixed complement-availability pattern for this family.")
        moments = self.replay.winning_moments(x)
        out = {name: self.replay.evaluate(x, x if name == 'selected' else c,
                                          target_load=load, moments=moments)
               for name, load in self.loads.items()}
        for target in out.values():
            for key in ('q95', 'lower', 'root_mass', 'root_ess', 'anchor_distance'):
                target[key] = np.full(len(x), np.nan)
        if not self.replay.groups:
            return out
        # Numerical centers live in the actual supplied latent basis. Any nonzero
        # component of x outside its loading span is preserved, using direct nodes.
        latent = x @ self.pinv.T
        residual = x - latent @ self.rank_load.T
        tol = 64 * np.finfo(float).eps * max(self.rank_load.shape)
        in_span = np.max(np.abs(residual), axis=1) <= tol*(1+np.max(np.abs(x),axis=1))
        groups = {}
        for i in np.flatnonzero(out['selected']['winner'] >= 0):
            if self.anchor_width and in_span[i]:
                grid = tuple(np.rint(latent[i]/self.anchor_width).astype(int))
                key = ('grid', grid)
                center = self.anchor_width*np.array(grid)
                mean = center @ self.rank_load.T
                shift = latent[i] - center
            else:
                key = ('direct', tuple(x[i]))
                mean = x[i]
                shift = np.zeros(self.replay.latents)
            if key not in groups:
                groups[key] = (mean, [], [])
            groups[key][1].append(i)
            groups[key][2].append(shift)
        for key, (mean, ids, shifts) in groups.items():
            if key not in self.cache:
                bank = self._parent_roots(mean)
                if self.cache_size:
                    self.cache[key] = bank
                    if len(self.cache) > self.cache_size:
                        self.cache.popitem(last=False)
            else:
                bank = self.cache[key]
                self.cache.move_to_end(key)
            h, buffers = bank
            ids = np.asarray(ids)
            for start in range(0, len(ids), 64):
                ix = ids[start:start+64]
                u = np.asarray(shifts[start:start+64])
                logw = u @ self.z.T + self.log_shape_ratio
                w = np.exp(logw - logw.max(axis=1)[:, None])
                total = w.sum(axis=1)
                for name, base in buffers.items():
                    target = out[name]
                    ok = np.isfinite(base)
                    target['anchor_distance'][ix] = np.linalg.norm(u, axis=1)
                    target['root_mass'][ix] = w[:, ok].sum(axis=1)/total
                    if not ok.any():
                        continue
                    ww = w[:, ok]
                    target['root_ess'][ix] = ww.sum(axis=1)**2/np.einsum('ij,ij->i', ww, ww)
                    shifts_by_row = u @ self.normalized[name].T
                    roots = base[ok][None,:] - shifts_by_row[:, h[ok]]
                    order = np.argsort(roots, axis=1)
                    cdf = np.take_along_axis(ww, order, axis=1).cumsum(axis=1)
                    k = np.argmax(cdf >= .95*cdf[:, -1:], axis=1)
                    q = roots[np.arange(len(ix)), order[np.arange(len(ix)), k]]
                    usable = ((target['p_usable'][ix] > 0) & np.isfinite(target['mr'][ix])
                              & (target['ordinary'][ix] > 0))
                    target['q95'][ix[usable]] = q[usable]
                    target['lower'][ix[usable]] = (target['mr'][ix[usable]]
                                                  - target['ordinary'][ix[usable]]*q[usable])
        return out
