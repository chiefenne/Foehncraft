"""Ensemble Kalman inversion of correction fields (D167).

    import numpy as np
    from foehncraft.inversion import RandomField, eki

    field = RandomField(x, y, inside=mask, length=1.0, sigma=0.5, modes=12)
    res = eki(lambda theta: observe(field.values(theta)), y_obs, noise_std,
              n_params=field.modes, ensemble=20, iterations=6, seed=7)
    beta = np.exp(field.values(res.mean))

Needs NumPy (the extra `fields` of the package). A model-correction
field (D104) is found from indirect observations (wall friction,
pressure, velocity profiles) without an adjoint: an ensemble of
parameter vectors θ is run through the forward model G(θ) (in practice a
flow session, D105, started from a converged snapshot), and every member
moves towards the data by the Kalman gain estimated from the ensemble
(Iglesias, Law & Stuart 2013; for turbulence-model corrections Zhang, Xiao,
Luo & He 2022):

    θ_j ← θ_j + C_θG (C_GG + Γ)⁻¹ (y + η_j − G(θ_j)),   η_j ~ N(0, Γ).

The field is parametrised by the leading Karhunen–Loève modes of a
Gaussian random field with a squared-exponential covariance on the cells
of a region, so θ has a few dozen entries whatever the mesh, the prior is
θ ~ N(0, I), and the field is smooth and vanishes outside the region
(β = exp(field) = 1 there). The random numbers come from NumPy's
counter-based Philox generator, keyed by the seed (D47), and the result
records the seed with its history, so an inversion repeats exactly.

No model runs inside the solver: the result is a field (or the expression
that L37 fits to it later), passed back in as `[corrections]` or through a
session.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

__all__ = ["RandomField", "Inversion", "balanced_noise", "bounded_exp", "eki"]


class RandomField:
    """A smooth random field on the cells `inside` (a boolean mask or a
    function of x, y), from the leading Karhunen–Loève modes of a
    squared-exponential covariance σ² exp(−r²/(2ℓ²)), ℓ one length or one
    per axis (lx, ly[, lz]) for fields stretched along a shear layer; `taper` (m) blends
    the field to zero towards the edge of the region, and `condition` (one
    factor in [0, 1] per cell) shields the layers where the model is
    trusted, for example near walls (the conditioned inversion of L37)."""

    def __init__(
        self,
        x: Sequence[float],
        y: Sequence[float],
        *,
        inside: Any,
        length: float | Sequence[float],
        sigma: float,
        modes: int,
        z: Sequence[float] | None = None,
        taper: float = 0.0,
        condition: Sequence[float] | None = None,
    ) -> None:
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.z = np.zeros_like(self.x) if z is None else np.asarray(z, dtype=float)
        mask = inside(self.x, self.y) if callable(inside) else np.asarray(inside, dtype=bool)
        self.mask = np.asarray(mask, dtype=bool)
        idx = np.flatnonzero(self.mask)
        if len(idx) == 0:
            raise ValueError("the region of the random field holds no cell")
        p = np.c_[self.x[idx], self.y[idx], self.z[idx]]
        ell = (
            np.broadcast_to(np.asarray(length, dtype=float), (3,))
            if np.ndim(length) == 0
            else (np.array(list(length) + [1.0] * (3 - len(length)), dtype=float))
        )
        ps = p / ell[None, :]
        d2 = ((ps[:, None, :] - ps[None, :, :]) ** 2).sum(axis=2)
        cov = sigma**2 * np.exp(-0.5 * d2)
        lam, vec = np.linalg.eigh(cov)
        order = np.argsort(lam)[::-1][:modes]
        lam = np.clip(lam[order], 0.0, None)
        # modes scaled so that θ ~ N(0, I) gives the covariance above
        self.basis = vec[:, order] * np.sqrt(lam)[None, :]
        self.energy = float(lam.sum() / max(np.trace(cov), 1e-300))
        self.idx = idx
        self.modes = self.basis.shape[1]
        w = np.ones(len(idx))
        if taper > 0.0:
            # distance to the nearest cell outside the region
            out = np.flatnonzero(~self.mask)
            if len(out):
                q = np.c_[self.x[out], self.y[out], self.z[out]]
                dist = np.full(len(idx), np.inf)
                for k in range(0, len(q), 2048):
                    dk = np.sqrt(((p[:, None, :] - q[None, k : k + 2048, :]) ** 2).sum(axis=2))
                    dist = np.minimum(dist, dk.min(axis=1))
                w = np.clip(dist / taper, 0.0, 1.0)
        if condition is not None:
            # conditioning (L37): a factor per cell in [0, 1] that shields
            # layers where the model is trusted (attached, near-wall)
            c = np.clip(np.asarray(condition, dtype=float), 0.0, 1.0)
            w = w * c[idx]
        self.weight = w

    def values(self, theta: Sequence[float]) -> np.ndarray:
        """The field on every cell (zero outside the region)."""
        t = np.asarray(theta, dtype=float)
        out = np.zeros(len(self.x))
        out[self.idx] = self.weight * (self.basis @ t)
        return out


def bounded_exp(f: np.ndarray, bound: float) -> np.ndarray:
    """β = exp(b tanh(f / b)): exp(f) for small f, kept inside
    (exp(−b), exp(b)), smooth in f so the ensemble update still works."""
    return np.exp(bound * np.tanh(np.asarray(f, dtype=float) / bound))


def balanced_noise(std: Sequence[float], groups: Sequence[int]) -> np.ndarray:
    """Scales the noise of each group of observations (sizes `groups`, in
    order) by sqrt(n / n_smallest), so that every group weighs the same in
    the misfit whatever its number of points."""
    s = np.asarray(std, dtype=float).copy()
    n0 = min(g for g in groups if g > 0)
    i = 0
    for g in groups:
        s[i : i + g] *= np.sqrt(g / n0)
        i += g
    return s


@dataclass
class Inversion:
    """The result of `eki`: the ensemble mean and members of every
    iteration, the observations of the mean, and the misfit history."""

    seed: int
    mean: np.ndarray
    ensemble: np.ndarray
    history: list[dict] = field(default_factory=list)

    def to_json(self) -> dict:
        return {
            "format": "foehncraft.inversion",
            "format_version": 1,
            "method": "ensemble Kalman inversion (Iglesias, Law & Stuart 2013)",
            "generator": "numpy Philox",
            "seed": self.seed,
            "mean": self.mean.tolist(),
            "history": [
                {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in h.items()}
                for h in self.history
            ],
        }


def _misfit(g: np.ndarray, y: np.ndarray, std: np.ndarray) -> float:
    """Root mean square of the residuals in units of their noise."""
    return float(np.sqrt(np.mean(((g - y) / std) ** 2)))


def eki(
    forward: Callable[[np.ndarray], Sequence[float]],
    y: Sequence[float],
    noise_std: Sequence[float] | float,
    *,
    n_params: int,
    ensemble: int = 20,
    iterations: int = 6,
    seed: int = 0,
    prior_std: float = 1.0,
    step: float = 1.0,
    callback: Callable[[int, dict], Any] | None = None,
) -> Inversion:
    """Ensemble Kalman inversion: θ with prior N(0, prior_std² I), data `y`
    with independent noise `noise_std`. `forward(θ)` returns the
    observations of one member. `step` < 1 damps the update (Γ is
    scaled by 1/step, as in the iterative regularising variants).
    Returns the mean and the history (misfit of the mean, the ensemble
    spread, every member's misfit)."""
    yv = np.asarray(y, dtype=float)
    std = np.broadcast_to(np.asarray(noise_std, dtype=float), yv.shape).copy()
    gamma = std**2 / step
    rng = np.random.Generator(np.random.Philox(seed))
    th = rng.standard_normal((ensemble, n_params)) * prior_std
    history: list[dict] = []
    for it in range(iterations + 1):
        g = np.array([np.asarray(forward(t), dtype=float) for t in th])
        mean = th.mean(axis=0)
        rec = {
            "iteration": it,
            "theta_mean": mean.copy(),
            "theta_spread": float(th.std(axis=0).mean()),
            "misfit_members": [_misfit(gj, yv, std) for gj in g],
            "misfit_mean_obs": _misfit(g.mean(axis=0), yv, std),
            "observations_mean": g.mean(axis=0),
        }
        history.append(rec)
        if callback is not None:
            callback(it, rec)
        if it == iterations:
            break
        dt = th - mean
        dg = g - g.mean(axis=0)
        c_tg = dt.T @ dg / (ensemble - 1)
        c_gg = dg.T @ dg / (ensemble - 1)
        eta = rng.standard_normal(g.shape) * np.sqrt(gamma)
        k = np.linalg.solve(c_gg + np.diag(gamma), (yv + eta - g).T)
        th = th + (c_tg @ k).T
    return Inversion(seed=seed, mean=th.mean(axis=0), ensemble=th, history=history)
