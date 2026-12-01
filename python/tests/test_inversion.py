"""Ensemble Kalman inversion (D167): `foehncraft.inversion`."""

import numpy as np
from conftest import needs_native

from foehncraft.inversion import RandomField, balanced_noise, bounded_exp, eki


def test_one_step_on_a_linear_problem_is_the_kalman_posterior():
    # G(θ) = A θ with the prior N(0, I): one step of a large ensemble gives
    # the posterior mean (Aᵀ Γ⁻¹ A + I)⁻¹ Aᵀ Γ⁻¹ y to sampling error
    rng = np.random.default_rng(3)
    a = rng.standard_normal((6, 3))
    y = a @ np.array([0.8, -0.4, 0.3]) + 0.05 * rng.standard_normal(6)
    std = 0.1
    post = np.linalg.solve(a.T @ a / std**2 + np.eye(3), a.T @ y / std**2)
    r = eki(lambda t: a @ t, y, std, n_params=3, ensemble=20000, iterations=1, seed=1)
    assert np.abs(r.mean - post).max() < 0.02, (r.mean, post)


def test_the_misfit_falls_and_the_seed_repeats():
    def forward(t):
        return np.array([t[0] + t[1] ** 2, np.sin(t[1]), t[0] * t[1]])

    y = forward(np.array([0.5, 0.7]))
    a = eki(forward, y, 0.01, n_params=2, ensemble=40, iterations=8, seed=11)
    b = eki(forward, y, 0.01, n_params=2, ensemble=40, iterations=8, seed=11)
    assert np.array_equal(a.mean, b.mean)
    m = [h["misfit_mean_obs"] for h in a.history]
    assert m[-1] < 0.1 * m[0], m
    assert a.to_json()["seed"] == 11


def test_the_random_field_lives_in_its_region():
    x, y = np.meshgrid(np.linspace(0, 4, 41), np.linspace(0, 1, 11))
    x, y = x.ravel(), y.ravel()
    f = RandomField(x, y, inside=lambda x, y: x < 2.0, length=0.5, sigma=0.3, modes=10, taper=0.3)
    v = f.values(np.ones(f.modes))
    assert np.all(v[x >= 2.0] == 0.0)
    assert np.abs(v[x < 1.0]).max() > 0.0
    # the taper: weight 1/3 one cell (0.1) from the edge, 1 from 0.3 inwards
    xi = x[f.idx]
    assert np.allclose(f.weight[np.isclose(xi, 1.9)], 1.0 / 3.0)
    assert np.all(f.weight[xi < 1.65] == 1.0)
    assert 0.9 < f.energy <= 1.0


def test_conditioning_bounds_and_balance():
    x, y = np.meshgrid(np.linspace(0, 2, 21), np.linspace(0, 1, 11))
    x, y = x.ravel(), y.ravel()
    shield = np.clip((y - 0.1) / 0.2, 0.0, 1.0)
    f = RandomField(x, y, inside=x > -1, length=0.5, sigma=1.0, modes=6, condition=shield)
    v = f.values(np.full(f.modes, 3.0))
    assert np.all(v[y <= 0.1] == 0.0) and np.abs(v[y >= 0.3]).max() > 0.0
    b = bounded_exp(np.array([-50.0, -0.01, 0.0, 0.01, 50.0]), np.log(2.5))
    assert abs(b.min() - 0.4) < 1e-9 and abs(b.max() - 2.5) < 1e-9
    assert abs(b[3] - np.exp(0.01)) < 1e-5 and b[2] == 1.0
    s = balanced_noise(np.ones(6), [1, 4, 1])
    assert np.allclose(s, [1, 2, 2, 2, 2, 1])


SST_CAVITY = """
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.05]
cells = [16, 16, 1]
[fluid]
viscosity = 1e-4
[turbulence]
model = "k-omega-sst"
[initial]
turbulence_intensity = 0.05
viscosity_ratio = 10.0
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[output]
vtkhdf = false
wall_csv = false
"""


@needs_native
def test_a_twin_inversion_recovers_its_beta(tmp_path):
    """Synthetic data from a known β of a turbulent cavity: the inversion
    through sessions brings the misfit down to the noise."""
    import foehncraft as fc

    case = tmp_path / "cavity.toml"
    case.write_text(SST_CAVITY)
    with fc.Session(case) as s:
        s.advance(100)
        s.snapshot("base")
        xy = s.get("x", "y")
        field = RandomField(
            xy["x"], xy["y"], inside=lambda x, y: x > -1.0, length=0.4, sigma=0.5, modes=4
        )
        probes = np.arange(0, s.cells, 13)

        def forward(theta):
            s.restore("base")
            s.set(beta=np.exp(field.values(theta)))
            s.advance(40)
            return np.log(s.get("k")[probes])

        truth = np.array([1.0, -0.6, 0.4, 0.2])
        y = forward(truth)
        r = eki(forward, y, 0.01, n_params=4, ensemble=16, iterations=4, seed=5)
    m = [h["misfit_mean_obs"] for h in r.history]
    assert m[-1] < 0.2 * m[0], m
    assert np.abs(r.mean - truth).max() < 0.3, (r.mean, truth)
