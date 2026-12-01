"""Field inversion (D167): β of k-ω SST on the backward-facing step from
the measurements of Driver & Seegmiller (1985).

    python examples/python/inversion_backstep_sst.py [--out DIR] [--image PNG]
        [--ensemble 20] [--iterations 6] [--advance 200] [--seed 7]

k-ω SST puts the reattachment of the step (examples/cases/flow/
backstep_validation.toml, 11 040 cells) at about 6.75 H against the
measured 6.26 H. Here a correction field β on the production of k (D104)
is found from the measured skin friction and pressure on the lower wall
and the velocity profiles at x/H = 1, 4, 6 and 10, with the ensemble
Kalman inversion of `foehncraft.inversion` (D167): β = exp(f) with f a
smooth random field behind the step (20 Karhunen–Loève modes,
correlation lengths 2 H along and 0.5 H across the flow), an ensemble of
fields run through flow sessions (D105) that all start from the snapshot
of the converged plain SST, and the members moved towards the data by the
ensemble Kalman gain. No adjoint and no model inside the solver: β is a
field set through the session.

The observations are taken from the cell fields of the session: the wall
shear from the first cell (ν u_P / y_P, the first cells lie at y⁺ about
1), the wall pressure from the first cell, the profiles from the column
of cells nearest each station. The noise of each observation is the
uncertainty of the experiment where it is given (C_f) and a stated
allowance otherwise (C_p 0.02, u/U_ref 0.03).

Writes DIR/inversion.json (the seed, the history of the misfit and of the
parameters), DIR/beta.npy and the figure: β behind the step, C_f, C_p and
the profiles of the experiment, plain SST and SST with β, and the misfit
over the iterations. About 40 minutes on one core with the defaults.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import foehncraft as fc
import numpy as np
from foehncraft.inversion import RandomField, balanced_noise, bounded_exp, eki

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "examples/studies"))
from backstep_validation import (
    CP_ZERO,
    STATIONS,
    U_STATION,
    X_EXP,
    experiment,
)

NU = 2.7777777777777777e-5
SST = {
    "turbulence.model": "k-omega-sst",
    "turbulence.wall_treatment": "automatic",
    "turbulence.ambient": {"k": 1.5e-4, "omega": 0.54},
    "solver.max_iterations": 100000,
}
REGION = {"x": (0.0, 14.0), "y": (0.0, 2.5)}
# conditioning (L37): no correction within SHIELD[0] of the lower wall,
# full from SHIELD[1] on (in H), and β bounded to (1/2.5, 2.5)
SHIELD = (0.05, 0.3)
BOUND = float(np.log(2.5))


class Step:
    """The step as a session: observations of a β field."""

    def __init__(self, case: Path, advance: int, base_iterations: int = 800):
        self.s = fc.Session(case)
        self.advance = advance
        f = self.s.get("x", "y")
        self.x, self.y = f["x"], f["y"]
        xr = np.round(self.x, 9)
        # the first cell above the lower wall of every column
        self.cols = {}
        for c in np.argsort(self.y):
            k = xr[c]
            if k not in self.cols:
                self.cols[k] = c
        self.wall_x = np.array(sorted(self.cols))
        self.wall_c = np.array([self.cols[k] for k in self.wall_x])
        self.wall_d = self.y[self.wall_c] - np.where(self.wall_x < 0.0, 1.0, 0.0)
        t = time.time()
        self.s.advance(base_iterations)
        self.s.snapshot("sst")
        print(
            f"plain SST: {base_iterations} iterations in {time.time() - t:.0f} s",
            flush=True,
        )

    def column(self, x0: float):
        k = self.wall_x[np.argmin(np.abs(self.wall_x - x0))]
        cells = np.flatnonzero(np.round(self.x, 9) == k)
        return cells[np.argsort(self.y[cells])]

    def fields(self, beta: np.ndarray | None, advance: int | None = None) -> dict:
        self.s.restore("sst")
        if beta is not None:
            self.s.set(beta=beta)
            self.s.advance(advance or self.advance)
        return self.s.get("velocity_x", "pressure", "nu_t")

    def quantities(self, f: dict) -> dict:
        u, p = f["velocity_x"], f["pressure"]
        ref = self.column(U_STATION[0])
        uref = float(np.interp(U_STATION[1], self.y[ref], u[ref]))
        q = 0.5 * uref * uref
        uw = u[self.wall_c]
        cf = NU * uw / self.wall_d / q
        pw = p[self.wall_c]
        cp = (pw - np.interp(CP_ZERO, self.wall_x, pw)) / q
        prof = {}
        for s in STATIONS:
            c = self.column(float(s))
            prof[s] = (self.y[c], u[c] / uref)
        # reattachment: the first sign change of the wall shear after 2 H
        xr = None
        for i in range(len(self.wall_x) - 1):
            if self.wall_x[i] > 2.0 and uw[i] < 0.0 <= uw[i + 1]:
                a, b = uw[i], uw[i + 1]
                xr = float(
                    self.wall_x[i]
                    + (self.wall_x[i + 1] - self.wall_x[i]) * (-a) / (b - a)
                )
                break
        return {"cf": cf, "cp": cp, "profiles": prof, "xr": xr, "uref": uref}


def observation_set(exp: dict):
    """The measured values, their noise and a function that picks the
    same values from the quantities of a run."""
    cf = [(x, c, max(e, 1e-4)) for x, c, e in exp["cf"] if -4.0 <= x <= 30.0]
    cp = [(x, c) for x, c in exp["cp_lower"] if -4.0 <= x <= 30.0]
    prof = [
        (s, y, u) for s in STATIONS for y, u, _ in exp["profiles"][float(s)] if y <= 3.0
    ]
    y = np.array([c for _, c, _ in cf] + [c for _, c in cp] + [u for _, _, u in prof])
    std = np.array([e for _, _, e in cf] + [0.02] * len(cp) + [0.03] * len(prof))
    n = (len(cf), len(cp), len(prof))

    def pick(qn: dict, wall_x: np.ndarray) -> np.ndarray:
        g = [np.interp(x, wall_x, qn["cf"]) for x, _, _ in cf]
        g += [np.interp(x, wall_x, qn["cp"]) for x, _ in cp]
        for s, yy, _ in prof:
            ys, us = qn["profiles"][s]
            g.append(np.interp(yy, ys, us))
        return np.array(g)

    return y, std, n, pick


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT / "output/inversion_backstep")
    ap.add_argument("--image", type=Path, help="write the figure (PNG)")
    ap.add_argument("--ensemble", type=int, default=20)
    ap.add_argument("--iterations", type=int, default=6)
    ap.add_argument("--advance", type=int, default=200)
    ap.add_argument("--modes", type=int, default=20)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument(
        "--redraw", action="store_true", help="only the figure of a finished run"
    )
    ap.add_argument(
        "--no-condition",
        dest="condition",
        action="store_false",
        help="the plain inversion: no wall shield, no bounds, the noise as measured",
    )
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    case = fc.Case.load(
        ROOT / "examples/cases/flow/backstep_validation.toml"
    ).with_values(SST)
    path = case.save(a.out / "backstep_sst.toml")
    step = Step(path, a.advance)
    exp = experiment()
    y, std, n, pick = observation_set(exp)

    def inside(x, yy):
        return (x > REGION["x"][0]) & (x < REGION["x"][1]) & (yy < REGION["y"][1])

    # the distance from the lower wall (the region lies behind the step)
    shield = np.clip((step.y - SHIELD[0]) / (SHIELD[1] - SHIELD[0]), 0.0, 1.0)
    field = RandomField(
        step.x,
        step.y,
        inside=inside,
        length=(2.0, 0.5),
        sigma=0.5,
        modes=a.modes,
        taper=0.5,
        condition=shield if a.condition else None,
    )
    # every group (C_f, C_p, profiles) weighs the same in the fit
    std_fit = balanced_noise(std, n) if a.condition else std

    def beta_of(theta):
        f = field.values(theta)
        return bounded_exp(f, BOUND) if a.condition else np.exp(f)

    print(
        f"{len(y)} observations ({n[0]} C_f, {n[1]} C_p, {n[2]} profile points); "
        f"{int(field.mask.sum())} cells in the region, {field.modes} modes "
        f"({100 * field.energy:.0f} % of the variance)",
        flush=True,
    )
    base = step.quantities(step.fields(None))
    t0 = time.time()
    calls = [0]

    def forward(theta):
        calls[0] += 1
        return pick(step.quantities(step.fields(beta_of(theta))), step.wall_x)

    def report(it, rec):
        print(
            f"iteration {it}: misfit of the ensemble mean {rec['misfit_mean_obs']:.2f} "
            f"(members {min(rec['misfit_members']):.2f} to {max(rec['misfit_members']):.2f}), "
            f"spread {rec['theta_spread']:.3f}; {calls[0]} runs, {time.time() - t0:.0f} s",
            flush=True,
        )

    if a.redraw:
        # the figure again from a finished inversion (beta.npy, inversion.json)
        from types import SimpleNamespace

        done = json.loads((a.out / "inversion.json").read_text())
        res = SimpleNamespace(history=done["history"])
        beta = np.load(a.out / "beta.npy")
        corr = step.quantities(step.fields(beta, 800))
        draw(a.image, step, beta, base, corr, exp, res)
        return
    res = eki(
        forward,
        y,
        std_fit,
        n_params=field.modes,
        ensemble=a.ensemble,
        iterations=a.iterations,
        seed=a.seed,
        callback=report,
    )
    beta = beta_of(res.mean)
    # the result runs on to the iterations of the plain run (800)
    short = step.quantities(step.fields(beta))
    corr = step.quantities(step.fields(beta, 800))
    g0, g1 = pick(base, step.wall_x), pick(corr, step.wall_x)

    def rms(g, sl):
        return float(np.sqrt(np.mean(((g[sl] - y[sl]) / std[sl]) ** 2)))

    parts = {
        "cf": slice(0, n[0]),
        "cp": slice(n[0], n[0] + n[1]),
        "profiles": slice(n[0] + n[1], len(y)),
        "all": slice(0, len(y)),
    }
    summary = {
        "xr_experiment": X_EXP,
        "xr_sst": base["xr"],
        "xr_sst_beta": corr["xr"],
        "xr_sst_beta_after_advance": short["xr"],
        "misfit_sst": {k: rms(g0, s) for k, s in parts.items()},
        "misfit_sst_beta": {k: rms(g1, s) for k, s in parts.items()},
        "beta_range": [float(beta.min()), float(beta.max())],
        "runs": calls[0],
        "seconds": round(time.time() - t0),
    }
    out = res.to_json()
    out.update(
        {
            "case": str(path),
            "observations": {"cf": n[0], "cp": n[1], "profiles": n[2]},
            "field": {
                "modes": field.modes,
                "length": [2.0, 0.5],
                "sigma": 0.5,
                "region": REGION,
                "energy": field.energy,
            },
            "conditioning": {
                "wall_shield": list(SHIELD),
                "beta_bounds": [float(np.exp(-BOUND)), float(np.exp(BOUND))],
                "balanced_noise": True,
            }
            if a.condition
            else None,
            "summary": summary,
        }
    )
    (a.out / "inversion.json").write_text(json.dumps(out, indent=1) + "\n")
    np.save(a.out / "beta.npy", beta)
    print(json.dumps(summary, indent=1))

    if a.image:
        draw(a.image, step, beta, base, corr, exp, res)


def draw(image: Path, step: Step, beta, base, corr, exp, res) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri

    blue, red, grey = "#1f6fb4", "#d62728", "0.15"
    fig = plt.figure(figsize=(15, 9.6), constrained_layout=True)
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 1.1])
    ax = fig.add_subplot(gs[0, :])
    sel = (step.x > -2.0) & (step.x < 16.0) & (step.y < 3.0)
    tri = mtri.Triangulation(step.x[sel], step.y[sel])
    cx = step.x[sel][tri.triangles].mean(axis=1)
    cy = step.y[sel][tri.triangles].mean(axis=1)
    tri.set_mask((cx < 0.0) & (cy < 1.0))
    lim = max(abs(np.log(beta.min())), abs(np.log(beta.max())), 0.05)
    t = ax.tricontourf(
        tri,
        beta[sel],
        levels=np.exp(np.linspace(-lim, lim, 41)),
        cmap="RdBu_r",
        norm=matplotlib.colors.LogNorm(np.exp(-lim), np.exp(lim)),
    )
    fig.colorbar(
        t,
        ax=ax,
        label="β on the production of k",
        ticks=[
            v
            for v in (0.1, 0.2, 0.5, 1.0, 2.0, 5.0)
            if np.exp(-lim) <= v <= np.exp(lim)
        ],
        format="%g",
    )
    ax.fill_between([-2, 0], 0, 1, color="0.6")
    for xr, m, c, lab in [
        (X_EXP, "o", grey, "experiment"),
        (base["xr"], "v", blue, "SST"),
        (corr["xr"], "^", red, "SST with β"),
    ]:
        if xr is not None:
            ax.plot(
                [xr],
                [0.08],
                m,
                color=c,
                ms=9,
                mec="white",
                label=f"x_r {lab}: {xr:.2f} H",
            )
    ax.set_xlim(-2, 16)
    ax.set_ylim(0, 3)
    ax.set_aspect("equal")
    ax.set_xlabel("x / H")
    ax.set_ylabel("y / H")
    ax.legend(loc="upper right", fontsize=9)
    ax.set_title("correction field found by ensemble Kalman inversion")

    ax = fig.add_subplot(gs[1, 0])
    ex = np.array(exp["cf"])
    ax.errorbar(
        ex[:, 0],
        1e3 * ex[:, 1],
        1e3 * ex[:, 2],
        fmt="o",
        color=grey,
        ms=4,
        label="Driver & Seegmiller",
    )
    ax.plot(step.wall_x, 1e3 * base["cf"], color=blue, label="SST")
    ax.plot(step.wall_x, 1e3 * corr["cf"], color=red, label="SST with β")
    ax.axhline(0, color="0.6", lw=0.6)
    ax.set_xlim(-4, 30)
    ax.set_xlabel("x / H")
    ax.set_ylabel("1000 C_f")
    ax.legend(fontsize=8)

    ax = fig.add_subplot(gs[1, 1])
    ex = np.array(exp["cp_lower"])
    ax.plot(ex[:, 0], ex[:, 1], "o", color=grey, ms=4, label="Driver & Seegmiller")
    ax.plot(step.wall_x, base["cp"], color=blue, label="SST")
    ax.plot(step.wall_x, corr["cp"], color=red, label="SST with β")
    ax.set_xlim(-4, 30)
    ax.set_xlabel("x / H")
    ax.set_ylabel("C_p, lower wall")
    ax.legend(fontsize=8)

    ax = fig.add_subplot(gs[1, 2])
    m = [h["misfit_mean_obs"] for h in res.history]
    lo = [min(h["misfit_members"]) for h in res.history]
    hi = [max(h["misfit_members"]) for h in res.history]
    it = range(len(m))
    ax.fill_between(it, lo, hi, color=red, alpha=0.15, label="ensemble members")
    ax.plot(it, m, "o-", color=red, label="ensemble mean")
    ax.set_xlabel("inversion iteration")
    ax.set_ylabel("misfit (RMS of residual / noise)")
    ax.set_yscale("log")
    ax.legend(fontsize=8)

    for k, s in enumerate(STATIONS):
        ax = fig.add_subplot(gs[2, :]) if k == 0 else ax
        off = 1.5 * k
        pts = np.array([(y, u) for y, u, _ in exp["profiles"][float(s)]])
        ax.plot(
            off + pts[:, 1],
            pts[:, 0],
            "o",
            color=grey,
            ms=3,
            label="Driver & Seegmiller" if k == 0 else None,
        )
        for q, c, lab in [(base, blue, "SST"), (corr, red, "SST with β")]:
            ys, us = q["profiles"][s]
            ax.plot(off + us, ys, color=c, label=lab if k == 0 else None)
        ax.axvline(off, color="0.8", lw=0.6)
        ax.text(off + 0.05, 2.85, f"x/H = {s}", fontsize=9)
    ax.set_ylim(0, 3)
    ax.set_xlabel("u / U_ref, each station shifted by 1.5")
    ax.set_ylabel("y / H")
    ax.legend(fontsize=8, loc="center right")
    image.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(image, dpi=110)
    print(f"figure: {image}")


if __name__ == "__main__":
    main()
