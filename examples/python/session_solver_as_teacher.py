"""The stepping API (D105): the solver as teacher of a surrogate.

    python examples/python/session_solver_as_teacher.py [--image PNG]

A learned surrogate predicts a flow; the numerical solver, restarted from
that prediction, corrects it. The difference after a few solver iterations
is the training target of the "solver as teacher" methods (physics-based
learning assessment, 2026-11-16 and 2026-11-29). Here the surrogate is a
stand-in: the converged cavity velocity scaled by 0.8 with a smooth error
mode added, so the example needs no network and no training. Everything
happens in memory through `foehncraft.Session`:

1. a reference session runs the cavity (session_cavity_teacher.toml) to
   its tolerance from rest (the cold start);
2. a second session takes the surrogate state with `set`, keeps it as a
   snapshot, advances 20 iterations and reads the correction Δu;
3. it goes back to the snapshot and runs to the tolerance (the warm start),
   then checks that the snapshot really restores the state bit for bit.

The figure shows the surrogate's speed, the speed after 20 solver
iterations, the correction |Δu| and the residual histories of the cold and
the warm start.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np

import foehncraft as fc

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples/cases/flow/session_cavity_teacher.toml"
TOL = 1e-7


def run_to_tolerance(s: fc.Session, limit: int = 2000) -> list[float]:
    """Advances in blocks of 25 until every residual is below TOL."""
    hist: list[float] = []
    while len(hist) < limit:
        for r in s.advance(25):
            hist.append(max(max(r["momentum"]), r["continuity"]))
        if hist[-1] < TOL:
            break
    return hist


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--image", type=Path, help="write the figure (PNG)")
    ap.add_argument("--teacher-iterations", type=int, default=20)
    a = ap.parse_args()

    with fc.Session(CASE) as ref:
        cold = run_to_tolerance(ref)
        f = ref.get("velocity_x", "velocity_y", "pressure", "x", "y")
    x, y = f["x"], f["y"]
    print(f"cold start: {len(cold)} outer iterations to {TOL:g}")

    # the stand-in surrogate: 80 % of the flow plus a smooth error mode
    mode = 0.08 * np.sin(math.pi * x) * np.sin(2 * math.pi * y)
    surrogate = {
        "velocity_x": 0.8 * f["velocity_x"] + mode,
        "velocity_y": 0.8 * f["velocity_y"] - mode,
        "pressure": 0.64 * f["pressure"],
    }

    with fc.Session(CASE) as s:
        s.set(surrogate)
        s.snapshot("surrogate")
        s.advance(a.teacher_iterations)
        taught = s.get("velocity_x", "velocity_y")
        du = np.hypot(
            taught["velocity_x"] - surrogate["velocity_x"],
            taught["velocity_y"] - surrogate["velocity_y"],
        )
        # the snapshot restores the state bit for bit
        s.restore("surrogate")
        s.advance(a.teacher_iterations)
        again = s.get("velocity_x")
        assert np.array_equal(again, taught["velocity_x"]), "restore is not bit-identical"
        s.restore("surrogate")
        warm = run_to_tolerance(s)
        final = s.get("velocity_x", "velocity_y")
    err = np.abs(final["velocity_x"] - f["velocity_x"]).max()
    print(
        f"warm start from the surrogate: {len(warm)} outer iterations "
        f"(max |u - u_cold| = {err:.2e} m/s); correction after "
        f"{a.teacher_iterations} iterations: max |du| = {du.max():.3f} m/s"
    )

    if a.image:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        n = int(round(math.sqrt(len(x))))
        order = np.lexsort((np.round(x, 9), np.round(y, 9)))

        def grid(v):
            return v[order].reshape(n, n)

        ext = (0.0, 1.0, 0.0, 1.0)
        speed_s = np.hypot(surrogate["velocity_x"], surrogate["velocity_y"])
        speed_t = np.hypot(taught["velocity_x"], taught["velocity_y"])
        fig, ax = plt.subplots(1, 4, figsize=(16, 4.2), constrained_layout=True)
        vmax = max(speed_s.max(), speed_t.max())
        for k, (v, title, cmap, vm) in enumerate(
            [
                (speed_s, "surrogate |u| (stand-in)", "turbo", vmax),
                (speed_t, f"after {a.teacher_iterations} solver iterations", "turbo", vmax),
                (du, "solver correction |Δu|", "magma", du.max()),
            ]
        ):
            im = ax[k].imshow(grid(v), origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=vm)
            ax[k].set_title(title)
            ax[k].set_xlabel("x (m)")
            ax[k].set_aspect("equal")
            fig.colorbar(im, ax=ax[k], shrink=0.85, label="m/s")
        ax[0].set_ylabel("y (m)")
        ax[3].semilogy(cold, label=f"cold start ({len(cold)} it.)", color="#1f77b4")
        ax[3].semilogy(warm, label=f"from surrogate ({len(warm)} it.)", color="#d62728")
        ax[3].axhline(TOL, color="0.5", lw=0.8, ls="--")
        ax[3].set_xlabel("outer iteration")
        ax[3].set_ylabel("largest scaled residual")
        ax[3].set_title("residuals, in memory")
        ax[3].legend()
        a.image.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(a.image, dpi=110)
        print(f"figure: {a.image}")


if __name__ == "__main__":
    main()
