"""Relief plate on a spring law, relief valve stage RV1 (gallery and recipe
417).

relief_valve_body.png: the plate under a deflagration-like pressure pulse
(lift coloured by the velocity, the pressure load and the spring force,
the events), the spring laws of the plate and of the spring library case
(force and stiffness against the lift), and the pop-off under a pressure
ramp against its exact solution.
relief_valve_ledger.png: the work ledger of the pulse run: the work of
the load, the springs, the damper, the friction and the impact losses
over time, and what is left of the kinetic energy (the defect).

    pip install matplotlib numpy
    python3 -m tools.plot.relief_valve_body OUT_DIR FOEHN WORK

runs `foehn body run` and `foehn body spring-curve` on the cases of
examples/cases/body/ into WORK and writes the pictures to OUT_DIR.
"""
import csv
import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

from tools.plot.colormaps import RAINBOW

CASES = os.path.join(os.path.dirname(__file__), "..", "..", "examples", "cases", "body")
COLUMNS = ["time", "lift", "velocity", "load", "spring", "damper", "friction", "kinetic",
           "work_load", "work_spring", "work_damper", "work_friction", "impact_loss", "ledger_defect"]


def run(foehn, case, out):
    subprocess.run([foehn, "--quiet", "body", "run", os.path.join(CASES, case + ".toml"), "--out", out],
                   check=True)
    path = os.path.join(out, "relief_plate.csv")
    with open(path) as f:
        rows = list(csv.DictReader(f))
    missing = [c for c in COLUMNS if c not in rows[0]]
    if missing:
        sys.exit(f"{path}: no column(s) {', '.join(missing)}; the file has: {', '.join(rows[0])}")
    d = {k: np.array([float(r[k]) for r in rows]) for k in COLUMNS}
    with open(os.path.join(out, "result.json")) as f:
        d["result"] = json.load(f)["bodies"][0]
    return d


def curve(foehn, case, out):
    subprocess.run([foehn, "--quiet", "body", "spring-curve", os.path.join(CASES, case + ".toml"),
                    "--points", "301", "--csv", out], check=True)
    with open(out) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in ("lift", "force", "stiffness")}


def main():
    out_dir, foehn, work = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    pulse = run(foehn, "relief_plate_pulse", os.path.join(work, "pulse"))
    pop = run(foehn, "relief_plate_pop_off", os.path.join(work, "pop_off"))
    plate = curve(foehn, "relief_plate_pop_off", os.path.join(work, "plate_curve.csv"))
    lib = curve(foehn, "spring_library", os.path.join(work, "library_curve.csv"))

    plt.rcParams.update({"font.size": 9})
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.9), constrained_layout=True)

    # 1. the pulse: lift coloured by the velocity, forces on a second axis
    a = ax[0]
    t = pulse["time"] * 1e3
    x = pulse["lift"] * 1e3
    v = pulse["velocity"]
    pts = np.array([t, x]).T.reshape(-1, 1, 2)
    seg = np.concatenate([pts[:-1], pts[1:]], axis=1)
    m = max(abs(v.min()), abs(v.max()))
    lc = LineCollection(seg, cmap=RAINBOW, norm=plt.Normalize(-m, m), linewidth=2.4)
    lc.set_array(v[:-1])
    a.add_collection(lc)
    a.set_xlim(0, t.max())
    a.set_ylim(-3, 66)
    a.axhline(60, color="0.4", lw=0.8, ls="--")
    a.axhline(20, color="0.6", lw=0.8, ls=":")
    a.text(1, 61.5, "stop 60 mm", fontsize=8, color="0.3")
    a.text(1, 21.5, "conical spring touches", fontsize=8, color="0.4")
    a.set_xlabel("time (ms)")
    a.set_ylabel("lift (mm)")
    cb = fig.colorbar(lc, ax=a, pad=0.01, aspect=30)
    cb.set_label("velocity (m/s)")
    b = a.twinx()
    b.plot(t, pulse["load"] / 1e3, color="#d0481f", lw=1.1, label="pressure load")
    b.plot(t, pulse["spring"] / 1e3, color="#3b4cc0", lw=1.1, label="spring force")
    b.set_ylabel("force (kN)")
    b.set_ylim(0, 1.15 * max(pulse["load"].max(), pulse["spring"].max()) / 1e3)
    b.legend(loc="upper right", fontsize=7.5, frameon=False)
    r = pulse["result"]
    a.set_title(f"pressure pulse: lift-off {r['first_lift_off'] * 1e3:.2f} ms, "
                f"{r['end']['impacts']} impacts, reseated", fontsize=9)

    # 2. spring laws
    a = ax[1]
    a.plot(plate["lift"] * 1e3, plate["force"] / 1e3, color="#3b4cc0", lw=2,
           label="plate: linear + conical")
    a.plot(lib["lift"] * 1e3, lib["force"] / 1e3, color="#1a9850", lw=2,
           label="library: series, progressive,\ntable, expression")
    a.set_xlabel("lift (mm)")
    a.set_ylabel("spring force (kN)")
    a.legend(loc="upper left", fontsize=7.5, frameon=False)
    c = a.twinx()
    c.semilogy(plate["lift"] * 1e3, plate["stiffness"] / 1e6, color="#3b4cc0", lw=1, ls="--")
    c.semilogy(lib["lift"] * 1e3, lib["stiffness"] / 1e6, color="#1a9850", lw=1, ls="--")
    c.set_ylabel("stiffness (MN/m), dashed")
    a.axvline(70, color="0.5", lw=0.8, ls=":")
    a.text(55, 2, "coils solid\nat 70 mm", fontsize=8, color="0.3")
    a.set_title("spring laws (foehn body spring-curve)", fontsize=9)

    # 3. pop-off under a ramp against the exact solution
    a = ax[2]
    k, mass, area, rate, pre = 2.0e5, 4.0, 0.05, 1.0e7, 1.5e4
    t0 = pre / (rate * area)
    w = np.sqrt(k / mass)
    tt = pop["time"]
    tau = np.clip(tt - t0, 0, None)
    exact = rate * area / k * (tau - np.sin(w * tau) / w)
    touch = exact < 0.02
    a.plot(tt * 1e3, pop["lift"] * 1e3, color="#d0481f", lw=2.2, label="foehn body run")
    a.plot(tt[touch] * 1e3, exact[touch] * 1e3, color="k", lw=0.9, ls="--",
           label="exact (r A/k)(τ − sin ωτ/ω)")
    a.axvline(t0 * 1e3, color="0.5", lw=0.8, ls=":")
    a.text(t0 * 1e3 + 0.4, 50, f"t₀ = P/(r A) = {t0 * 1e3:.0f} ms", fontsize=8, color="0.3")
    a.set_xlabel("time (ms)")
    a.set_ylabel("lift (mm)")
    err = np.abs(pop["lift"][touch] - exact[touch]).max()
    a.set_title(f"pop-off at the preload: max error {err:.1e} m", fontsize=9)
    a.legend(loc="upper left", fontsize=7.5, frameon=False)
    path = os.path.join(out_dir, "relief_valve_body.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(path)

    # the ledger
    fig, a = plt.subplots(1, 2, figsize=(10.5, 3.4), constrained_layout=True)
    t = pulse["time"] * 1e3
    for key, col, lab in [("work_load", "#d0481f", "load"), ("work_spring", "#3b4cc0", "springs"),
                          ("work_damper", "#7b3294", "damper"), ("work_friction", "#e6ab02", "friction"),
                          ("impact_loss", "#1a9850", "impact losses"), ("kinetic", "k", "kinetic energy")]:
        y = -pulse[key] if key == "impact_loss" else pulse[key]
        a[0].plot(t, y, color=col, lw=1.6, label=lab + (" (−)" if key == "impact_loss" else ""))
    a[0].set_xlabel("time (ms)")
    a[0].set_ylabel("work (J)")
    a[0].legend(fontsize=7.5, frameon=False, ncol=2)
    a[0].set_title("work ledger of the pulse run", fontsize=9)
    a[1].semilogy(t, np.abs(pulse["ledger_defect"]) + 1e-18, color="#3b4cc0", lw=1.2)
    a[1].set_xlabel("time (ms)")
    a[1].set_ylabel("|kinetic − Σ work + losses| (J)")
    a[1].set_title(f"ledger defect, relative {pulse['result']['ledger_defect_relative']:.1e}", fontsize=9)
    path = os.path.join(out_dir, "relief_valve_ledger.png")
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
