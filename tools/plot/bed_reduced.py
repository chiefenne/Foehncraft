"""The reduced fluidized bed at a preset temperature (step 35, BFB-6a):
two figures.

bed_reduced_balance.png: the balance of the generic bed (fuel, fluidising
air, gas out, ash, radiation, walls) alone and coupled to the furnace, and
the share of the volatiles burnt in the bed against the radiation the
freeboard sends down (the tool, `foehn fuel bed --incident`), with its
bounds and the point the coupled furnace settled at.

bed_coupled_furnace.png: the coupled furnace (temperature, CO, O2) and the
bed solves of the run (bed.csv).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/furnace_staged_bed_coupled.toml --out output/bed_coupled
    python3 -m tools.plot.bed_reduced OUT_DIR target/release/foehn \\
        examples/cases/fuel/bed_generic_rdf.toml output/bed_coupled
"""

import json
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.fuel_gas import grid, need, plane

LABELS = {
    "fuel": "fuel",
    "fluidising gas": "air",
    "gas out": "gas out",
    "residue out": "ash out",
    "radiation from the freeboard": "radiation",
    "tubes": "tubes",
    "walls": "walls",
    "other": "other",
}


def bed(foehn, case, incident=None):
    cmd = [foehn, "fuel", "bed", case, "--json"]
    if incident is not None:
        cmd += ["--incident", repr(float(incident))]
    done = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise SystemExit(f"{' '.join(cmd)} failed:\n{done.stderr}")
    return json.loads(done.stdout)


def coupled(run):
    path = os.path.join(run, "result.json")
    if not os.path.exists(path):
        raise SystemExit(f"{path} is missing: run the coupled case first (see this script's help)")
    s = json.load(open(path))["solves"][-1]
    if "bed" not in s:
        raise SystemExit(f"{path}: no `bed` in the last solve; it has {sorted(s)}")
    return s


def bed_csv(run):
    path = os.path.join(run, "bed.csv")
    with open(path) as f:
        rows = [line.strip().split(",") for line in f if line.strip() and not line.startswith("#")]
    head = rows[0]
    for name in ("iteration", "residual", "target", "applied"):
        if name not in head:
            raise SystemExit(f"{path}: no column `{name}`; it has {head}")
    data = {h: np.array([float(r[i]) for r in rows[1:]]) for i, h in enumerate(head)}
    return data


def balance_figure(out_dir, foehn, case, run):
    alone = bed(foehn, case)
    s = coupled(run) if run else None
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.15, 1]})
    names = [r["name"] for r in alone["balance"] if r["name"] in LABELS]
    sets = [("alone, 130 kW/m² declared", alone, "#2b6cb0")]
    if s:
        sets.append(("coupled to the furnace", s["bed"]["report"], "#dd6b20"))
    width = 0.8 / len(sets)
    x = np.arange(len(names))
    for i, (label, rep, colour) in enumerate(sets):
        vals = {r["name"]: r["value"] / 1e6 for r in rep["balance"]}
        a1.bar(x + (i - (len(sets) - 1) / 2) * width, [vals.get(n, 0.0) for n in names], width,
               color=colour, label=label)
    a1.axhline(0.0, color="#4a5568", lw=0.8)
    a1.set_xticks(x, [LABELS[n] for n in names])
    a1.set_ylabel("into the bed (MW, enthalpies with formation, 298.15 K)")
    a1.set_title("bed balance at 850 °C: every set sums to zero", fontsize=10)
    a1.grid(axis="y", alpha=0.3)
    a1.legend(fontsize=8)

    g = np.linspace(0.0, 500e3, 51)
    reps = [bed(foehn, case, v) for v in g]
    f = np.array([r["volatiles_burnt"] for r in reps])
    rel = np.array([r["released_in_bed"] for r in reps])
    hot = np.array([r["limit"] == "too-hot" for r in reps])
    a2.plot(g / 1e3, f, color="#2b6cb0", lw=2.2, label="volatiles burnt in the bed")
    a2.plot(g / 1e3, rel, color="#38a169", lw=2.0, ls="--", label="heating value released in the bed")
    a2.axhline(reps[0]["volatiles_burnt_max"], color="#c53030", lw=1.0, ls=":",
               label="upper bound: the oxygen of the air")
    if hot.any():
        a2.axvspan(g[hot][0] / 1e3, g[-1] / 1e3, color="#fed7d7", alpha=0.6, lw=0,
                   label="too hot: the char alone heats the bed")
    if s:
        rep = s["bed"]["report"]
        a2.plot([rep["radiation"]["incident"] / 1e3], [s["bed"]["volatiles_burnt"]], "o", ms=9,
                color="#dd6b20", label="the coupled furnace")
    a2.set_xlabel("radiation incident on the bed surface (kW/m²)")
    a2.set_ylabel("share")
    a2.set_ylim(0.0, 0.8)
    a2.set_xlim(0.0, 500.0)
    a2.grid(alpha=0.3)
    a2.legend(fontsize=8, loc="upper right")
    a2.set_title("the share the preset temperature fixes (linear in the radiation)", fontsize=10)
    fig.suptitle("reduced fluidized bed, generic refuse-derived fuel 0.6 kg/s, air 2.2 kg/s at 200 °C, "
                 "bed held at 850 °C", fontsize=10)
    out = os.path.join(out_dir, "bed_reduced_balance.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def furnace_figure(out_dir, run):
    path = os.path.join(run, "fields.vtkhdf")
    x, y, d = plane(path)
    fig = plt.figure(figsize=(14.5, 7.4))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 2.2], wspace=0.35)
    panels = (
        ("temperature (°C)", lambda: need(d, ("temperature",), path) - 273.15, (300.0, 1700.0)),
        ("CO mass fraction", lambda: need(d, ("Y_CO",), path), (0.0, 0.1)),
        ("O2 mass fraction", lambda: need(d, ("Y_O2",), path), (0.0, 0.2)),
    )
    for col, (label, value, lim) in enumerate(panels):
        ax = fig.add_subplot(gs[0, col])
        xs, ys, v = grid(x, y, value())
        m = ax.pcolormesh(xs, ys, v, cmap=RAINBOW, vmin=lim[0], vmax=lim[1], shading="nearest")
        ax.set_aspect("equal")
        ax.set_xticks([0, 3, 6])
        ax.set_title(label.split(" (")[0], fontsize=10)
        if col == 0:
            ax.set_ylabel("height above the bed (m)")
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.06, fraction=0.04, label=label, extend="both")
    h = bed_csv(run)
    ax = fig.add_subplot(gs[0, 3])
    ax.plot(h["iteration"], h["target"], "o-", ms=3, lw=1.2, color="#2b6cb0", label="share that closes the bed")
    ax.plot(h["iteration"], h["applied"], "s-", ms=3, lw=1.2, color="#dd6b20", label="share on the inlet (relaxed)")
    ax.set_xlabel("outer iteration")
    ax.set_ylabel("volatiles burnt in the bed")
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ok = np.isfinite(h["residual"]) & (h["residual"] > 0)
    ax2.semilogy(h["iteration"][ok], h["residual"][ok], color="#718096", lw=1.0, ls=":",
                 label="coupling residual")
    ax2.set_ylabel("coupling residual (of the fuel heat input)")
    l1, n1 = ax.get_legend_handles_labels()
    l2, n2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, n1 + n2, fontsize=8, loc="upper right")
    ax.set_title("bed solves every 20 iterations", fontsize=10)
    fig.suptitle("generic staged furnace on a reduced bed at 850 °C: reacting flows (EDM), Monte Carlo radiation "
                 "(local WSGG), the bed closing its balance with the radiation of the freeboard", fontsize=10)
    out = os.path.join(out_dir, "bed_coupled_furnace.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def main():
    if len(sys.argv) not in (4, 5):
        raise SystemExit(__doc__)
    out_dir, foehn, case = sys.argv[1:4]
    run = sys.argv[4] if len(sys.argv) == 5 else None
    os.makedirs(out_dir, exist_ok=True)
    balance_figure(out_dir, foehn, case, run)
    if run:
        furnace_figure(out_dir, run)
        b = coupled(run)["bed"]
        r = b["report"]
        print(f"coupled bed: share {b['volatiles_burnt']:.4f}, residual {b['residual']:.2e}, "
              f"incident {r['radiation']['incident'] / 1e3:.1f} kW/m², released in the bed "
              f"{100 * r['released_in_bed']:.1f} %, closure {r['imbalance'] / 1e6:.3e} MW")


if __name__ == "__main__":
    main()
