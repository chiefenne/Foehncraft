"""The gas side of a solid fuel (step 35, BFB-2): three figures.

surrogate   fuel_surrogate_generic_rdf.png: the fuel as received, its
            heating value split over what carries it, and the gas stream at
            the bed surface (the JSON of `foehn fuel surrogate --json`).
mechanisms  fuel_gas_mechanisms.png: the global mechanisms against
            GRI-Mech 3.0 in 0D (the CSV of `foehn chemistry compare`).
furnace     furnace_staged_reacting.png: the reacting staged furnace
            (temperature, O2, CO, heat release, time above 850 °C) from the
            fields of one or more runs, one row per run.
models      furnace_reacting_models.png: the same furnace with several
            turbulence-chemistry interactions side by side (temperature and
            heat release of each run, and the share of the heat released
            below each height).
refit       fuel_gas_refit.png: our own fit of the CO burnout to
            GRI-Mech 3.0 (fuel-gas-gri-refit, BFB-2d) against the scheme it
            refits, on the fit matrix and on the hold-out matrix, and the
            end state of the rich mixtures (the CSVs of `foehn chemistry
            compare` of compare_fuel_gas_refit and its hold-out).

    pip install matplotlib h5py numpy
    target/release/foehn fuel surrogate examples/cases/fuel/surrogate_generic_rdf.toml --json > output/fuel/surrogate.json
    python3 -m tools.plot.fuel_gas surrogate OUT_DIR output/fuel/surrogate.json
    target/release/foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_mechanisms.toml
    python3 -m tools.plot.fuel_gas mechanisms OUT_DIR output/compare_fuel_gas_mechanisms/compare.csv
    target/release/foehn flow examples/cases/flow/furnace_staged_reacting.toml --out output/furnace_edm
    python3 -m tools.plot.fuel_gas furnace OUT_DIR output/furnace_edm [LABEL=RUN_DIR ...]
    python3 -m tools.plot.fuel_gas models OUT_DIR EDM=output/furnace_edm EDC=output/furnace_edc PaSR=output/furnace_pasr
    target/release/foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_refit.toml
    target/release/foehn chemistry compare examples/cases/chemistry/compare_fuel_gas_refit_holdout.toml
    python3 -m tools.plot.fuel_gas refit OUT_DIR output/compare_fuel_gas_refit/compare.csv \
        output/compare_fuel_gas_refit_holdout/compare.csv
"""

import csv
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW

SPECIES_COLOURS = {
    "CH4": "#2b6cb0",
    "CO": "#d69e2e",
    "CO2": "#718096",
    "H2": "#38a169",
    "H2O": "#4fd1c5",
    "N2": "#cbd5e0",
    "O2": "#e53e3e",
}


def surrogate(out_dir, path):
    with open(path) as f:
        r = json.load(f)
    r = r.get("result", r)
    ar = r["as_received"]
    vol = {v["species"]: v["mass"] for v in r["volatiles"]}
    hv = r["heating_value"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.6), gridspec_kw={"width_ratios": [1.0, 1.0, 1.3]})

    # 1. one kilogram of fuel as received
    ax = axes[0]
    parts = [("moisture", ar["moisture"], "#90cdf4"), ("ash", ar["ash"], "#a0aec0")]
    parts += [(f"volatile {s}", m, SPECIES_COLOURS.get(s, "#805ad5")) for s, m in vol.items()]
    parts += [("char (C)", r["char"], "#1a202c")]
    rest = 1.0 - sum(p[1] for p in parts)
    if abs(rest) > 1e-6:
        parts.append(("S, Cl, N (not carried)", rest, "#f6ad55"))
    bottom = 0.0
    for name, m, c in parts:
        ax.bar(0, m, bottom=bottom, color=c, width=0.6, edgecolor="white")
        if m > 0.02:
            ax.text(0.36, bottom + m / 2, f"{name} {m:.3f}", va="center", fontsize=8)
        bottom += m
    ax.set_xlim(-0.5, 1.6)
    ax.set_xticks([])
    ax.set_ylabel("kg per kg of fuel as received")
    ax.set_title("the fuel and its gas surrogate", fontsize=10)

    # 2. the lower heating value as received over its carriers
    ax = axes[1]
    items = [
        ("volatiles", hv["volatiles"], "#2b6cb0"),
        ("char", hv["char"], "#1a202c"),
        ("sulphur", hv["sulphur"], "#f6ad55"),
        ("moisture", hv["moisture"], "#90cdf4"),
    ]
    x = np.arange(len(items))
    ax.bar(x, [v / 1e6 for _, v, _ in items], color=[c for _, _, c in items])
    ax.axhline(0.0, color="black", lw=0.6)
    for i, (_, v, _) in enumerate(items):
        ax.text(i, v / 1e6 + (0.3 if v >= 0 else -0.8), f"{v / 1e6:.2f}", ha="center", fontsize=8)
    ax.set_xticks(x, [n for n, _, _ in items], fontsize=9)
    ax.set_ylabel("MJ/kg")
    lo, hi = hv["carried_range"]
    ax.set_title(
        f"LHV {hv['measured_lower'] / 1e6:.2f} MJ/kg, recovered "
        + (f"within {abs(hv['relative_difference']):.0e}" if hv["relative_difference"] else "exactly")
        + "\n"
        f"(the species carry {lo / 1e6:.2f} to {hi / 1e6:.2f})",
        fontsize=10,
    )

    # 3. the bed stream
    ax = axes[2]
    bed = r.get("bed")
    if bed:
        xs = sorted(bed["mole_fractions"].items(), key=lambda kv: -kv[1])
        y = np.arange(len(xs))
        ax.barh(y, [v for _, v in xs], color=[SPECIES_COLOURS.get(s, "#805ad5") for s, _ in xs])
        for i, (s, v) in enumerate(xs):
            ax.text(v + 0.01, i, f"{v:.4f}", va="center", fontsize=8)
        ax.set_yticks(y, [s for s, _ in xs])
        ax.invert_yaxis()
        ax.set_xlim(0, 1.0)
        ax.set_xlabel("mole fraction")
        ax.set_title(
            f"bed stream {bed['mass_flow']:.3f} kg/s at {bed['temperature'] - 273.15:.0f} °C, "
            f"bed air ratio {bed['bed_air_ratio']:.2f}\n"
            f"fuel {bed['fuel_heat_input'] / 1e6:.2f} MW: {bed['heating_value_of_gas'] / 1e6:.2f} MW "
            f"leave in the gas, {bed['heat_from_bed'] / 1e6:.2f} MW to the bed",
            fontsize=10,
        )
    else:
        ax.axis("off")
    fig.suptitle(
        f"{r['name']} over {r['mechanism']}: elements closed within "
        f"{r['largest_element_difference']:.0e}",
        fontsize=10,
    )
    fig.tight_layout()
    out = os.path.join(out_dir, "fuel_surrogate_generic_rdf.png")
    fig.savefig(out, dpi=110)
    print(f"wrote {out}")


MECH_STYLE = {
    "gri30": ("black", "o", "GRI-Mech 3.0 (reference)"),
    "jones-lindstedt-4": ("#2b6cb0", "s", "Jones-Lindstedt"),
    "jones-lindstedt-oxy": ("#38a169", "^", "Jones-Lindstedt oxy"),
    "westbrook-dryer-oxy-h2": ("#e53e3e", "D", "Westbrook-Dryer oxy + H2"),
    "fuel-gas-gri-refit": ("#805ad5", "o", "fuel-gas-gri-refit (ours)"),
}


def refit(out_dir, path, holdout):
    """Parity of the CO burnout times against GRI-Mech 3.0 on the fit and the
    hold-out matrix (lean and stoichiometric states from 1100 K), and the
    distance of the rich end states from their equilibrium."""
    num = lambda s: float(s) if s not in ("", "NaN", "nan") else np.nan

    def read(p):
        with open(p) as f:
            rows = list(csv.DictReader(f))
        if not rows:
            raise SystemExit(f"{p} has no rows")
        need = {"temperature", "oxygen", "equivalence_ratio", "recirculation", "mechanism", "burnout_time",
                "end_temperature", "equilibrium_temperature"}
        missing = need - set(rows[0])
        if missing:
            raise SystemExit(f"{p}: no column(s) {sorted(missing)}; it has {sorted(rows[0])}")
        ref = {}
        for r in rows:
            k = (num(r["temperature"]), num(r["oxygen"]), num(r["equivalence_ratio"]), num(r["recirculation"]))
            ref.setdefault(k, {})[r["mechanism"]] = r
        return ref

    fit, hold = read(path), read(holdout)
    mechs = [m for m in next(iter(fit.values())) if m != "gri30"]
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9))

    def parity(ax, data, title):
        lo, hi = 2e-4, 1.0
        xs = np.array([lo, hi])
        ax.fill_between(xs, xs / 1.5, xs * 1.5, color="#c6f6d5", alpha=0.8, label="factor 1.5 band", zorder=0)
        ax.plot(xs, xs, color="grey", lw=0.6, zorder=1)
        sc = None
        for m in mechs:
            pts = []
            for k, by in data.items():
                if k[0] < 1100.0 or k[2] > 1.0:
                    continue
                tr, tm = num(by["gri30"]["burnout_time"]), num(by[m]["burnout_time"])
                if np.isfinite(tr):
                    pts.append((tr, tm if np.isfinite(tm) else hi, k[0], k[2]))
            if not pts:
                continue
            pts = np.array(pts)
            inside = np.sum((pts[:, 1] / pts[:, 0] <= 1.5) & (pts[:, 1] / pts[:, 0] >= 1 / 1.5))
            c, mk, lab = MECH_STYLE.get(m, ("#805ad5", "v", m))
            label = f"{lab}: {inside} of {len(pts)} in band"
            if m == "fuel-gas-gri-refit":
                for phi, mark in ((0.5, "o"), (0.7, "o"), (0.85, "s"), (1.0, "s")):
                    sel = pts[:, 3] == phi
                    if np.any(sel):
                        sc = ax.scatter(pts[sel, 0], pts[sel, 1], c=pts[sel, 2], cmap=RAINBOW, vmin=1100, vmax=1400,
                                        marker=mark, s=26, edgecolors="black", linewidths=0.4, zorder=3,
                                        label=label if label else None)
                        label = None
            else:
                ax.scatter(pts[:, 0], pts[:, 1], facecolors="none", edgecolors=c, marker=mk, s=22, linewidths=0.8,
                           zorder=2, label=label)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel("CO burnout time, GRI-Mech 3.0 (s)")
        ax.set_ylabel("CO burnout time, global mechanism (s)")
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=7, loc="upper left")
        return sc

    sc = parity(axes[0], fit, "fit matrix: 1100-1400 K, phi 0.5 and 1 (circles, squares)")
    parity(axes[1], hold, "hold-out: 1150-1350 K, 3-15 % O2, phi 0.7 and 0.85")
    if sc is not None:
        fig.colorbar(sc, ax=axes[1], label="start temperature (K)")

    # 3. rich mixtures: how far the end state at end_time is from the
    # mechanism's own equilibrium, over the O2 of the oxidiser (evenly spaced)
    ax = axes[2]
    oxygens = sorted({k[1] for data in (fit, hold) for k in data if k[2] > 1.0 and k[0] >= 1100.0})
    slot = {o: i for i, o in enumerate(oxygens)}
    for m, dx in [("gri30", -0.22)] + [(m, -0.22 + 0.22 * (i + 1)) for i, m in enumerate(mechs)]:
        c, mk, lab = MECH_STYLE.get(m, ("#805ad5", "v", m))
        x, y = [], []
        for data in (fit, hold):
            for k, by in data.items():
                if k[2] > 1.0 and k[0] >= 1100.0:
                    r = by[m]
                    x.append(slot[k[1]] + dx)
                    y.append(num(r["end_temperature"]) - num(r["equilibrium_temperature"]))
        ax.scatter(x, y, color=c, marker=mk, s=22, edgecolors="black", linewidths=0.3, label=lab, zorder=2)
    ax.axhspan(-20, 20, color="#c6f6d5", alpha=0.8, zorder=0, label="20 K")
    ax.set_xticks(range(len(oxygens)))
    ax.set_xticklabels([f"{100 * o:g}" for o in oxygens])
    ax.set_xlabel("O2 of the oxidiser (%)")
    ax.set_ylabel("T at 5 s minus own equilibrium T (K)")
    ax.set_title("rich mixtures (phi 1.4 and 2, from 1100 K): the end state", fontsize=10)
    ax.legend(fontsize=7, loc="upper right")
    fig.suptitle(
        "our own fit of the CO burnout to GRI-Mech 3.0 in 0D: the gas surrogate of a generic RDF, "
        "constant-pressure reactors",
        fontsize=10,
    )
    fig.tight_layout()
    out = os.path.join(out_dir, "fuel_gas_refit.png")
    fig.savefig(out, dpi=110)
    print(f"wrote {out}")


def mechanisms(out_dir, path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise SystemExit(f"{path} has no rows")
    num = lambda s: float(s) if s not in ("", "NaN", "nan") else np.nan
    mechs = list(dict.fromkeys(r["mechanism"] for r in rows))
    temps = sorted({num(r["temperature"]) for r in rows})
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.6))

    def series(m, o, phi, rec, key):
        out = []
        for t in temps:
            v = [
                num(r[key])
                for r in rows
                if r["mechanism"] == m
                and num(r["temperature"]) == t
                and num(r["oxygen"]) == o
                and num(r["equivalence_ratio"]) == phi
                and num(r["recirculation"]) == rec
            ]
            out.append(v[0] if v else np.nan)
        return np.array(out)

    # 1. ignition: the delay to a rise of 400 K, 5 % O2, phi 1
    ax = axes[0]
    for m in mechs:
        c, mk, lab = MECH_STYLE.get(m, ("#805ad5", "v", m))
        ax.semilogy(temps, series(m, 0.05, 1.0, 0.0, "ignition_delay"), color=c, marker=mk, label=lab)
    ax.set_xlabel("start temperature (K)")
    ax.set_ylabel("ignition delay, half the temperature rise (s)")
    ax.set_title("ignition: 5 % O2, phi 1 (not judged)", fontsize=10)
    ax.legend(fontsize=8)

    # 2. CO burnout from the peak over the reference, two conditions
    ax = axes[1]
    ax.axhspan(1 / 1.5, 1.5, color="#c6f6d5", alpha=0.8, label="factor 1.5 band")
    for m in mechs:
        if m == mechs[0]:
            continue
        c, mk, lab = MECH_STYLE.get(m, ("#805ad5", "v", m))
        ax.semilogy(temps, series(m, 0.05, 1.0, 0.0, "burnout_ratio"), color=c, marker=mk, label=f"{lab}, 5 % O2, phi 1")
        ax.semilogy(temps, series(m, 0.21, 0.5, 0.0, "burnout_ratio"), color=c, marker=mk, ls="--", mfc="white", label=f"{lab}, air, phi 0.5")
    ax.axvline(1100.0, color="grey", lw=0.6)
    ax.set_xlabel("start temperature (K)")
    ax.set_ylabel("CO burnout time / GRI-Mech 3.0")
    ax.set_title("CO burnout from the peak to 95 %", fontsize=10)
    ax.legend(fontsize=6.5, loc="lower left")

    # 3. equilibrium temperature difference over the oxygen (the global
    # mechanisms share their species, so their equilibria are the same)
    ax = axes[2]
    ax.axhspan(-20, 20, color="#c6f6d5", alpha=0.8, zorder=0)
    m = mechs[1]
    sel = [r for r in rows if r["mechanism"] == m]
    for phi, mk in ((0.5, "o"), (1.0, "s"), (2.0, "^")):
        rs = [r for r in sel if num(r["equivalence_ratio"]) == phi]
        o = np.array([num(r["oxygen"]) * 100 for r in rs]) + (phi - 1.0) * 0.8
        d = np.array([num(r["equilibrium_difference"]) for r in rs])
        t = np.array([num(r["temperature"]) for r in rs])
        sc = ax.scatter(o, d, c=t, cmap=RAINBOW, vmin=900, vmax=1400, marker=mk, s=22,
                        edgecolors="black", linewidths=0.3, label=f"phi {phi}", zorder=2)
    fig.colorbar(sc, ax=ax, label="start temperature (K)")
    ax.set_xlabel("O2 of the oxidiser (%)")
    ax.set_ylabel("T_eq - T_eq,GRI (K)")
    ax.set_title("equilibrium temperature of the global species (band 20 K)", fontsize=10)
    ax.legend(fontsize=7, loc="upper left")
    fig.suptitle(
        "global mechanisms against GRI-Mech 3.0 in 0D: the gas surrogate of a generic RDF, "
        "900-1400 K, 2-21 % O2, phi 0.5-2, 0-40 % flue gas",
        fontsize=10,
    )
    fig.tight_layout()
    out = os.path.join(out_dir, "fuel_gas_mechanisms.png")
    fig.savefig(out, dpi=110)
    print(f"wrote {out}")


def plane(path, areas=False):
    """Cell centres (x, y) and the cell fields of a plane mesh, in the original cell order.

    With areas=True also the area of each cell in the x-y plane (its
    bounding box: the freeboard mesh is a structured grid of rectangles).
    """
    import h5py

    with h5py.File(path, "r") as f:
        g = f["VTKHDF/internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        offs = g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
    order = np.argsort(data["OriginalCellIds"]) if "OriginalCellIds" in data else np.arange(len(c))
    out = (c[order, 0], c[order, 1], {k: v[order] for k, v in data.items()})
    if not areas:
        return out
    p = pts[conn]
    dx = np.maximum.reduceat(p[:, 0], offs[:-1]) - np.minimum.reduceat(p[:, 0], offs[:-1])
    dy = np.maximum.reduceat(p[:, 1], offs[:-1]) - np.minimum.reduceat(p[:, 1], offs[:-1])
    return (*out, (dx * dy)[order])


def need(d, names, path):
    for n in names:
        if n in d:
            return d[n]
    raise SystemExit(f"{path} has none of the cell fields {', '.join(names)}; it has {', '.join(sorted(d))}")


def grid(x, y, v):
    xs, ys = np.unique(np.round(x, 9)), np.unique(np.round(y, 9))
    out = np.full((len(ys), len(xs)), np.nan)
    out[np.searchsorted(ys, np.round(y, 9)), np.searchsorted(xs, np.round(x, 9))] = v
    return xs, ys, out


def furnace(out_dir, runs):
    panels = (
        ("temperature", ("temperature",), "temperature (°C)", (300.0, 1700.0), lambda v: v - 273.15),
        ("O2", ("Y_O2", "O2"), "O2 mass fraction", (0.0, 0.23), None),
        ("CO", ("Y_CO", "CO"), "CO mass fraction", (0.0, 0.03), None),
        ("heat release", ("heat_release_rate",), "heat release (MW/m³)", (0.0, 0.5), lambda v: v / 1e6),
        ("above 850 °C", ("exposure",), "time above 850 °C (s)", (0.0, 4.0), None),
    )
    fig, axes = plt.subplots(len(runs), len(panels), figsize=(13.0, 7.6 * len(runs)), squeeze=False)
    for row, (label, run) in enumerate(runs):
        path = os.path.join(run, "fields.vtkhdf")
        x, y, d = plane(path)
        for col, (title, names, cbar, lim, f) in enumerate(panels):
            ax = axes[row][col]
            v = need(d, names, path)
            v = f(v) if f else v
            xs, ys, V = grid(x, y, v)
            m = ax.pcolormesh(xs, ys, V, cmap=RAINBOW, vmin=lim[0], vmax=lim[1], shading="nearest")
            if title == "temperature":
                ax.contour(xs, ys, V, levels=[850.0], colors="white", linewidths=1.2)
            ax.set_aspect("equal")
            ax.set_title(f"{title}" + (f"\n{label}" if len(runs) > 1 else ""), fontsize=10)
            ax.set_xticks([0, 3, 6])
            if col == 0:
                ax.set_ylabel("height above the bed (m)")
            fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.06, fraction=0.04, label=cbar, extend="both")
    fig.suptitle(
        "generic staged furnace freeboard, 6 x 20 m, reacting: the gas surrogate of 0.6 kg/s of RDF "
        "(9.8 MW/m) from the bed at 850 °C, secondary and tertiary air (white line: 850 °C)",
        fontsize=10,
    )
    out = os.path.join(out_dir, "furnace_staged_reacting.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def models(out_dir, runs):
    """Temperature and heat release of each run, and the heat released below each height."""
    n = len(runs)
    fig = plt.figure(figsize=(2.3 * 2 * n + 4.2, 7.0))
    gs = fig.add_gridspec(1, 2 * n + 1, width_ratios=[1.0] * (2 * n) + [2.4], wspace=0.35)
    line = fig.add_subplot(gs[0, 2 * n])
    colours = ("#2b6cb0", "#e53e3e", "#38a169", "#d69e2e")
    for k, (label, run) in enumerate(runs):
        path = os.path.join(run, "fields.vtkhdf")
        x, y, d, a = plane(path, areas=True)
        t = need(d, ("temperature",), path) - 273.15
        q = need(d, ("heat_release_rate",), path)
        for j, (v, lim, cbar, title) in enumerate(
            (
                (t, (300.0, 1700.0), "temperature (°C)", "temperature"),
                (q / 1e6, (0.0, 0.5), "heat release (MW/m³)", "heat release"),
            )
        ):
            ax = fig.add_subplot(gs[0, 2 * k + j])
            xs, ys, V = grid(x, y, v)
            m = ax.pcolormesh(xs, ys, V, cmap=RAINBOW, vmin=lim[0], vmax=lim[1], shading="nearest")
            if j == 0:
                ax.contour(xs, ys, V, levels=[850.0], colors="white", linewidths=1.0)
            ax.set_aspect("equal")
            ax.set_xticks([0, 3, 6])
            ax.set_title(f"{label}\n{title}", fontsize=10)
            if k == 0 and j == 0:
                ax.set_ylabel("height above the bed (m)")
            fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.05, fraction=0.04, label=cbar, extend="both")
        # the share of the heat released below each height (per metre of depth)
        dz = 1.0
        order = np.argsort(y)
        hs, w = y[order], (q * a * dz)[order]
        rows = np.unique(np.round(hs, 9))
        cum = np.cumsum(np.bincount(np.searchsorted(rows, np.round(hs, 9)), weights=w))
        total = cum[-1]
        line.plot(cum / total, rows, color=colours[k % len(colours)], lw=2.0, label=f"{label}: {total / 1e6:.2f} MW")
    for h, name in ((3.0, "secondary air"), (8.0, "tertiary air")):
        line.axhline(h, color="0.6", lw=0.8, ls="--")
        line.text(0.02, h + 0.15, name, fontsize=8, color="0.4")
    line.set_xlim(0.0, 1.0)
    line.set_ylim(0.0, 20.0)
    # as tall as the maps (6 x 20 m each, the line panel 2.4 maps wide)
    line.set_box_aspect(20.0 / 6.0 / 2.4)
    line.yaxis.tick_right()
    line.yaxis.set_label_position("right")
    line.set_xlabel("share of the heat released below the height")
    line.set_ylabel("height above the bed (m)")
    line.grid(alpha=0.3)
    line.legend(fontsize=8, loc="upper left")
    fig.suptitle(
        "generic staged furnace: the same bed gas and air with different turbulence-chemistry interactions "
        "(white line: 850 °C)",
        fontsize=10,
    )
    out = os.path.join(out_dir, "furnace_reacting_models.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    if len(sys.argv) < 4 or sys.argv[1] not in ("surrogate", "mechanisms", "furnace", "models", "refit"):
        raise SystemExit(__doc__)
    mode, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    if mode == "surrogate":
        surrogate(out_dir, sys.argv[3])
    elif mode == "mechanisms":
        mechanisms(out_dir, sys.argv[3])
    elif mode == "refit":
        if len(sys.argv) < 5:
            raise SystemExit(__doc__)
        refit(out_dir, sys.argv[3], sys.argv[4])
    else:
        runs = []
        for a in sys.argv[3:]:
            label, _, run = a.rpartition("=")
            runs.append((label or os.path.basename(run.rstrip("/")), run))
        (furnace if mode == "furnace" else models)(out_dir, runs)


if __name__ == "__main__":
    main()
