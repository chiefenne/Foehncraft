"""One converting solid fuel particle (step 35, BFB-5): three figures.

history  fuel_particle_history.png: the generic refuse-derived fuel particle
         in a freeboard gas (the JSON of `foehn --json fuel particle`): its
         temperature with the events, what it holds, and the gas it gave off.
tga      fuel_particle_tga.png: the thermogravimetric ramp of the three
         pseudo-components (mass and its rate over the temperature), the
         tool against the quadrature of each fraction.
map      fuel_particle_map.png: the particle of a case run over a grid of
         diameters and gas temperatures: burnout time and peak temperature
         (runs foehn, about 100 runs of under a second each).
all      the three, from the folder of tools/check/fuel_particle_bfb5.py.

    pip install matplotlib numpy
    target/release/foehn --json fuel particle examples/cases/fuel/particle_generic_rdf.toml > output/fuel/particle.json
    python3 -m tools.plot.fuel_particle history OUT_DIR output/fuel/particle.json
    target/release/foehn --json fuel particle examples/cases/fuel/particle_tga_three_components.toml > output/fuel/tga.json
    python3 -m tools.plot.fuel_particle tga OUT_DIR output/fuel/tga.json
    python3 -m tools.plot.fuel_particle map OUT_DIR target/release/foehn examples/cases/fuel/particle_generic_rdf.toml
    python3 -m tools.plot.fuel_particle all OUT_DIR target/release/foehn target/fuel-particle-check
"""

import json
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

from tools.plot.colormaps import RAINBOW

R = 8.314_462_618
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CASES = os.path.join(REPO, "examples", "cases", "fuel")

COLOURS = {
    "water": "#63b3ed",
    "volatiles": "#ed8936",
    "char": "#2d3748",
    "ash": "#a0aec0",
    "H2O": "#4fd1c5",
    "CO": "#d69e2e",
    "CO2": "#718096",
    "CH4": "#2b6cb0",
    "H2": "#38a169",
    "O2": "#e53e3e",
    "N2": "#b794f4",
}


def load(path):
    with open(path) as f:
        r = json.load(f)
    return r.get("result", r)


def series(r, key):
    return np.array([row[key] for row in r["series"]])


def history(out_dir, path):
    r = load(path)
    t = series(r, "t")
    ev = r["events"]
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4))

    # 1. temperature and events
    ax = axes[0]
    temp = series(r, "temperature") - 273.15
    ax.plot(t, temp, color="#c53030", lw=2.0, label="particle")
    gas_t = r["gas"]["temperature"]
    marks = [("dry", ev.get("drying_end"), "#3182ce"), ("95 % volatiles", ev.get("devolatilisation_95"), "#dd6b20"),
             ("burnout", ev.get("burnout"), "#1a202c")]
    for name, x, c in marks:
        if x is not None:
            ax.axvline(x, color=c, ls="--", lw=1.0)
            ax.text(x, 0.03, f" {name}\n {x:.2f} s", color=c, fontsize=8, transform=ax.get_xaxis_transform())
    ax.axhline(gas_t - 273.15, color="#718096", lw=1.0, ls=":", label="gas")
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(0.0, t[-1])
    ax.set_xlabel("time (s), linear to 1 s, then logarithmic")
    ax.set_ylabel("temperature (°C)")
    ax.set_title(f"peak {ev['peak_temperature'][0] - 273.15:.0f} °C at {ev['peak_temperature'][1]:.1f} s", fontsize=10)
    ax.legend(loc="upper left", fontsize=8)

    # 2. what the particle holds, per kg at the start
    ax = axes[1]
    ash = series(r, "mass") - series(r, "water") - series(r, "volatiles") - series(r, "char")
    stack = [series(r, "water"), series(r, "volatiles"), series(r, "char"), ash]
    names = ["water", "volatiles", "char", "ash"]
    ax.stackplot(t, *stack, labels=names, colors=[COLOURS[n] for n in names], alpha=0.95)
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(0.0, t[-1])
    ax.set_xlabel("time (s), linear to 1 s, then logarithmic")
    ax.set_ylabel("kg per kg of the particle at the start")
    ax.set_ylim(0, 1.02)
    ax.legend(loc="upper right", fontsize=8)
    ax.set_title(f"d_0 {r['start']['diameter'] * 1e3:.2f} mm, {r['start']['mass'] * 1e6:.3f} mg", fontsize=10)

    # 3. gas given off (taken: < 0)
    ax = axes[2]
    released = np.array([row["released"] for row in r["series"]])
    for j, slot in enumerate(r["slots"]):
        y = released[:, j]
        if np.max(np.abs(y)) < 0.01:
            continue
        name = slot["species"]
        ax.plot(t, y, lw=1.8, color=COLOURS.get(name, "#805ad5"), label=name + ("" if slot["carried"] else " (not carried)"))
    ax.axhline(0.0, color="#a0aec0", lw=0.8)
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(0.0, t[-1])
    ax.set_xlabel("time (s), linear to 1 s, then logarithmic")
    ax.set_ylabel("gas released (kg per kg of particle)")
    c = r["closure"]
    ax.set_title(f"closed: mass {c['mass']:.0e}, energy {c['energy']:.0e}", fontsize=10)
    ax.legend(loc="upper left", fontsize=8, ncol=2, title="above 0.01 kg/kg", title_fontsize=8)
    x = r["gas"]["mole_fractions"]
    fig.suptitle(f"One {r['name']} particle in flue gas at {gas_t - 273.15:.0f} °C with {x.get('O2', 0) * 100:.0f} % O2 "
                 f"(BFB-5)", fontsize=11)
    fig.tight_layout()
    out = os.path.join(out_dir, "fuel_particle_history.png")
    fig.savefig(out, dpi=110)
    print(out)


def fraction_curves(r, t, temp):
    """V_i(t)/V_0 of each parallel fraction along the run's temperature (trapezoid on a fine path)."""
    out = []
    for route in r["routes"]:
        a, e = route_rate(route)
        fine = np.linspace(t[0], t[-1], 40 * len(t))
        tf = np.interp(fine, t, temp)
        k = a * np.exp(-e / (R * tf))
        integral = np.concatenate([[0.0], np.cumsum(0.5 * (k[1:] + k[:-1]) * np.diff(fine))])
        out.append((route["share"], route["share"] * np.exp(-np.interp(t, fine, integral))))
    return out


def route_rate(route):
    """A and E of the report's text `A = 1e7, E = 1.0000e5 J/mol`."""
    numbers = re.findall(r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?", route["rate"])
    return float(numbers[0]), float(numbers[-1])


def tga(out_dir, path):
    r = load(path)
    t = series(r, "t")
    temp = series(r, "temperature")
    v = series(r, "volatiles")
    v0 = v[0]
    m = series(r, "mass")
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.4))
    ax = axes[0]
    ax.plot(temp - 273.15, m, color="#2d3748", lw=2.2, label="sample mass")
    ax.plot(temp - 273.15, v / v0, color="#dd6b20", lw=1.6, label="volatiles left / V_0")
    ax.set_xlabel("temperature (°C)")
    ax.set_ylabel("mass per start mass")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8)
    ax.set_title("10 K/min in nitrogen: moisture, then three fractions", fontsize=10)
    ax = axes[1]
    heating = temp < temp.max() - 1e-6
    temp, v, t = temp[heating], v[heating], t[heating]
    rate = -np.gradient(v / v0, temp)
    ax.fill_between(temp - 273.15, 0, rate * 10.0 * 100.0, color="#fbd38d", alpha=0.6, label="tool, all fractions")
    palette = ["#38a169", "#3182ce", "#d53f8c"]
    labels = ["hemicellulose-like", "cellulose-like", "plastics-like"]
    for i, (share, vi) in enumerate(fraction_curves(r, t, temp)):
        ri = -np.gradient(vi, temp)
        ax.plot(temp - 273.15, ri * 10.0 * 100.0, color=palette[i % 3], lw=1.6,
                label=f"{labels[i % 3]} {share:.2f} (quadrature)")
    ax.set_xlabel("temperature (°C)")
    ax.set_ylabel("release rate (% of V_0 per minute)")
    ax.legend(fontsize=8)
    ax.set_title("rate of release (DTG)", fontsize=10)
    fig.tight_layout()
    out = os.path.join(out_dir, "fuel_particle_tga.png")
    fig.savefig(out, dpi=110)
    print(out)


def set_key(text, section, key, value):
    """Sets `key = value` in `[section]` of a TOML text (the key must be there)."""
    lines = text.splitlines()
    inside = False
    for i, line in enumerate(lines):
        head = re.match(r"^\s*\[([^\]]+)\]\s*$", line)
        if head:
            inside = head.group(1).strip() == section
            continue
        if inside and re.match(rf"^\s*{re.escape(key)}\s*=", line):
            lines[i] = f"{key} = {value}"
            return "\n".join(lines) + "\n"
    raise KeyError(f"[{section}] {key}")


def one(foehn, text):
    with tempfile.NamedTemporaryFile("w", suffix=".toml", delete=False) as f:
        f.write(text)
        name = f.name
    try:
        done = subprocess.run([foehn, "--json", "fuel", "particle", name], capture_output=True, text=True, check=False)
    finally:
        os.unlink(name)
    if done.returncode != 0:
        raise SystemExit(done.stderr or done.stdout)
    r = json.loads(done.stdout)
    r = r.get("result", r)
    return r["events"]["burnout"], r["events"]["peak_temperature"][0], r["events"]["devolatilisation_95"]


def particle_map(out_dir, foehn, case):
    with open(case) as f:
        base = f.read()
    diameters = np.geomspace(0.2e-3, 6.0e-3, 11)
    temperatures = np.linspace(973.15, 1373.15, 9)
    jobs = []
    for tg in temperatures:
        for d in diameters:
            text = set_key(base, "particle", "diameter", f"{d:.6e}")
            text = set_key(text, "gas", "temperature", f"{tg:.2f}")
            text = set_key(text, "gas", "radiation_temperature", f"{tg + 50.0:.2f}")
            end = 400.0 * (d / 1e-3) ** 2 + 200.0
            text = set_key(text, "run", "end_time", f"{end:.1f}")
            text = set_key(text, "run", "output_interval", f"{end / 4000.0:.4f}")
            jobs.append(text)
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 2) as pool:
        got = list(pool.map(lambda text: one(foehn, text), jobs))
    burnout = np.array([g[0] if g[0] is not None else np.nan for g in got]).reshape(len(temperatures), len(diameters))
    peak = np.array([g[1] for g in got]).reshape(len(temperatures), len(diameters)) - 273.15
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6))
    x, y = diameters * 1e3, temperatures - 273.15
    ax = axes[0]
    pc = ax.pcolormesh(x, y, burnout, cmap=RAINBOW, norm=LogNorm(vmin=np.nanmin(burnout), vmax=np.nanmax(burnout)),
                       shading="gouraud")
    cs = ax.contour(x, y, burnout, levels=[1, 3, 10, 30, 100, 300, 1000], colors="white", linewidths=0.9)
    ax.clabel(cs, fmt="%g s", fontsize=8)
    fig.colorbar(pc, ax=ax, label="burnout time (s)")
    ax.set_xscale("log")
    ax.set_xlabel("particle diameter (mm)")
    ax.set_ylabel("gas temperature (°C)")
    ax.set_title("time to burn out (dry, release, char)", fontsize=10)
    ax = axes[1]
    above = peak - y[:, None]
    pc = ax.pcolormesh(x, y, above, cmap=RAINBOW, shading="gouraud")
    cs = ax.contour(x, y, above, levels=[20, 30, 40, 50, 60, 70, 80], colors="white", linewidths=0.9)
    ax.clabel(cs, fmt="%g K", fontsize=8)
    fig.colorbar(pc, ax=ax, label="peak particle temperature above the gas (K)")
    ax.set_xscale("log")
    ax.set_xlabel("particle diameter (mm)")
    ax.set_ylabel("gas temperature (°C)")
    ax.set_title("how much hotter than the gas the particle gets", fontsize=10)
    for a in axes:
        a.xaxis.set_major_locator(FixedLocator([0.2, 0.5, 1.0, 2.0, 5.0]))
        a.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        a.xaxis.set_minor_locator(NullLocator())
        a.xaxis.set_minor_formatter(NullFormatter())
    fig.suptitle("Generic refuse-derived fuel particle in 5 % O2 flue gas, walls 50 K above the gas (BFB-5)", fontsize=11)
    fig.tight_layout()
    out = os.path.join(out_dir, "fuel_particle_map.png")
    fig.savefig(out, dpi=110)
    print(out)


def main():
    if len(sys.argv) < 4 or sys.argv[1] not in ("history", "tga", "map", "all"):
        raise SystemExit(__doc__)
    mode, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    if mode == "history":
        history(out_dir, sys.argv[3])
    elif mode == "tga":
        tga(out_dir, sys.argv[3])
    elif mode == "map":
        particle_map(out_dir, sys.argv[3], sys.argv[4])
    else:
        work = sys.argv[4]
        history(out_dir, os.path.join(work, "rdf.json"))
        tga(out_dir, os.path.join(work, "tga-ramp-three-fractions.json"))
        particle_map(out_dir, sys.argv[3], os.path.join(CASES, "particle_generic_rdf.toml"))


if __name__ == "__main__":
    main()
