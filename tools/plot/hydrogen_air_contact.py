"""A contact of hydrogen and air carried at 10 m/s in the low-Mach form of a
species mixture (stage AS8c).

hydrogen_air_contact.png, two panels:
  top     the tube at the end of the run (20 ms): the temperature of the
          contact of hydrogen at 300 K and air at 560 K, the hydrogen mass
          fraction and the velocity, against the exact solution (the start
          state carried along at 10 m/s);
  bottom  the velocity of the air 0.3 m behind the contact (probe `air` at
          x = 0.9 m) over the run, for that contact and for one of hydrogen
          and air both at 300 K.

    pip install matplotlib
    python3 -m tools.plot.hydrogen_air_contact OUT_DIR HOT_RUN EQUAL_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/hydrogen_air_contact.toml --out output/h2_contact
    target/release/foehn flow examples/cases/flow/hydrogen_air_contact.toml --out output/h2_contact_300 \\
        --set energy.initial=300.0

Prints the ranges the gallery quotes.
"""
import csv
import os
import sys

# the case: contact at the start (m), speed (m/s), the two temperatures (K)
X0, SPEED, T_H2, T_AIR = 0.4, 10.0, 300.0, 560.0


def table(path):
    """The columns of a CSV file of a run (comment lines skipped)."""
    if not os.path.exists(path):
        sys.exit(f"{path} is missing: run the case first (see the header of this script)")
    with open(path) as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    head, data = rows[0], rows[1:]
    return {h: [float(r[i]) for r in data] for i, h in enumerate(head)}


def column(t, name, path):
    if name not in t:
        sys.exit(f"{path} has no column `{name}`; it has: {', '.join(sorted(t))}")
    return t[name]


# the first steps, while the sharp contact of the start smears, are not
# judged in the probe
SKIP = 40


def ranges(run):
    """The numbers of a run: the end time, the temperature within 0.05 m of
    the exact contact, the velocity along the tube at the end and that of
    the probe `air` from step SKIP + 1 on (each as (lowest, highest))."""
    lp = os.path.join(run, "line_axis.csv")
    line = table(lp)
    x = column(line, "x", lp)
    temp = column(line, "temperature", lp)
    u = column(line, "u", lp)
    pp = os.path.join(run, "probes.csv")
    probe = table(pp)
    time = column(probe, "time", pp)
    air = column(probe, "air_u", pp)[SKIP:]
    xc = X0 + SPEED * time[-1]
    tw = [temp[i] for i, v in enumerate(x) if abs(v - xc) < 0.05]
    return {
        "end": time[-1],
        "contact": xc,
        "temperature": (min(tw), max(tw)),
        "velocity": (min(u), max(u)),
        "air": (min(air), max(air)),
    }


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, hot, equal = sys.argv[1:]
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out, exist_ok=True)
    lp = os.path.join(hot, "line_axis.csv")
    line = table(lp)
    x = column(line, "x", lp)
    temp = column(line, "temperature", lp)
    u = column(line, "u", lp)
    y = column(line, "Y_H2", lp)
    probes = {}
    for name, run in (("hot", hot), ("equal", equal)):
        pp = os.path.join(run, "probes.csv")
        t = table(pp)
        probes[name] = (column(t, "time", pp), column(t, "air_u", pp))
    end = probes["hot"][0][-1]
    xc = X0 + SPEED * end

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(11.0, 8.0), constrained_layout=True)
    ax.plot(
        [0.0, xc, xc, 1.0], [T_H2, T_H2, T_AIR, T_AIR], color="0.55", linestyle="--", linewidth=1.2,
        label="exact: the start state carried along at 10 m/s",
    )
    ax.plot(x, temp, color="#d62728", linewidth=2.0, label="temperature (K)")
    ax.set_xlim(0.45, 0.75)
    ax.set_ylim(260.0, 600.0)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("temperature (K)")
    ax.set_title(
        f"Hydrogen at 300 K pushes air at 560 K along the tube at 10 m/s: the contact at t = {1000 * end:.0f} ms",
        fontsize=11,
    )
    ay = ax.twinx()
    ay.plot(x, y, color="#1f77b4", linewidth=1.6, label="hydrogen mass fraction")
    ay.plot(x, [v / SPEED for v in u], color="#2ca02c", linewidth=1.6, label="velocity / 10 m/s")
    ay.set_ylim(-0.05, 1.15)
    ay.set_ylabel("mass fraction, velocity / 10 m/s")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ay.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center left", fontsize=9)

    th, uh = probes["hot"]
    te, ue = probes["equal"]
    bx.axhline(SPEED, color="0.55", linestyle="--", linewidth=1.2, label="exact: 10 m/s")
    bx.plot([1000 * v for v in te], ue, color="#9467bd", linewidth=1.4, label="hydrogen and air both at 300 K")
    bx.plot([1000 * v for v in th], uh, color="#ff7f0e", linewidth=1.4, label="hydrogen at 300 K, air at 560 K")
    bx.set_ylim(9.5, 10.5)
    bx.set_xlabel("time (ms)")
    bx.set_ylabel("velocity of the air at x = 0.9 m (m/s)")
    bx.set_title("The air 0.3 m behind the contact, every time step", fontsize=11)
    bx.legend(loc="upper left", fontsize=9)
    path = os.path.join(out, "hydrogen_air_contact.png")
    fig.savefig(path, dpi=100)
    print(f"wrote {path}")

    r, e = ranges(hot), ranges(equal)
    print(
        f"contact at {r['contact']:.3f} m: temperature {r['temperature'][0]:.2f} to {r['temperature'][1]:.2f} K, "
        f"velocity along the tube {r['velocity'][0]:.3f} to {r['velocity'][1]:.3f} m/s; "
        f"air at x = 0.9 m from step {SKIP + 1}: {r['air'][0]:.3f} to {r['air'][1]:.3f} m/s (560 K), "
        f"{e['air'][0]:.3f} to {e['air'][1]:.3f} m/s (300 K)"
    )


if __name__ == "__main__":
    main()
