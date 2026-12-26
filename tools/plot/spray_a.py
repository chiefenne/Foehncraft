"""ECN Spray A against the measurements (stage SA6; gallery and recipe of
the SA6 pull request): n-dodecane at 363 K and 150 MPa into inert gas at
900 K and 22.8 kg/m³.

spray_a.png: left, the n-dodecane vapour mass fraction with the droplets,
and the gas temperature, next to the symmetry plane z = 0 at the end of the
run, mirrored at the axis; right, the liquid length and the vapour
penetration over time against the measurements.
spray_a_mixture.png: the mixture fraction along the axis and across the
spray against the mean of the Rayleigh images.

It prints the numbers of the comparison. The measured data are downloaded
from the Engine Combustion Network (ecn.sandia.gov, open download pages)
into DATA_DIR when they are not there; they are not part of this repository:

- vapour penetration by schlieren (bkldaAL1, bkldaAL4) and the liquid
  length by Mie scattering, 3 % (bkldaAL1), nozzle 210677: Pickett et al.,
  SAE 2010-01-2106 and SAE 2011-01-0686;
- liquid length by the projected liquid volume, 0.2·10⁻³ mm³/mm² (nozzle
  210370);
- mean mixture fraction by Rayleigh scattering, nozzle 210677: Pickett et
  al., SAE 2011-01-0686.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/spray_a.toml --out output/spray_a
    python3 -m tools.plot.spray_a OUT_DIR output/spray_a DATA_DIR
"""
import io
import os
import sys
import urllib.request
import zipfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.spray_a_distortion import FUEL, history, parcels, plane  # noqa: E402

SITE = "https://ecn.sandia.gov/cvdata/assets/"
FILES = {
    "vapour": "datafiles/pen/bkldaAL1-pen.txt",
    "vapour_long": "datafiles/pen/bkldaAL4-pen.txt",
    "mie": "datafiles/liq/bkldaAL1-liq.txt",
    "plv": "datafiles/liq/ABKLDN_avg_LiqPen.txt",
    "mean": "Rayleigh/dodecane/900K22.8kg150MPa_mean.zip",
    "mean_uncertainty": "Rayleigh/dodecane/900K22.8kg150MPa_meanunc.zip",
}
# the measured stations of the profiles across the spray (mm)
STATIONS = [20.0, 30.0, 40.0]
COLOURS = ["crimson", "tab:blue", "tab:green"]


def fetch(folder):
    """The paths of the measured files, downloaded once."""
    os.makedirs(folder, exist_ok=True)
    paths = {}
    for key, name in FILES.items():
        path = os.path.join(folder, os.path.basename(name))
        if not os.path.isfile(path):
            with urllib.request.urlopen(SITE + name, timeout=60) as r:
                data = r.read()
            with open(path, "wb") as f:
                f.write(data)
        paths[key] = path
    return paths


def field_of(fields, name, run):
    if name not in fields:
        raise SystemExit(f"{run} has no cell field `{name}`; it has {', '.join(sorted(fields))}")
    return fields[name]


def series(path):
    """Time (ms), value and two-sigma error (mm) of a penetration table."""
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.split()
            try:
                rows.append([float(p) for p in parts[:4]])
            except ValueError:
                continue
    a = np.array([r for r in rows if len(r) == 4])
    # the tables pad the time after the last measurement with zeros
    return a[(a[:, 0] >= 0.0) & ((a[:, 1] > 0.0) | (a[:, 0] < 0.02))]


def rayleigh(path):
    """Axial positions, positions across (mm) and the values [across, axial]."""
    with zipfile.ZipFile(path) as z:
        def table(name):
            text = z.read(name).decode("ascii", "replace")
            return np.loadtxt(io.StringIO(text), delimiter=",", ndmin=2)

        names = z.namelist()
        image = [n for n in names if os.path.basename(n) not in ("xv.csv", "yv.csv")]
        x, y = (table(next(n for n in names if n.endswith(v))).ravel() for v in ("xv.csv", "yv.csv"))
        values = table(image[0])
    return x, y, values if values.shape == (y.size, x.size) else values.T


def measured_profile(images, station=None):
    """The mean over 0.5 mm of the image along the axis, or across the
    spray at a station (both halves averaged)."""
    x, y, z = images
    if station is None:
        return x, z[np.abs(y) <= 0.25].mean(axis=0)
    cut = z[:, np.abs(x - station) <= 0.25].mean(axis=1)
    half = np.linspace(0.0, 10.0, 101)
    return half, 0.5 * (np.interp(half, y, cut) + np.interp(-half, y, cut))


def computed_profile(quads, values, station=None):
    """The cells next to the axis, or across the spray at a station."""
    c = quads.mean(axis=1) * 1000.0
    if station is None:
        keep = c[:, 1] < c[:, 1].min() * 1.01
        order = np.argsort(c[keep, 0])
        return c[keep, 0][order], values[keep][order]
    xs = np.unique(np.round(c[:, 0], 6))
    below, above = xs[xs <= station].max(), xs[xs > station].min()
    out = []
    for at in (below, above):
        keep = np.abs(c[:, 0] - at) < 1e-5
        order = np.argsort(c[keep, 1])
        r, v = c[keep, 1][order], values[keep][order]
        out.append(v)
    w = (station - below) / (above - below)
    return r, (1.0 - w) * out[0] + w * out[1]


def half_width(r, z):
    """Where the profile falls to half its value on the axis."""
    i = int(np.argmax(z < 0.5 * z[0]))
    return float(np.interp(0.5 * z[0], [z[i], z[i - 1]], [r[i], r[i - 1]]))


def spray(out, run, data):
    fig = plt.figure(figsize=(16.0, 7.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1.0])
    quads, fields = plane(os.path.join(run, "fields.vtkhdf"))
    x, _, attrs = parcels(run)
    for i, (name, scale, label, title) in enumerate([
        (FUEL, 100.0, "vapour mass fraction (%)", "n-dodecane vapour and drops"),
        ("temperature", 1.0, "temperature (K)", "gas temperature"),
    ]):
        ax = fig.add_subplot(gs[i, 0])
        values = field_of(fields, name, run) * scale
        for sign in (1.0, -1.0):
            q = quads.copy() * 1000.0
            q[:, :, 1] *= sign
            pc = PolyCollection(q, array=values, cmap=RAINBOW, edgecolors="face", linewidths=0.1)
            pc.set_clim(values.min(), np.percentile(values, 99.9) if i == 0 else values.max())
            ax.add_collection(pc)
            if i == 0:
                ax.scatter(x[:, 0] * 1000.0, sign * np.hypot(x[:, 1], x[:, 2]) * 1000.0, s=2.0, color="white", lw=0,
                           alpha=0.7, zorder=3)
        ax.set_xlim(0.0, 60.0)
        ax.set_ylim(-14.0, 14.0)
        ax.set_aspect("equal")
        ax.set_ylabel("distance from the axis (mm)")
        ax.set_title(f"{title} at {attrs['time'] * 1000:.2f} ms", fontsize=10)
        fig.colorbar(pc, ax=ax, label=label, shrink=0.9, pad=0.01)
    ax.set_xlabel("distance from the nozzle (mm)")

    h = history(run)
    t = h["t"] * 1000.0
    for k, (key, title, curves) in enumerate([
        ("vp", "Vapour penetration", [("vapour", "measured, schlieren (1.5 ms injection)", "black"),
                                      ("vapour_long", "measured, schlieren (long injection)", "0.55")]),
        ("ll", "Liquid length", [("mie", "measured, Mie scattering 3 %", "black"),
                                 ("plv", "measured, projected liquid volume", "0.55")]),
    ]):
        ax = fig.add_subplot(gs[k, 1])
        for name, label, colour in curves:
            m = series(data[name])
            ax.plot(m[:, 0], m[:, 1], color=colour, lw=1.4, label=label)
            ax.fill_between(m[:, 0], m[:, 1] - m[:, 3], m[:, 1] + m[:, 3], color=colour, alpha=0.2, lw=0)
        ax.plot(t, h[key] * 1000.0, color="crimson", lw=1.8, label="computed")
        ax.set_xlim(0.0, t[-1])
        ax.set_ylim(0.0, 60.0 if key == "vp" else 20.0)
        ax.set_ylabel("distance from the nozzle (mm)")
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=9, loc="lower right")
    ax.set_xlabel("time after the start of injection (ms)")
    path = os.path.join(out, "spray_a.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)
    print("time (ms): vapour computed / measured, liquid computed / Mie / PLV (mm)")
    tables = {k: series(data[k]) for k in ("vapour", "mie", "plv")}
    for at in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.4):
        if at > t[-1] + 1e-6:
            break
        m = {k: np.interp(at, v[:, 0], v[:, 1]) for k, v in tables.items()}
        print(f"  {at:4.2f}: {np.interp(at, t, h['vp']) * 1000:5.1f} / {m['vapour']:5.1f}   "
              f"{np.interp(at, t, h['ll']) * 1000:5.1f} / {m['mie']:5.1f} / {m['plv']:5.1f}")


def mixture(out, run, data):
    quads, fields = plane(os.path.join(run, "fields.vtkhdf"))
    fuel = field_of(fields, FUEL, run)
    mean, error = rayleigh(data["mean"]), rayleigh(data["mean_uncertainty"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(16.0, 5.2), constrained_layout=True)
    x, z = measured_profile(mean)
    e = measured_profile(error)[1]
    a.plot(x, z, color="black", lw=1.4, label="measured, mean of the Rayleigh images")
    a.fill_between(x, z - e, z + e, color="black", alpha=0.18, lw=0, label="its 95 % interval")
    cx, cz = computed_profile(quads, fuel)
    a.plot(cx, cz, color="crimson", lw=1.8, label="computed")
    a.set_xlim(0.0, 52.0)
    a.set_ylim(0.0, 0.4)
    a.set_xlabel("distance from the nozzle (mm)")
    a.set_title("Mixture fraction on the axis", fontsize=10)
    print("axial station (mm): mixture fraction on the axis computed / measured, half-width computed / measured (mm)")
    for station, colour in zip(STATIONS, COLOURS):
        r, m = measured_profile(mean, station)
        c, v = computed_profile(quads, fuel, station)
        b.plot(r, m, color=colour, lw=1.4, ls="--")
        b.plot(c, v, color=colour, lw=1.8, label=f"{station:.0f} mm from the nozzle")
        print(f"  {station:4.0f}: {v[0]:.3f} / {np.interp(station, x, z):.3f}   "
              f"{half_width(c, v):.2f} / {half_width(r, m):.2f}")
    b.plot([], [], color="black", lw=1.8, label="computed")
    b.plot([], [], color="black", lw=1.4, ls="--", label="measured")
    b.set_xlim(0.0, 10.0)
    b.set_ylim(0.0, None)
    b.set_xlabel("distance from the axis (mm)")
    b.set_title("Mixture fraction across the spray", fontsize=10)
    for ax in (a, b):
        ax.set_ylabel("mixture fraction")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=9)
    path = os.path.join(out, "spray_a_mixture.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    measured = fetch(sys.argv[3])
    spray(sys.argv[1], sys.argv[2], measured)
    mixture(sys.argv[1], sys.argv[2], measured)
