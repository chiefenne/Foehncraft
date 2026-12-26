"""Write the condensed species of the fog's library liquids (fog track C11):
the records NC7H16(L), NC12H26(L), IC8H18(L), CH3OH(L) and NH3(L) of
crates/foehncraft-flow/data/species-condensed.toml.

A record has a heat capacity c_p = a1 + a2 T (over R) and an enthalpy
constant a6 such that the enthalpy of the vapour record of the same species
minus that of the liquid is the latent heat. Both are fitted together from
the triple point to 20 K above the boiling point: h_vapour - h_liquid to the
latent heat of the liquid library (the fits of
crates/foehncraft-kernels/src/liquids.rs, from the NIST WebBook) and, with a
tenth of the weight, c_p to its heat capacity. The latent heat of a fog is
that difference, so it goes first: near the boiling point the ideal-gas
enthalpy of the vapour record is above that of the real saturated vapour,
and the c_p of the liquid record takes that up. The entropy constant a7 puts
the two phases into equilibrium at the normal boiling point and 1 atm; it is
as meaningful as that of the vapour (a7 = 0 in some vapour records: not for
chemical equilibrium).

    python3 tools/data/condensed_species.py            # print the records
    python3 tools/data/condensed_species.py --check    # compare with the file
"""

import re
import sys
import tomllib
from pathlib import Path

import numpy as np

R = 8.314462618
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates/foehncraft-flow/data"
# vapour species: liquid of the library
PAIRS = {
    "NC7H16": "N_HEPTANE",
    "NC12H26": "N_DODECANE",
    "IC8H18": "ISO_OCTANE",
    "CH3OH": "METHANOL",
    "NH3": "AMMONIA",
}


def liquid(const):
    """The numbers of `pub const <const>` of liquids.rs."""
    src = (ROOT / "crates/foehncraft-kernels/src/liquids.rs").read_text()
    body = src[src.index(f"pub const {const}: LiquidData") :]
    body = body[: body.index("\n};")]
    out = {}
    for k, v in re.findall(r"(\w+): (\[[^\]]*\]|[-\d.e+_]+),", body):
        v = v.replace("_", "")
        out[k] = np.array([float(x) for x in v.strip("[]").split(",") if x.strip()])
    return {k: v if len(v) > 1 else float(v[0]) for k, v in out.items()}


def cp_liquid(l, t):
    th = 1 - t / l["tc"]
    a = l["cp"]
    return a[0] + a[1] / th + a[2] * th + a[3] * th**2


def latent(l, t):
    th = 1 - t / l["tc"]
    a = l["latent"]
    return th**0.38 * (a[0] + th * (a[1] + th * (a[2] + th * a[3])))


def gas(name):
    for f in ("species-vapours.toml", "species-gri30.toml"):
        rec = tomllib.loads((DATA / f).read_text())["species"].get(name)
        if rec:
            return rec
    raise SystemExit(f"no record {name}")


def h_gas(rec, t):
    """h/R (K) of the vapour; below its range with the c_p of the edge."""
    lo = rec["temperature"][0]
    a = rec["coefficients"][0]
    te = np.maximum(t, lo)
    h = sum(a[k] * te ** (k + 1) / (k + 1) for k in range(5)) + a[5]
    return h + sum(a[k] * lo**k for k in range(5)) * (t - te)


def s_gas(rec, t):
    a = rec["coefficients"][0]
    return a[0] * np.log(t) + sum(a[k] * t**k / k for k in range(1, 5)) + a[6]


def record(name):
    rec, l = gas(name), liquid(PAIRS[name])
    m = rec["molar_mass"]
    t = np.linspace(l["t_min"], l["tb"] + 20.0, 60)
    cp, lat = cp_liquid(l, t) * m / R, latent(l, t) * m / R
    # unknowns a1, a2, a6; rows weighted to the relative error
    one, zero = np.ones_like(t), np.zeros_like(t)
    rows = np.vstack(
        [
            np.column_stack([one, t, zero]) / cp[:, None],
            np.column_stack([t, t**2 / 2, one]) / lat[:, None] * 10.0,
        ]
    )
    rhs = np.concatenate([one, (h_gas(rec, t) - lat) / lat * 10.0])
    a1, a2, a6 = np.linalg.lstsq(rows, rhs, rcond=None)[0]
    h_l = a1 * t + a2 * t**2 / 2 + a6
    tb = l["tb"]
    lb = h_gas(rec, tb) - (a1 * tb + a2 * tb**2 / 2 + a6)
    a7 = s_gas(rec, tb) - lb / tb - (a1 * np.log(tb) + a2 * tb)
    e_l = np.max(np.abs((h_gas(rec, t) - h_l) / lat - 1))
    e_c = np.max(np.abs((a1 + a2 * t) / cp - 1))
    row = f"[{a1:.10e}, {a2:.10e}, 0.0, 0.0, 0.0, {a6:.10e}, {a7:.10e}]"
    comp = ", ".join(f"{k} = {v:.1f}" for k, v in rec["composition"].items() if v)
    return "\n".join(
        [
            f"# {l_name(name)}: latent heat with the vapour {name} within {100 * e_l:.1f} %, c_p within "
            f"{100 * e_c:.1f} % of the liquid library ({t[0]:.0f} to {t[-1]:.0f} K)",
            f'[species."{name}(L)"]',
            f"composition = {{ {comp} }}",
            f"molar_mass = {m!r}",
            f"temperature = [{l['t_min']:.2f}, {l['tb']:.2f}, {t[-1]:.2f}]",
            "coefficients = [",
            f"  {row},",
            f"  {row},",
            "]",
            'geometry = "condensed"',
            "well_depth = 0.0",
            "diameter = 0.0",
        ]
    )


def l_name(name):
    return PAIRS[name].lower().replace("_", "-")


def main(argv):
    text = "\n\n".join(record(n) for n in PAIRS) + "\n"
    if "--check" in argv:
        same = text in (DATA / "species-condensed.toml").read_text()
        print("species-condensed.toml is up to date" if same else "species-condensed.toml differs")
        raise SystemExit(0 if same else 1)
    print(text, end="")


if __name__ == "__main__":
    main(sys.argv[1:])
