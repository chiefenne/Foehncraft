"""Fits the CO burnout of a global mechanism for the gas of a solid fuel to
GRI-Mech 3.0 in 0D (step 35, BFB-2d, D461) and writes the mechanism
`fuel-gas-gri-refit` (crates/foehncraft-flow/data/mechanisms/).

    python3 tools/data/fuel_gas_refit.py [--foehn PATH] [--shift] [--h2o-order C]
        [--start X ...] [--evaluations N] [--write]

The mechanism has one-way steps only (so the eddy dissipation model can burn
it): the methane step of Westbrook & Dryer, the CO oxidation and the CO2
dissociation, the hydrogen pair of `westbrook-dryer-oxy-h2` and, with
`--shift`, a water-gas shift pair and the steam reforming step of Jones &
Lindstedt (without them rich gas ends up to 105 K off its equilibrium at
5 s). Fitted are

    CO + 0.5 O2 => CO2      k_f [CO] [O2]^b [H2O]^c,   k_f = A exp(-T_a/T)
    CO2 => CO + 0.5 O2      k_r [CO2] [O2]^(b-0.5) [H2O]^c
    CO + H2O => CO2 + H2    k_s [CO] [H2O],            k_s = A_s exp(-T_s/T)
    CO2 + H2 => CO + H2O    k_s/K_c

Each reverse rate is k/K_c of the GRI-Mech 3.0 thermo, written as a modified
Arrhenius law fitted to it from 1000 to 2500 K, so the pairs hold their
equilibria (the fit reports how close). The search (Nelder-Mead) runs over
ln (k_f [O2]^b [H2O]^c) of a reference gas (1500 K, 1 atm, 3 % O2, 15 %
H2O), T_a, b, c and, with `--shift`, ln (k_s [H2O]) of that gas and T_s;
`--h2o-order` holds c. It minimises the mean square of ln(t_b / t_b,GRI)
over the states of the matrix of `compare_fuel_gas_mechanisms.toml` with a
start temperature of 1100 K or more and an equivalence ratio up to 1 where
GRI-Mech 3.0 burns its CO out (t_b: the CO burnout time from the CO peak to
95 %, `chemistry.compare`; a state the candidate does not burn out counts
as burnt out at `end_time`) and, with `--shift`, of the rich states'
distance of the temperature at end_time from their own equilibrium against
that of GRI-Mech 3.0, 20 K weighing like a factor 1.5. The burnout time of
a rich state is not fitted: there it measures the slow approach to a rich
equilibrium, and GRI-Mech 3.0's own values jump by factors up to 10^4
between neighbouring states.

Each evaluation is one `foehn chemistry compare` run of the candidate against
a cheap stand-in reference (about 4 s on 2 threads); the results of
GRI-Mech 3.0 are computed once and kept in target/fuel-gas-refit/. Without
`--write` the script prints the fit and leaves the YAML file alone;
`--evaluations 0` evaluates and writes the start as given.

The built-in mechanism came from three searches (12-11): the CO step alone
from the Andersen et al. (2009) values (57 of 96 states within 1.5x, rich
gas up to 105 K off), then with the shift and reforming steps from there,
then with c held at 0 (a negative H2O order came out, about -0.15, which
the regularised orders of the kernel would turn into a rate that vanishes
in dry gas; holding it at 0 cost nothing). Its numbers:

    python3 tools/data/fuel_gas_refit.py --shift --h2o-order 0 --evaluations 0 \
        --start 7.1913 2.3221 0.9831 0 0.7603 9.3498 --write
"""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fuel-gas-refit"
CASE = REPO / "examples/cases/chemistry/compare_fuel_gas_mechanisms.toml"
GRI = REPO / "crates/foehncraft-flow/data/mechanisms/gri30.yaml"
OUT = REPO / "crates/foehncraft-flow/data/mechanisms/fuel-gas-gri-refit.yaml"
NAME = "fuel-gas-gri-refit"
R_CAL = 1.987204259  # cal/(mol K)
R_SI = 8.314462618
P_STANDARD = 101325.0
T_REF = 1500.0
MIN_T = 1100.0

# the steps that stay as in westbrook-dryer-oxy-h2 (cm, mol, s, cal/mol)
FIXED = """\
- equation: CH4 + 1.5 O2 => CO + 2 H2O
  rate-constant: {{A: 1.59e+13, b: 0.0, Ea: 47800.0}}
  orders: {{CH4: 0.7, O2: 0.8}}
- equation: CO + 0.5 O2 => CO2
  rate-constant: {{A: {af:.6e}, b: 0.0, Ea: {ef:.1f}}}
  orders: {{CO: 1.0, O2: {b:.4f}, H2O: {c:.4f}}}
  nonreactant-orders: true
- equation: CO2 => CO + 0.5 O2
  rate-constant: {{A: {ar:.6e}, b: {nr:.4f}, Ea: {er:.1f}}}
  orders: {{CO2: 1.0, O2: {br:.4f}, H2O: {c:.4f}}}
  nonreactant-orders: true
- equation: H2 + 0.5 O2 => H2O
  rate-constant: {{A: 5.00e+20, b: -1.0, Ea: 30000.0}}
  orders: {{H2: 0.25, O2: 1.5}}
- equation: H2O => H2 + 0.5 O2
  rate-constant: {{A: 2.93e+20, b: -0.877, Ea: 87900.0}}
  orders: {{H2: -0.75, O2: 1.0, H2O: 1.0}}
  nonreactant-orders: true
"""


def nasa(species):
    """The NASA-7 records of GRI-Mech 3.0 for the named species."""
    with open(GRI) as f:
        doc = yaml.load(f, Loader=yaml.BaseLoader)
    out = {}
    for s in doc["species"]:
        if s["name"] in species:
            t = s["thermo"]
            out[s["name"]] = (
                [float(x) for x in t["temperature-ranges"]],
                [[float(x) for x in d] for d in t["data"]],
            )
    return out


def g_over_rt(rec, t):
    ranges, data = rec
    a = data[0] if t < ranges[1] else data[1]
    h = a[0] + a[1] * t / 2 + a[2] * t**2 / 3 + a[3] * t**3 / 4 + a[4] * t**4 / 5 + a[5] / t
    s = a[0] * math.log(t) + a[1] * t + a[2] * t**2 / 2 + a[3] * t**3 / 3 + a[4] * t**4 / 4 + a[6]
    return h - s


THERMO = None
CO_OXIDATION = {"CO2": 1.0, "CO": -1.0, "O2": -0.5}
SHIFT = {"CO2": 1.0, "H2": 1.0, "CO": -1.0, "H2O": -1.0}


def kc(t, nu=CO_OXIDATION):
    """K_c of a reaction (net coefficients `nu`) in (mol/cm3)^dnu, from the
    thermo of GRI-Mech 3.0 at the standard pressure of the kernels."""
    global THERMO
    if THERMO is None:
        THERMO = nasa({"CO", "O2", "CO2", "H2", "H2O"})
    g = sum(v * g_over_rt(THERMO[s], t) for s, v in nu.items())
    dnu = sum(nu.values())
    return math.exp(-g) * (P_STANDARD / (R_SI * t) * 1e-6) ** dnu


def reverse_fit(af, ta, nu=CO_OXIDATION):
    """A modified Arrhenius law of k_f/K_c from 1000 to 2500 K: (A, n, Ea in
    cal/mol) and the largest relative deviation."""
    ts = np.linspace(1000.0, 2500.0, 61)
    y = np.array([math.log(af) - ta / t - math.log(kc(t, nu)) for t in ts])
    m = np.column_stack([np.ones_like(ts), np.log(ts), -1.0 / ts])
    coef, *_ = np.linalg.lstsq(m, y, rcond=None)
    dev = np.max(np.abs(np.exp(m @ coef - y) - 1.0))
    return math.exp(coef[0]), coef[1], coef[2] * R_CAL, dev


# a reference gas at T_REF and 1 atm with 3 % O2 and 15 % H2O: the first
# number of the search is ln of the rate constant times [O2]^b [H2O]^c there,
# so that a change of an order keeps the rate of that gas (in mol/cm3 the
# concentrations are about 1e-7, and an order alone would move it by decades)
C_REF = P_STANDARD / (R_SI * T_REF) * 1e-6
LN_O2_REF = math.log(0.03 * C_REF)
LN_H2O_REF = math.log(0.15 * C_REF)


def unpack(x):
    """The numbers of the search -> the YAML numbers and the largest K_c
    deviation of the pairs. x: ln (k_f [O2]^b [H2O]^c) of the reference gas
    (cgs), T_a (1000 K), b, c of the CO oxidation; with the shift also
    ln (k_s [H2O]) of the reference gas and its T_a (1000 K)."""
    lnr, ta, b, c = x[:4]
    lnk = lnr - b * LN_O2_REF - c * LN_H2O_REF
    ta *= 1000.0
    af = math.exp(lnk + ta / T_REF)
    ar, nr, er, dev = reverse_fit(af, ta)
    p = dict(af=af, ef=ta * R_CAL, b=b, c=c, ar=ar, nr=nr, er=er, br=b - 0.5)
    if len(x) > 4:
        tas = x[5] * 1000.0
        a_s = math.exp(x[4] - LN_H2O_REF + tas / T_REF)
        asr, nsr, esr, dev_s = reverse_fit(a_s, tas, SHIFT)
        p.update(a_s=a_s, es=tas * R_CAL, asr=asr, nsr=nsr, esr=esr)
        dev = max(dev, dev_s)
    return p, dev


SHIFT_STEPS = """\
- equation: CO + H2O => CO2 + H2
  rate-constant: {{A: {a_s:.6e}, b: 0.0, Ea: {es:.1f}}}
- equation: CO2 + H2 => CO + H2O
  rate-constant: {{A: {asr:.6e}, b: {nsr:.4f}, Ea: {esr:.1f}}}
- equation: CH4 + H2O => CO + 3 H2
  rate-constant: {{A: 3.00e+11, b: 0.0, Ea: 30000.0}}
"""


DESCRIPTION = """\
A global mechanism for the gas of a solid fuel (CH4, CO, H2, CO2, H2O, N2)
with its CO burnout fitted to GRI-Mech 3.0 in 0D (step 35, BFB-2d). The
steps: the methane step of Westbrook & Dryer (1981); the CO oxidation and
CO2 dissociation in the form of Andersen, Rasmussen, Giselsson & Glarborg
(2009), with the rate constant and the O2 order of the CO oxidation fitted
(its H2O order held at {c:g}); the hydrogen pair of westbrook-dryer-oxy-h2;
a water-gas shift pair with a fitted rate constant; and the steam
reforming step of Jones & Lindstedt (1988), so that rich gas reaches its
equilibrium. The fit (tools/data/fuel_gas_refit.py) minimises the mean
square of ln(t_b/t_b,GRI), t_b the CO burnout time from the CO peak to
95 %, over the {n} states from 1100 K on with an equivalence ratio up to 1
where GRI-Mech 3.0 burns its CO out, and the distance of the end state at
5 s from equilibrium against that of GRI-Mech 3.0 over the rich states
(the 216 start states of compare_fuel_gas_mechanisms.toml: 900-1400 K,
2-21 % O2, equivalence ratio 0.5-2, 0-40 % flue gas). The reverse steps
are k_f/K_c of the GRI-Mech 3.0 thermo, written as modified Arrhenius laws
(within {dev:.1f} % from 1000 to 2500 K). All steps are one-way, so the eddy
dissipation model can burn it. A fit, not a published scheme: the 0D
comparison is its check (gallery 406u). Units cm, mol, s, cal/mol. The
species data come from the built-in species database (GRI-Mech 3.0 thermo
and transport). Written for Foehncraft (step 35, BFB-2d).
"""


def mechanism_yaml(x, n_states=0):
    p, dev = unpack(x)
    head = "description: |-\n" + "".join(
        "  " + line + "\n"
        for line in DESCRIPTION.format(n=n_states, dev=100 * dev, c=p["c"]).rstrip().split("\n")
    )
    steps = FIXED.format(**p)
    if p["c"] == 0.0:
        steps = steps.replace(", H2O: 0.0000}", "}")
    return (
        head
        + "\nunits: {length: cm, time: s, quantity: mol, activation-energy: cal/mol}\n\n"
        + "phases:\n"
        + f"- name: {NAME}\n"
        + "  thermo: ideal-gas\n"
        + "  elements: [O, H, C, N, Ar]\n"
        + "  species: [CH4, O2, CO, CO2, H2O, H2, N2, AR]\n"
        + "  kinetics: gas\n\n"
        + "reactions:\n"
        + steps
        + (SHIFT_STEPS.format(**p) if "a_s" in p else "")
    )


def compare(foehn, reference, mechanisms, tag, matrix=None):
    """Runs `foehn chemistry compare` on the matrix of CASE (or `matrix`) and
    returns the CSV rows."""
    with open(CASE, "rb") as f:
        case = tomllib.load(f)["compare"]
    if matrix:
        case.update(matrix)
    WORK.mkdir(parents=True, exist_ok=True)
    path = WORK / f"{tag}.toml"
    out = WORK / f"{tag}.csv"
    lines = ["[compare]"]
    lines.append(f'reference = "{reference}"')
    lines.append("mechanisms = [" + ", ".join(f'"{m}"' for m in mechanisms) + "]")
    for k in ("pressure", "end_time", "samples"):
        lines.append(f"{k} = {case[k]}")
    lines.append("fuel = { " + ", ".join(f"{k} = {v}" for k, v in case["fuel"].items()) + " }")
    for k in ("temperatures", "oxygen", "equivalence_ratios", "recirculation"):
        lines.append(f"{k} = [" + ", ".join(repr(float(v)) for v in case[k]) + "]")
    path.write_text("\n".join(lines) + "\n")
    done = subprocess.run(
        [foehn, "chemistry", "compare", str(path), "--csv", str(out)],
        capture_output=True,
        text=True,
        check=False,
    )
    if done.returncode != 0:
        raise RuntimeError(done.stderr[-2000:] or done.stdout[-2000:])
    with open(out) as f:
        return list(csv.DictReader(f)), case["end_time"]


def key(r):
    return (float(r["temperature"]), float(r["oxygen"]), float(r["equivalence_ratio"]), float(r["recirculation"]))


def num(s):
    return float(s) if s not in ("", "NaN", "nan") else None


def state(r):
    """What the fit reads of a row: the burnout time and the distance of the
    end temperature from the mechanism's own equilibrium."""
    return {
        "burnout": num(r["burnout_time"]),
        "end_gap": float(r["end_temperature"]) - float(r["equilibrium_temperature"]),
    }


def reference_states(foehn, tag="gri30", matrix=None):
    path = WORK / f"{tag}-states.json"
    if path.exists() and matrix is None:
        return {tuple(json.loads(k)): v for k, v in json.loads(path.read_text()).items()}
    rows, _ = compare(foehn, "gri30", ["westbrook-dryer-oxy-h2"], tag, matrix)
    ref = {key(r): state(r) for r in rows if r["mechanism"] == "gri30"}
    if matrix is None:
        path.write_text(json.dumps({json.dumps(k): v for k, v in ref.items()}, indent=0))
    return ref


def candidate_states(foehn, x, tag="candidate", matrix=None):
    path = WORK / f"{tag}.yaml"
    path.write_text(mechanism_yaml(x))
    rows, end = compare(foehn, "westbrook-dryer-oxy-h2", [str(path)], tag, matrix)
    return {key(r): state(r) for r in rows if r["mechanism"] == str(path)}, end


# the end state of a rich mixture: 20 K off the distance of GRI-Mech 3.0 from
# its equilibrium at end_time weighs like a burnout time off by a factor 1.5
GAP_SCALE = 20.0 / math.log(1.5)


def score(ref, cand, end, min_t=MIN_T, band=1.5, max_phi=1.0, rich=False):
    """The mean square of ln(t_b/t_b,GRI) over the judged states (and, with
    `rich`, of the end gaps of the rich states over GAP_SCALE); the states
    within the band; the judged states; the log ratios."""
    logs, terms, within, judged = [], [], 0, 0
    for k, r in ref.items():
        if k[0] < min_t:
            continue
        if k[2] > max_phi:
            if rich:
                terms.append(((cand[k]["end_gap"] - r["end_gap"]) / GAP_SCALE) ** 2)
            continue
        tr = r["burnout"]
        if tr is None:
            continue
        judged += 1
        tc = cand[k]["burnout"]
        q = (tc if tc is not None else end) / tr
        logs.append(math.log(q))
        terms.append(math.log(q) ** 2)
        within += 1 if (tc is not None and 1 / band <= q <= band) else 0
    return float(np.mean(terms)), within, judged, np.array(logs)


def rich_gaps(ref, cand, min_t=MIN_T):
    """The end gap of the candidate minus that of GRI-Mech 3.0 over the rich
    states (K)."""
    return np.array([cand[k]["end_gap"] - r["end_gap"] for k, r in ref.items() if k[0] >= min_t and k[2] > 1.0])


def nelder_mead(f, x0, steps, evaluations, tol=1e-4):
    n = len(x0)
    pts = [np.array(x0, float)]
    for i in range(n):
        p = np.array(x0, float)
        p[i] += steps[i]
        pts.append(p)
    vals = [f(p) for p in pts]
    used = n + 1
    while used < evaluations:
        order = np.argsort(vals)
        pts = [pts[i] for i in order]
        vals = [vals[i] for i in order]
        if abs(vals[-1] - vals[0]) < tol * (abs(vals[0]) + 1e-12):
            break
        c = np.mean(pts[:-1], axis=0)
        xr = c + (c - pts[-1])
        fr = f(xr)
        used += 1
        if fr < vals[0]:
            xe = c + 2 * (c - pts[-1])
            fe = f(xe)
            used += 1
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = c + 0.5 * (pts[-1] - c) if fr >= vals[-1] else c + 0.5 * (xr - c)
            fc = f(xc)
            used += 1
            if fc < min(fr, vals[-1]):
                pts[-1], vals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    pts[i] = pts[0] + 0.5 * (pts[i] - pts[0])
                    vals[i] = f(pts[i])
                    used += 1
    i = int(np.argmin(vals))
    return pts[i], vals[i], used


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--foehn", default=str(TARGET / "release/foehn"))
    ap.add_argument("--evaluations", type=int, default=300)
    ap.add_argument("--shift", action="store_true",
                    help="add a water-gas shift pair and steam reforming, fitted with the rich states")
    ap.add_argument("--start", type=float, nargs="+",
                    help="ln (k_f [O2]^b [H2O]^c) at 1500 K, 3 %% O2, 15 %% H2O (cgs), T_a (1000 K), b, c"
                    " [, ln (k_s [H2O]), T_a,s (1000 K)]")
    ap.add_argument("--h2o-order", type=float,
                    help="hold the H2O order c of the CO oxidation at this value (not fitted)")
    ap.add_argument("--write", action="store_true", help="write the mechanism YAML")
    a = ap.parse_args()
    t0 = time.time()
    ref = reference_states(a.foehn)
    print(f"GRI-Mech 3.0: {sum(v['burnout'] is not None for v in ref.values())} of {len(ref)} states burn out "
          f"[{time.time() - t0:.0f} s]", flush=True)
    # the start: westbrook-dryer-oxy (Andersen et al. 2009), A 3.98e8, 10 kcal/mol, O2^0.25 H2O^0.5
    ta0 = 10000.0 / R_CAL
    x0 = a.start or [math.log(3.98e8) - ta0 / T_REF + 0.25 * LN_O2_REF + 0.5 * LN_H2O_REF,
                     ta0 / 1000.0, 0.25, 0.5]
    steps = [1.0, 4.0, 0.25, 0.25]
    if a.shift:
        if len(x0) == 4:
            # Jones & Lindstedt: 2.75e12 exp(-20 kcal/mol / RT)
            tas = 20000.0 / R_CAL
            x0 = list(x0) + [math.log(2.75e12) - tas / T_REF + LN_H2O_REF, tas / 1000.0]
        steps += [2.0, 4.0]
    x0 = list(x0)
    free = list(range(len(x0)))
    if a.h2o_order is not None:
        x0[3] = a.h2o_order
        free.remove(3)
    full = lambda y: [y[free.index(i)] if i in free else x0[i] for i in range(len(x0))]
    best = {"f": math.inf}

    def f(y):
        x = full(y)
        cand, end = candidate_states(a.foehn, x)
        s, w, j, _ = score(ref, cand, end, rich=a.shift)
        if s < best["f"]:
            best.update(f=s)
            extra = ""
            if a.shift:
                g = rich_gaps(ref, cand)
                extra = f"  rich end gaps {g.min():+.0f} .. {g.max():+.0f} K"
            print(f"  {s:.4f}  within {w}/{j}{extra}  x = {np.round(x, 4).tolist()}  [{time.time() - t0:.0f} s]",
                  flush=True)
        return s

    if a.evaluations > 0:
        y, fx, used = nelder_mead(f, [x0[i] for i in free], [steps[i] for i in free], a.evaluations)
        x = full(y)
    else:
        x, used = x0, 0
    p, dev = unpack(x)
    cand, end = candidate_states(a.foehn, x)
    s, w, j, logs = score(ref, cand, end)
    print(f"fit after {used} evaluations: rms ln ratio {math.sqrt(s):.3f}, within 1.5x {w}/{j}, "
          f"ratio {math.exp(logs.min()):.2f} .. {math.exp(logs.max()):.2f}")
    _, w2, j2, _ = score(ref, cand, end, max_phi=9.0)
    print(f"  all equivalence ratios (the band of chemistry.compare): within 1.5x {w2}/{j2}")
    g = rich_gaps(ref, cand)
    print(f"  rich states: end gap minus that of GRI-Mech 3.0 {g.min():+.0f} .. {g.max():+.0f} K, "
          f"{int(np.sum(np.abs(g) <= 20.0))} of {len(g)} within 20 K")
    print(f"  x = {np.round(x, 5).tolist()}")
    print(f"  CO + 0.5 O2 => CO2: A {p['af']:.4e}, Ea {p['ef']:.0f} cal/mol, O2^{p['b']:.3f} H2O^{p['c']:.3f}")
    print(f"  CO2 => CO + 0.5 O2: A {p['ar']:.4e}, n {p['nr']:.3f}, Ea {p['er']:.0f} cal/mol, "
          f"O2^{p['br']:.3f}; K_c within {100 * dev:.2f} %")
    if "a_s" in p:
        print(f"  CO + H2O => CO2 + H2: A {p['a_s']:.4e}, Ea {p['es']:.0f} cal/mol; "
              f"reverse A {p['asr']:.4e}, n {p['nsr']:.3f}, Ea {p['esr']:.0f}")
    if a.write:
        OUT.write_text(mechanism_yaml(x, j))
        print(f"wrote {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    sys.exit(main())
