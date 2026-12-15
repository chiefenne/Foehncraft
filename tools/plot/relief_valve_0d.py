"""An own 0D model of the relief valve blowdown (relief valve stage RV2,
the cold smoke test of RV3): a box of gas that expands isentropically, the
flow out through the curtain under the plate as an orifice, and the plate as
the body of the case (mass, linear spring with preload, seat and stop with
restitution).

    python3 tools/plot/relief_valve_0d.py [--json] [--cd CD] [--lift body_relief_plate.csv]

With --lift the plate follows the lift of a flow run (the body CSV of the
case) instead of its own equation of motion: the box pressure of the model
then tells how much gas the curtain of that lift lets out, the band the
check script holds the probe pressure of the run to.

Per metre of depth, the numbers of examples/cases/flow/relief_valve_cold_blowdown.toml:

- box: 1.6 m x 0.8 m plus the vent 0.4 m x 0.05 m, air (gamma = 1.4), 1.8 bar
  and 300 K at the start; outside 1 bar;
- the force of the gas on the plate: (p - p_out) times the 0.5 m between the
  seal lines (closed and open alike: open, the pressure under the plate falls
  from p over the vent to p_out at the edges of the seat lands);
- the flow: two curtains of height (gap + lift), gap 1 mm, with a discharge
  coefficient Cd (default 0.7), choked or subsonic; the opening of the vent
  (0.4 m) limits it.

This is a model for a sanity band, not a reference solution: the CFD of the
case sees the jets, the waves in the box and the pressure under the plate as
they are.
"""

import argparse
import json
import math

R = 8.314462618 / 0.0289647
CP = 1005.0
GAMMA = CP / (CP - R)
BOX_W, BOX_H = 1.6, 0.8


def mass_flow(p, t, p_out, area, cd):
    """Orifice mass flow (kg/s per metre) from the state p, t through area."""
    if area <= 0.0 or p <= p_out:
        return 0.0
    g = GAMMA
    crit = (2.0 / (g + 1.0)) ** (g / (g - 1.0))
    rho = p / (R * t)
    if p_out / p <= crit:
        return cd * area * p * math.sqrt(g / (R * t)) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
    r = p_out / p
    return cd * area * math.sqrt(2.0 * rho * p * g / (g - 1.0) * (r ** (2.0 / g) - r ** ((g + 1.0) / g)))


def lift_table(path):
    """(time, lift, sealed) rows of a body CSV of the flow solver."""
    import csv
    lines = [ln for ln in open(path, encoding="utf-8") if not ln.startswith("#")]
    return [(float(r["time"]), float(r["lift"]), r["sealed"] == "1") for r in csv.DictReader(lines)]


def given_lift(table, t):
    """Lift and seal of `table` at time t (linear between rows, from the seat at t = 0 to the first)."""
    if t <= table[0][0]:
        return table[0][1] * t / table[0][0], table[0][2]
    lo, hi = 0, len(table) - 1
    if t >= table[hi][0]:
        return table[hi][1], table[hi][2]
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if table[mid][0] <= t:
            lo = mid
        else:
            hi = mid
    (ta, la, sa), (tb, lb, _) = table[lo], table[hi]
    return la + (lb - la) * (t - ta) / (tb - ta), sa


def run(cd=0.7, end=0.08, dt=1e-6, table=None):
    volume = BOX_W * BOX_H + 0.4 * 0.05
    p0, t0, p_out = 1.8e5, 300.0, 101325.0
    m0 = p0 * volume / (R * t0)
    mass, lift, vel = m0, 0.0, 0.0
    k, preload, mass_plate, stop, e = 5.0e5, 2.5e4, 20.0, 0.04, 0.3
    width, gap, vent = 0.5, 0.001, 0.4
    seated = True
    t = 0.0
    events, rows = [], []
    lift_max = 0.0
    while t < end:
        p = p0 * (mass / m0) ** GAMMA
        temp = t0 * (p / p0) ** ((GAMMA - 1.0) / GAMMA)
        force = (p - p_out) * width - (preload + k * lift)
        if table is not None:
            lift, seated = given_lift(table, t)
            force, vel = 0.0, 0.0
        elif seated:
            if force > 0.0:
                seated = False
                events.append((t, "lift-off", lift))
            else:
                vel = 0.0
        if not seated and table is None:
            vel += dt * force / mass_plate
            lift += dt * vel
            if lift >= stop:
                lift, vel = stop, -e * vel
                events.append((t, "stop", lift))
            if lift <= 0.0:
                lift, vel = 0.0, -e * vel
                events.append((t, "seat", lift))
                if abs(vel) < 1e-3:
                    seated, vel = True, 0.0
                    events.append((t, "seated", lift))
        area = 0.0 if seated else min(vent, 2.0 * (gap + lift))
        mass -= dt * mass_flow(p, temp, p_out, area, cd)
        lift_max = max(lift_max, lift)
        t += dt
        if len(rows) == 0 or t - rows[-1][0] >= 1e-4:
            rows.append((t, p, lift))
    p = p0 * (mass / m0) ** GAMMA
    closed = [ev[0] for ev in events if ev[1] == "seated"]
    return {
        "cd": cd,
        "lift_off": events[0][0] if events else None,
        "lift_max": lift_max,
        "closed": closed[0] if closed else None,
        "p_end": p,
        "events": events[:20],
        "rows": rows,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--cd", type=float, default=0.7)
    ap.add_argument("--lift", help="body CSV of a flow run: the plate follows its lift")
    ap.add_argument("--end", type=float, default=0.08)
    a = ap.parse_args()
    table = lift_table(a.lift) if a.lift else None
    r = run(cd=a.cd, end=a.end, table=table)
    if a.json:
        print(json.dumps(r if table is not None else {k: v for k, v in r.items() if k != "rows"}))
        return
    print(f"lift-off {r['lift_off']:.4e} s, largest lift {r['lift_max']:.4f} m, "
          f"closed at {r['closed']}, box pressure at the end {r['p_end']:.1f} Pa")


if __name__ == "__main__":
    main()
