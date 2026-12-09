"""AS9b item D: the shock cells of the plume along the axis from the line
files of a run (line_axis.csv every 250 outer iterations), and how far they
moved over the last 1000 iterations (owner card D: steady when no cell
moves by more than 1 %).

usage: python3 shock_cells.py MONITOR_DIR > axis_monitor.md
MONITOR_DIR holds axis_<iteration>.csv (format foehncraft-line)."""
import csv, glob, os, re, sys


def read(path):
    rows = [l for l in open(path) if not l.startswith("#")]
    r = list(csv.DictReader(rows))
    need = ("x", "u", "v", "w", "temperature")
    missing = [c for c in need if c not in r[0]]
    if missing:
        raise SystemExit(f"{path}: no column {', '.join(missing)}; it has {', '.join(r[0])}")
    # the Mach number of dry air (gamma 1.4, R 287.05): the positions of
    # the maxima do not depend on the exact gamma
    pts = []
    for x in r:
        try:
            u, v, w, t = (float(x[c]) for c in ("u", "v", "w", "temperature"))
        except ValueError:
            continue
        if t > 0:
            pts.append((float(x["x"]), (u * u + v * v + w * w) ** 0.5 / (1.4 * 287.05 * t) ** 0.5))
    return sorted(pts)


def cells(pts, x0=0.0, x1=1.6, prominence=0.05):
    """x of the local Mach maxima (the expansions before each shock) in the
    plume, with a drop of at least `prominence` on both sides."""
    out = []
    for i in range(1, len(pts) - 1):
        x, m = pts[i]
        if not (x0 < x < x1) or not (m >= pts[i - 1][1] and m > pts[i + 1][1]):
            continue
        left = min(p[1] for p in pts[max(0, i - 40):i])
        right = min(p[1] for p in pts[i + 1:i + 41])
        if m - left >= prominence and m - right >= prominence:
            out.append((x, m))
    return out


d = sys.argv[1]
snaps = sorted(
    (int(re.search(r"axis_(\d+)\.csv", f).group(1)), f)
    for f in glob.glob(os.path.join(d, "axis_*.csv"))
)
if not snaps:
    raise SystemExit("no axis_<iteration>.csv")
table = [(it, cells(read(f))) for it, f in snaps]
print("| iteration | shock cells (x of the Mach maxima, m) | largest Mach |")
print("|---|---|---|")
for it, c in table:
    print(f"| {it} | {', '.join(f'{x:.4f}' for x, _ in c)} | {max((m for _, m in c), default=0):.3f} |")
last_it, last = table[-1]
ref = [t for t in table if t[0] <= last_it - 1000]
if ref:
    ref_it, before = ref[-1]
    n = min(len(last), len(before))
    moves = [abs(a[0] - b[0]) / a[0] for a, b in zip(last[:n], before[:n])]
    worst = max(moves, default=float("nan"))
    print()
    print(
        f"From iteration {ref_it} to {last_it}: {len(before)} and {len(last)} shock cells, the first "
        f"{n} moved by at most {100 * worst:.2f} % of their distance from the exit "
        f"({'steady by the card, under 1 %' if worst < 0.01 and len(before) == len(last) else 'NOT steady by the card'})."
    )
