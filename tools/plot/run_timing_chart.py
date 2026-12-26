"""Where the time of runs goes: the seconds per phase of every iteration as
stacked bars, one panel per run on the same scale, from `timing.csv`.

    python3 -m tools.plot.run_timing_chart OUT.svg DIR=TITLE [DIR=TITLE ...]
"""

import csv
import sys
from pathlib import Path

PHASES = [
    ("multigrid_setup", "multigrid setup", "#d0582f"),
    ("pressure_solve", "pressure solver", "#2f6fd0"),
    ("turbulence", "turbulence model", "#2e9a5a"),
    ("momentum_solve", "momentum solver", "#8a4fc8"),
    ("momentum_assembly", "momentum assembly", "#d9a521"),
    ("pressure_assembly", "pressure assembly", "#1e9fb0"),
    ("gradients", "gradients", "#c2608f"),
    ("scalars", "scalars and energy", "#7a8f3a"),
    ("spray", "sprays", "#5b6b8c"),
    ("other", "everything else", "#9a9a9a"),
]


def read(d):
    with open(Path(d) / "timing.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    if not rows:
        sys.exit(f"{d}: no rows in timing.csv")
    return rows


def main(argv):
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    runs = [(read(a.split("=", 1)[0]), a.split("=", 1)[1]) for a in argv[1:]]
    top = max(float(r["wall"]) for rows, _ in runs for r in rows)
    unit = next(s for s in (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200) if top / s <= 7)
    top = unit * -(-top // unit)
    w, h, gap, x0, y0 = 250, 250, 26, 58, 62
    width, height = x0 + len(runs) * (w + gap) + 150, y0 + h + 52
    used = [p for p in PHASES if sum(float(r[p[0]]) for rows, _ in runs for r in rows) > 0]
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
         'font-family="sans-serif" font-size="12">', '<rect width="100%" height="100%" fill="white"/>']
    y = lambda v: y0 + h - v / top * h
    for k, (rows, title) in enumerate(runs):
        x = x0 + k * (w + gap)
        total = sum(float(r["wall"]) for r in rows)
        o.append(f'<text x="{x}" y="{y0 - 32}" font-size="14" font-weight="bold">{title}</text>')
        o.append(f'<text x="{x}" y="{y0 - 14}" fill="#555">{len(rows)} iterations in {total:.0f} s</text>')
        for n in range(round(top / unit) + 1):
            v = n * unit
            o.append(f'<line x1="{x}" x2="{x + w}" y1="{y(v):.1f}" y2="{y(v):.1f}" stroke="#ddd"/>')
            if k == 0:
                o.append(f'<text x="{x - 8}" y="{y(v) + 4:.1f}" text-anchor="end">{v:g}</text>')
        bar = w / len(rows)
        for i, r in enumerate(rows):
            v = 0.0
            for name, _, colour in used:
                s = float(r[name])
                o.append(f'<rect x="{x + i * bar + 0.08 * bar:.2f}" y="{y(v + s):.2f}" width="{0.84 * bar:.2f}" '
                         f'height="{s / top * h:.2f}" fill="{colour}"/>')
                v += s
            if i == 0 or (i + 1) % 10 == 0:
                o.append(f'<text x="{x + (i + 0.5) * bar:.1f}" y="{y0 + h + 16}" text-anchor="middle">{r["iteration"]}</text>')
        o.append(f'<text x="{x + w / 2}" y="{y0 + h + 36}" text-anchor="middle">iteration</text>')
    o.append(f'<text transform="translate(16 {y0 + h / 2}) rotate(-90)" text-anchor="middle">seconds</text>')
    x = x0 + len(runs) * (w + gap)
    for i, (_, label, colour) in enumerate(reversed(used)):
        o.append(f'<rect x="{x}" y="{y0 + 22 * i}" width="13" height="13" fill="{colour}"/>'
                 f'<text x="{x + 20}" y="{y0 + 22 * i + 11}">{label}</text>')
    o.append("</svg>")
    Path(argv[0]).write_text("\n".join(o) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
