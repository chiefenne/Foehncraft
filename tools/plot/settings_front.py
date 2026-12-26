"""The result of settings searches (D566, gallery 535): for every search one
panel with the cost of each candidate against its deviation from the
reference run, the Pareto front, the case as it is, the bar of "the same
answer" and the recommended settings, and below it the effect of every
single setting on the cost.

    python3 -m tools.plot.settings_front CHART SEARCHDIR [SEARCHDIR ...]

SEARCHDIR is the output directory of `foehn study settings` (its
settings.json). No dependencies beyond the standard library.
"""
import json
import math
import os
import sys

BLUE, ORANGE, GREEN, GREY, RED = "#2f6fd0", "#d0582f", "#2e9a5a", "#9a9a9a", "#b3261e"
PW, PH, ROW = 450, 340, 17  # panel width, height of the front, of a row of the effects


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def cost_of(o, c):
    key = {"wall-time": "seconds", "iterations": "iterations",
           "linear-iterations": "linear_iterations"}[o["objectives"][0]]
    return c.get(key)


def cost_name(o):
    return {"wall-time": "wall time (s)", "iterations": "outer iterations",
            "linear-iterations": "linear iterations"}[o["objectives"][0]]


def ticks(lo, hi):
    span = hi - lo
    step = 10 ** math.floor(math.log10(span / 5))
    for m in (1, 2, 5, 10):
        if span / (m * step) <= 6:
            step *= m
            break
    k = math.ceil(lo / step)
    out = []
    while k * step <= hi + 1e-9 * step:
        out.append(k * step)
        k += 1
    return out


def front_panel(o, x0, y0, title):
    out = []
    cands = [c for c in o["candidates"] if c["status"] == "ok" and c.get("deviation") is not None]
    floor = 0.01 * o["threshold"]
    pts = [(cost_of(o, c), max(c["deviation"], floor), c) for c in cands]
    xs = [p[0] for p in pts]
    lo, hi = min(xs), max(xs)
    pad = 0.06 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    ys = [math.log10(p[1]) for p in pts] + [math.log10(o["threshold"])]
    ylo, yhi = math.floor(min(ys)), math.ceil(max(ys) + 0.05)
    if yhi <= ylo:
        yhi = ylo + 1
    l, t, w, h = x0 + 70, y0 + 68, PW - 94, PH - 122
    fx = lambda v: l + (v - lo) / (hi - lo) * w
    fy = lambda v: t + (yhi - math.log10(v)) / (yhi - ylo) * h
    out.append(f'<text x="{x0 + PW / 2:.0f}" y="{y0 + 19}" text-anchor="middle" font-size="16.5">{esc(title)}</text>')
    # the band of "the same answer"
    yb = fy(o["threshold"])
    out.append(f'<rect x="{l}" y="{yb:.1f}" width="{w}" height="{t + h - yb:.1f}" fill="#e9f4ec"/>')
    out.append(f'<rect x="{l}" y="{t}" width="{w}" height="{h}" fill="none" stroke="#444"/>')
    for k in range(ylo, yhi + 1):
        y = fy(10.0 ** k)
        out.append(f'<line x1="{l}" x2="{l + w}" y1="{y:.1f}" y2="{y:.1f}" stroke="#e6e6e6"/>')
        low = k == ylo and any(c["deviation"] < floor for c in cands)
        out.append(f'<text x="{l - 6}" y="{y + 4:.1f}" text-anchor="end">{"≤ " if low else ""}1e{k}</text>')
    for v in ticks(lo, hi):
        x = fx(v)
        out.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{t}" y2="{t + h}" stroke="#e6e6e6"/>')
        out.append(f'<text x="{x:.1f}" y="{t + h + 17}" text-anchor="middle">{v:g}</text>')
    out.append(f'<line x1="{l}" x2="{l + w}" y1="{yb:.1f}" y2="{yb:.1f}" stroke="{GREEN}" stroke-dasharray="5 3"/>')
    out.append(f'<text x="{l + w - 4}" y="{yb + 15:.1f}" text-anchor="end" fill="{GREEN}">same answer below</text>')
    out.append(f'<text x="{l + w / 2:.0f}" y="{t + h + 37}" text-anchor="middle">{cost_name(o)}</text>')
    out.append(f'<text x="{x0 + 14}" y="{t + h / 2:.0f}" text-anchor="middle" transform="rotate(-90 {x0 + 14} {t + h / 2:.0f})">deviation from the reference</text>')
    # the front as a staircase, cheapest first
    front = sorted((p for p in pts if p[2]["id"] in o["front"]), key=lambda p: p[0])
    stair, best = [], None
    for x, y, _ in front:
        if best is None or y < best:
            if best is not None:
                stair.append((x, best))
            stair.append((x, y))
            best = y
    if len(stair) > 1:
        d = " ".join(f"{fx(x):.1f},{fy(y):.1f}" for x, y in stair)
        out.append(f'<polyline points="{d}" fill="none" stroke="{BLUE}" stroke-width="1.6"/>')
    rec = (o.get("recommended") or {}).get("candidate")
    for x, y, c in pts:
        on = c["id"] in o["front"]
        out.append(f'<circle cx="{fx(x):.1f}" cy="{fy(y):.1f}" r="{4 if on else 3}" '
                   f'fill="{BLUE if on else "none"}" stroke="{BLUE if on else GREY}" stroke-width="1.3"/>')
    for x, y, c in pts:
        if c["id"] == 0:
            out.append(f'<rect x="{fx(x) - 5:.1f}" y="{fy(y) - 5:.1f}" width="10" height="10" fill="{ORANGE}" stroke="#fff"/>')
        elif c["id"] == rec:
            cx, cy = fx(x), fy(y)
            out.append(f'<polygon points="{cx:.1f},{cy - 7:.1f} {cx + 6.5:.1f},{cy + 5:.1f} {cx - 6.5:.1f},{cy + 5:.1f}" fill="{GREEN}" stroke="#fff"/>')
    # what did not run to the end
    lost = [c for c in o["candidates"] if c["status"] != "ok"]
    note = f'{len(o["candidates"])} candidates'
    if lost:
        kinds = {}
        for c in lost:
            kinds[c["status"]] = kinds.get(c["status"], 0) + 1
        note += " (" + ", ".join(f"{n} {k}" for k, n in sorted(kinds.items())) + ")"
    out.append(f'<text x="{x0 + PW / 2:.0f}" y="{y0 + 38}" text-anchor="middle" fill="#555">{esc(note)}</text>')
    r = o.get("recommended")
    tr = o.get("transfer")
    line = "the settings of the case stay"
    if r:
        line = f'recommended: {100 * r["gain"]:.0f} % less'
        if tr and tr.get("holds") and tr.get("gain") is not None:
            line += f', {100 * tr["gain"]:.0f} % on the finer mesh'
        elif tr:
            line += ", not confirmed on the finer mesh"
    out.append(f'<text x="{x0 + PW / 2:.0f}" y="{y0 + 55}" text-anchor="middle" fill="#555">{esc(line)}</text>')
    return out


def effects_panel(o, x0, y0):
    out = []
    rows = [e for e in o["effects"]]
    l, w = x0 + 252, PW - 286
    out.append(f'<text x="{x0 + PW / 2:.0f}" y="{y0 + 16}" text-anchor="middle" font-size="14">one setting changed alone: change of the cost</text>')
    vals = [abs(e["cost_change"]) for e in rows if e.get("cost_change") is not None]
    big = max(vals + [0.1])
    row = ROW
    mid = l + w / 2
    out.append(f'<line x1="{mid:.1f}" x2="{mid:.1f}" y1="{y0 + 26}" y2="{y0 + 28 + row * len(rows):.1f}" stroke="#444"/>')
    for i, e in enumerate(rows):
        y = y0 + 28 + row * i
        key = e["key"].replace("solver.", "")
        out.append(f'<text x="{l - 8}" y="{y + row - 4:.1f}" text-anchor="end" font-size="12">{esc(key)} = {esc(e["value"])}</text>')
        c = e.get("cost_change")
        if c is None:
            out.append(f'<text x="{mid + 4:.1f}" y="{y + row - 4:.1f}" font-size="12" fill="{RED}">{esc(e["status"])}</text>')
            continue
        bw = abs(c) / big * (w / 2 - 40)
        same = e.get("deviation") is not None and e["deviation"] <= o["threshold"]
        colour = (GREEN if c < 0 else ORANGE) if same else GREY
        bx = mid - bw if c < 0 else mid
        out.append(f'<rect x="{bx:.1f}" y="{y + 2:.1f}" width="{max(bw, 0.5):.1f}" height="{row - 4:.1f}" fill="{colour}"/>')
        tx = mid - bw - 3 if c < 0 else mid + bw + 3
        out.append(f'<text x="{tx:.1f}" y="{y + row - 4:.1f}" text-anchor="{"end" if c < 0 else "start"}" font-size="12">{100 * c:+.0f} %</text>')
    return out


def main(argv):
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    dst, dirs = argv[0], argv[1:]
    searches = []
    for d in dirs:
        title = None
        if "=" in d:
            title, d = d.split("=", 1)
        with open(os.path.join(d, "settings.json")) as f:
            o = json.load(f)
        searches.append((title or os.path.basename(o["case"]), o))
    n = len(searches)
    legend = [
        ("square", ORANGE, "the case as it is"),
        ("dot", BLUE, "on the Pareto front"),
        ("ring", GREY, "other candidates"),
        ("triangle", GREEN, "recommended"),
        ("square", GREEN, "one setting: cheaper, same answer"),
        ("square", GREY, "one setting: answer changed"),
    ]
    W = PW * n + 10
    # the legend in as many lines as the width needs
    lines, x = [[]], 20
    for item in legend:
        wide = 32 + 7.4 * len(item[2])
        if x + wide > W - 10 and lines[-1]:
            lines.append([])
            x = 20
        lines[-1].append((x, item))
        x += wide
    EH = 42 + ROW * max(len(s["effects"]) for _, s in searches)
    H = PH + EH + 12 + 18 * len(lines)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
         f'font-family="sans-serif" font-size="13">', '<rect width="100%" height="100%" fill="white"/>']
    for i, (title, s) in enumerate(searches):
        o += front_panel(s, 5 + PW * i, 4, title)
        o += effects_panel(s, 5 + PW * i, PH + 4)
    for k, line in enumerate(lines):
        y = PH + EH + 22 + 18 * k
        for x, (mark, colour, text) in line:
            if mark == "square":
                o.append(f'<rect x="{x}" y="{y - 9}" width="10" height="10" fill="{colour}"/>')
            elif mark == "dot":
                o.append(f'<circle cx="{x + 5}" cy="{y - 4}" r="4" fill="{colour}"/>')
            elif mark == "ring":
                o.append(f'<circle cx="{x + 5}" cy="{y - 4}" r="3" fill="none" stroke="{colour}" stroke-width="1.3"/>')
            else:
                o.append(f'<polygon points="{x + 5},{y - 11} {x + 11.5},{y + 1} {x - 1.5},{y + 1}" fill="{colour}"/>')
            o.append(f'<text x="{x + 16}" y="{y}">{text}</text>')
    o.append("</svg>")
    with open(dst, "w") as f:
        f.write("\n".join(o) + "\n")
    print(f"wrote {dst}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
