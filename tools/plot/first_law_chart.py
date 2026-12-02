"""The first-law summary of a run as waterfalls (gallery 387c): for the
domain and for each region of a conjugate case, the energy that comes in,
goes out, is added by sources and work, and is stored, read from
`solves[].balance.first_law_run` (a transient run, J) or `first_law` (a
steady run or the last step, W) of its result.json.

    pip install matplotlib
    python3 -m tools.plot.first_law_chart OUT_DIR RUN_DIR [NAME]

e.g.

    target/release/foehn flow examples/cases/flow/cht_heated_wall_transient.toml --out output/wall_transient
    python3 -m tools.plot.first_law_chart docs/figures/gallery output/wall_transient

The figure is NAME (default first_law.png). Each bar starts where the
previous one ended: + E_in, − E_out, + E_source, + E_work, − dE/dt; the
last bar is the balance, which is zero when the energy is conserved. The
work is drawn for the domain only (a region carries thermal energy). The
E_source bar is split into the heat release of reactions (`e_reaction`),
thermal radiation (`e_radiation`) and the other sources, where a part is
not zero.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

STEPS = [
    ("e_in", "E_in", "#2f6fd0", 1.0),
    ("e_out", "E_out", "#d0452f", -1.0),
    ("e_source", "E_source", "#e8962a", 1.0),
    ("e_work", "E_work", "#2e9a5a", 1.0),
    ("storage", "dE/dt", "#8a4fc8", -1.0),
]

# the parts of the E_source bar
SOURCE_PARTS = [
    ("e_reaction", "reaction heat release", "#c2185b"),
    ("e_radiation", "thermal radiation", "#f2c12e"),
    (None, "other sources", "#e8962a"),
]


def source_parts(s):
    """The parts of E_source (key, label, colour, value); one part when
    the summary has no reactions and no radiation."""
    known = sum(s.get(k, 0.0) for k, _, _ in SOURCE_PARTS if k)
    parts = []
    for key, label, colour in SOURCE_PARTS:
        v = s.get(key, 0.0) if key else s["e_source"] - known
        if v != 0.0:
            parts.append((key, label, colour, v))
    if len(parts) <= 1:
        return [(None, "E_source", "#e8962a", s["e_source"])]
    return parts


def summaries(run_dir):
    """The first-law summaries of the last solve of a run, and whether
    they are integrals over the run."""
    with open(os.path.join(run_dir, "result.json")) as f:
        r = json.load(f)
    b = r["solves"][-1].get("balance") or {}
    if b.get("first_law_run"):
        return b["first_law_run"], True
    if b.get("first_law"):
        return b["first_law"], False
    sys.exit(f"{run_dir}/result.json has no first-law summary (a case with the energy equation?)")


def fmt(v, unit):
    a = abs(v)
    for k, p in ((1e6, "M"), (1e3, "k")):
        if a >= k:
            return f"{v / k:.3g} {p}{unit}"
    return f"{v:.3g} {unit}"


def waterfall(ax, s):
    unit = s["unit"]
    big = max(s["e_in"], s["e_out"], abs(s["e_source"]), abs(s["e_work"]), abs(s["storage"]), 1e-300)
    k, prefix = next(((k, p) for k, p in ((1e6, "M"), (1e3, "k")) if big >= k), (1.0, ""))
    level = 0.0
    tops = []
    lows = [0.0]
    labels = []
    for key, label, colour, sign in STEPS:
        if key == "e_work" and s["energy"] == "thermal":
            continue
        v = sign * s[key] / k
        x = len(labels)
        if key == "e_source":
            parts = source_parts(s)
            seg = level
            for _, plabel, pcolour, pv in parts:
                ax.bar(
                    x,
                    pv / k,
                    bottom=seg,
                    color=pcolour,
                    width=0.7,
                    edgecolor="white",
                    label=plabel if len(parts) > 1 else None,
                )
                seg += pv / k
        else:
            ax.bar(x, v, bottom=level, color=colour, width=0.7, edgecolor="white")
        top = level + max(v, 0.0)
        tops.append(top)
        lows.append(level + min(v, 0.0))
        ax.text(x, top, fmt(s[key], unit), ha="center", va="bottom", fontsize=8.5)
        if x > 0:
            ax.plot([x - 1.35, x - 0.35], [level, level], color="#999", lw=0.8)
        level += v
        labels.append(label)
    x = len(labels)
    ax.plot([x - 1.35, x - 0.35], [level, level], color="#999", lw=0.8)
    ax.plot([x - 0.35, x + 0.35], [s["balance"] / k] * 2, color="#111", lw=3)
    hi = max(tops + [0.0])
    # the label clear of the balance line
    b = s["balance"] / k
    ax.text(
        x,
        b + 0.05 * hi if b > 0.15 * hi else 0.3 * hi,
        f"{fmt(s['balance'], unit)}\nrel. {s['relative']:.1e}",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    lo = min(lows + [level])
    span = (hi - lo) or 1.0
    ax.set_ylim(lo - 0.04 * span if lo < 0 else 0.0, hi + 0.12 * span)
    labels.append("Balance")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=9)
    ax.axhline(0.0, color="#444", lw=0.8)
    what = "total energy" if s["energy"] == "total" else s["energy"] + " energy"
    ax.set_title(f"{s['region']} ({what})", fontsize=11, pad=10)
    ax.set_ylabel(prefix + unit)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8, frameon=False, loc="lower left", title="E_source", title_fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out_dir, run_dir = sys.argv[1], sys.argv[2]
    name = sys.argv[3] if len(sys.argv) > 3 else "first_law.png"
    fs, run = summaries(run_dir)
    fig, axes = plt.subplots(1, len(fs), figsize=(max(4.2 * len(fs), 7.5), 4.4), squeeze=False)
    for ax, s in zip(axes[0], fs):
        waterfall(ax, s)
    fig.suptitle(
        "Energy balance, first law: Balance = E_in − E_out + E_source + E_work − dE/dt"
        + (" (over the run)" if run else ""),
        fontsize=12,
    )
    fig.tight_layout()
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, name)
    fig.savefig(path, dpi=110)
    print(path)


if __name__ == "__main__":
    main()
