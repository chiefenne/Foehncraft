"""The chart of gallery 444 (GPU plan G9): the cell fields a run of the
porous matrix of its own temperature and of a turned periodic pair copies
between the device and the host per outer iteration, by source file.

    python3 -m tools.plot.gpu_niche_g9 OUT RUN_DIR [RUN_DIR ...]

Each RUN_DIR is the output folder of a run (`flow.json`; on the CPU the
copies are booked as on a GPU, GPU plan G0). A copy of one cell field is
8 bytes per cell; the bar of a run is (bytes down + bytes up) / (8 cells
outer iterations), split by the source file that asked for the copy. Writes
OUT/gpu_g9_host_copies.png.
"""

import json
import sys
from pathlib import Path

NAMES = {
    "porous_schumann": "Schumann bed (two T)",
    "porous_storage_charge": "honeycomb store (two T)",
    "porous_sugar_batch_bed": "moist sugar bed (two T)",
    "taylor_couette_sector": "Taylor-Couette sector (turned)",
    "rotating_drum_sector": "drum sector to the axis (turned)",
}
COLOURS = {"porous_energy.rs": "#d1495b", "porous.rs": "#f4a1a8", "simplec.rs": "#00798c",
           "scalar.rs": "#edae49", "other": "#8d99ae"}


def copies(folder):
    """(name, cells, {file: fields per outer iteration}) of a run folder."""
    d = json.loads((Path(folder) / "flow.json").read_text())
    s = d["solves"][-1]
    cells, its = s["cells"], s["iterations"]
    t = s.get("transient")
    if t:
        # a transient run: the outer iterations of all its steps
        its = t["steps"] * t["outer_mean"]
    its = max(its, 1)
    out = {}
    for path, row in s["timings"]["host_transfers"].items():
        name = path.rsplit("/", 1)[-1]
        key = name if name in COLOURS else "other"
        out[key] = out.get(key, 0.0) + (row["bytes_down"] + row["bytes_up"]) / (8.0 * cells * its)
    return d.get("name") or Path(folder).name, cells, out


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    rows = [copies(f) for f in sys.argv[2:]]
    fig, ax = plt.subplots(figsize=(8.0, 0.55 * len(rows) + 1.4), dpi=100)
    used = set()
    for i, (name, cells, parts) in enumerate(rows):
        left = 0.0
        for key in COLOURS:
            v = parts.get(key, 0.0)
            if v <= 0.0:
                continue
            ax.barh(i, v, left=left, color=COLOURS[key], label=key if key not in used else None)
            used.add(key)
            left += v
        ax.text(left * 1.01 + 0.2, i, f"{left:.1f}", va="center", fontsize=8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{NAMES.get(n, n)}, {c} cells" for n, c, _ in rows], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("cell fields copied between device and host per outer iteration")
    ax.set_title("GPU plan G9: what the hybrid paths copy (CPU dry run, booked as on a GPU)", fontsize=9)
    ax.legend(fontsize=7, loc="lower right", title="asked by", title_fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "gpu_g9_host_copies.png")
    print(out / "gpu_g9_host_copies.png")


if __name__ == "__main__":
    main()
