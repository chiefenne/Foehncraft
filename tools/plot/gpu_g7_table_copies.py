"""Where a flamelet-table flame goes through the host (GPU plan G7): the cell
fields (one value per cell) copied between the device and the host per
outer iteration, grouped by the function that asks for them.

    pip install matplotlib
    foehn flow examples/cases/flow/jet_flame_hydrogen_table.toml --backend cpu --ranks 1 \
        --out target/g7-table --set solver.max_iterations=40
    python3 -m tools.plot.gpu_g7_table_copies OUT_DIR target/g7-table/flow.json

The copies are booked by source line in every run (GPU plan G0) and are the
same on every device, so a CPU run serves. Draws OUT_DIR/gpu_g7_table_copies.png:
the copies of the table itself (the lookup's downloads, the species sources
and the diffusivities it sets) in red, those of the species mixture that
every species case has (mixture properties, face composition, turbulent
diffusivities) in blue, the rest in grey. Prints the same numbers.
"""

import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
# the functions whose copies come from the table (table_flow.rs and the
# setters it calls)
TABLE = ("table_flow.rs", "set_reaction_with", "set_field_gamma")
MIXTURE = ("refresh_species", "species_face_molar", "species_face_flux", "species_turbulent_gamma",
           "formation_cells")


def function_of(path, line, cache={}):
    """The name of the function that holds `line` of the source file `path`."""
    if path not in cache:
        file = REPO / "crates" / path
        cache[path] = file.read_text().split("\n") if file.is_file() else []
    src = cache[path]
    for i in range(min(line, len(src)) - 1, -1, -1):
        m = re.match(r"\s*(pub(\([a-z]+\))? )?fn (\w+)", src[i])
        if m:
            return m.group(3)
    return f"line {line}"


def copies(flow):
    """{name: cell fields per iteration} of the last solve of a flow.json."""
    s = json.loads(Path(flow).read_text())["solves"][-1]
    cells = s["cells"]
    its = s["iterations"]
    out = {}
    for path, v in s["timings"]["host_transfers"].items():
        name_file = path.split("/")[-1]
        for line, r in v["lines"].items():
            name = name_file if name_file == "table_flow.rs" else function_of(path, int(line))
            out[name] = out.get(name, 0.0) + (r["bytes_down"] + r["bytes_up"]) / 8 / cells / its
    return out, cells, its


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out_dir, flow = Path(sys.argv[1]), sys.argv[2]
    data, cells, its = copies(flow)
    total = sum(data.values())
    rows = sorted(data.items(), key=lambda x: -x[1])[:12][::-1]
    table = sum(v for k, v in data.items() if k in TABLE)
    mixture = sum(v for k, v in data.items() if k in MIXTURE)
    print(f"{cells} cells, {its} iterations: {total:.1f} cell fields per iteration")
    print(f"table {table:.1f} ({100 * table / total:.0f} %), species mixture {mixture:.1f} "
          f"({100 * mixture / total:.0f} %)")
    for k, v in rows[::-1]:
        print(f"{v:8.1f}  {k}")
    color = ["#d62728" if k in TABLE else "#1f77b4" if k in MIXTURE else "#9a9a9a" for k, _ in rows]
    fig, ax = plt.subplots(figsize=(8, 3.84), dpi=100)
    ax.barh([k for k, _ in rows], [v for _, v in rows], color=color)
    ax.set_xlabel("cell fields copied per outer iteration")
    ax.set_title(f"Turbulent H2 jet flame with a flamelet table ({cells} cells): {total:.0f} fields/iteration",
                 fontsize=10)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color="#d62728", label=f"table lookup and its sources: {100 * table / total:.0f} %"),
                       Patch(color="#1f77b4", label=f"species mixture: {100 * mixture / total:.0f} %"),
                       Patch(color="#9a9a9a", label="other")], loc="lower right", fontsize=8)
    ax.tick_params(axis="y", labelsize=8)
    fig.tight_layout()
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / "gpu_g7_table_copies.png")
    print(out_dir / "gpu_g7_table_copies.png")


if __name__ == "__main__":
    main()
