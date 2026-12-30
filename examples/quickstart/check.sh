#!/usr/bin/env bash
# Runs the whole quick start (docs/quickstart.md) without a window and says
# for every step whether it worked. About 15 minutes on 4 cores.
# The refined meshes need python3 with numpy, scipy and h5py.
#
#   examples/quickstart/check.sh [WORK]
#
# WORK (default: a new folder in the temporary folder) gets the meshes, the
# results and one log per step. KOFL, FOEHN and MURMEL name the programs when
# they are not on the PATH, for example KOFL=~/KoflCraft/target/release/kofl.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
work="${1:-$(mktemp -d)}"
KOFL="${KOFL:-kofl}"; FOEHN="${FOEHN:-foehn}"; MURMEL="${MURMEL:-murmel}"
mkdir -p "$work"
for f in t_junction.stl patches_ready.json mesh_coarse.json mesh_fine.json mesh_block.json t_junction.toml name_patches.json look.json refine.py; do
  cp "$here/$f" "$work/" || exit 1
done
cd "$work" || exit 1
steps=0; failed=0
step() {  # step NAME LOG COMMAND...: the command's last output line is its count
  local name="$1" log="$2" t0=$SECONDS verdict=PASS; shift 2
  steps=$((steps + 1))
  "$@" > "$log" 2>&1 || { verdict=FAIL; failed=$((failed + 1)); }
  printf '%s  %-42s %s  [%d s]\n' "$verdict" "$name" "$(tail -n 1 "$log" | cut -c1-90)" $((SECONDS - t0))
}
fresh() { [ ! -e "$1" ] || { echo "$work/$1 is already there: choose an empty folder"; return 1; }; }
name_patches() { fresh t_junction.vtkhdf && "$MURMEL" run --script name_patches.json && [ -s t_junction.vtkhdf ] && echo "5 patches"; }
mesh() { fresh "mesh_$1" && "$KOFL" mesh t_junction.vtkhdf "mesh_$1" --settings "mesh_$1.json" && cells "mesh_$1"; }
cells() {
  local n; n=$(grep -o '"cells": *[0-9]*' "$1/mesh-evidence.json" | head -1 | grep -o '[0-9]*$')
  grep -q '"inverted_faces": 0' "$1/mesh-evidence.json" && echo "$n cells, 0 inverted faces"
}
run() {
  local name="$1"; shift
  fresh "run_$name" && "$FOEHN" flow t_junction.toml --set "mesh.file=\"mesh_$name/foehncraft.vtkhdf\"" "$@" --out "run_$name" || return 1
  # the outlet temperature must be that of the heat balance, 306.51 K, and the
  # pressure drop about 300 Pa: a mesh in the wrong unit keeps the temperature
  tail -n 1 "run_$name/monitors.csv" | awk -F, '{ d = $2 - 306.51; if (d < 0) d = -d
    p = $3 - 101325
    printf "%d iterations, outlet %.2f K, pressure drop %.0f Pa\n", $1, $2, p; exit !(d < 0.05 && p > 250 && p < 350) }'
}
plan() {
  fresh plan_block && "$KOFL" mesh t_junction.vtkhdf plan_block --mesher block --plan --settings mesh_block.json || return 1
  grep -q '"complete": true' plan_block/proposal.json && echo "$(grep -c '"cells": \[' plan_block/blocks.json) blocks, the whole part"
}
blocks() { fresh mesh_block && "$KOFL" mesh plan_block/blocks.json mesh_block --confirm && cells mesh_block; }
refine() { fresh "mesh_$1" && python3 refine.py run_coarse mesh_coarse.json "mesh_$1.json" --by "$2" && mesh "$1"; }
run_split() {  # the block mesh again, its cells split where run_block asks for it
  fresh run_hex && "$FOEHN" flow t_junction.toml --set 'mesh.file="mesh_block/foehncraft.vtkhdf"' $coupled --set "$refine_hex" --out run_hex || return 1
  tail -n 1 run_hex/monitors.csv | awk -F, '{ d = $2 - 306.51; if (d < 0) d = -d
    p = $3 - 101325
    printf "%d iterations, outlet %.2f K, pressure drop %.0f Pa\n", $1, $2, p; exit !(d < 0.05 && p > 250 && p < 350) }'
}
look() { "$MURMEL" run --script look.json && [ -s temperature.png ] && [ -s streamlines.png ] && echo "temperature.png, streamlines.png"; }

step "name the patches (MurmelCraft)" name.log name_patches
step "coarse mesh (KoflCraft)" mesh_coarse.log mesh coarse
step "coarse run (Foehncraft)" run_coarse.log run coarse
step "pictures (MurmelCraft)" look.log look
step "finer mesh (KoflCraft)" mesh_fine.log mesh fine
step "finer run (Foehncraft)" run_fine.log run fine
coupled="--set solver.algorithm=coupled"
step "propose blocks (KoflCraft)" plan_block.log plan
step "block mesh (KoflCraft)" mesh_block.log blocks
step "run on blocks (Foehncraft)" run_block.log run block $coupled
step "refine by pressure gradient (KoflCraft)" mesh_p.log refine p pressure-gradient
step "its run (Foehncraft)" run_p.log run p $coupled
step "refine by turbulence intensity (KoflCraft)" mesh_ti.log refine ti turbulence-intensity
step "its run (Foehncraft)" run_ti.log run ti $coupled
refine_hex='mesh.refine={result="run_block/fields.vtkhdf", by=["grad(pressure)", "k"], share=0.06, levels=2, keep_height=["walls"], keep={inlet_cold=0.025, inlet_hot=0.025, outlet=0.025}}'
step "split the hexahedra by both, run (Foehncraft)" run_hex.log run_split
echo "logs and results: $work"
if [ "$failed" -eq 0 ]; then echo "ALL $steps STEPS PASSED"; else echo "$failed OF $steps STEPS FAILED"; exit 1; fi
