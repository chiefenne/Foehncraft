"""One command for the GPU parity and profile sweep (GPU plan G0): every model
that has device kernels but no GPU run, and every model that goes through the
host inside a GPU run, CPU against GPU, with the host transfers of each run.

    python3 tools/check/gpu_sweep.py              # a machine with an NVIDIA GPU
    python3 tools/check/gpu_sweep.py --cpu-only   # any machine: a dry run, the
                                                  # "GPU" runs use the CPU too
    python3 tools/check/gpu_sweep.py --no-sizes   # without the large meshes
    python3 tools/check/gpu_sweep.py --first-runs # only the models of FIRST, which no GPU
                                                  # had run before 2.4.3 (no large meshes)

On a machine with several GPUs select one by its UUID (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; the first step names the GPU it uses.

It builds the kernels (R10 check) and foehn with the `cuda` feature, then
runs each case of PARITY twice on one rank, on the CPU and on the GPU,
shortened to a few hundred iterations or a few dozen steps, and judges:

- the run ended (exit 0, or 2 where a case check of the shortened run fails);
- CPU = GPU to rounding: the largest difference of a cell field of the last
  field file relative to the range of the field, against the limit of the
  case (the CPU sums exactly and a GPU keeps its block sums; cases whose
  shock-flux switch flips print the number only, see LIMIT_PRINTED);
- for the sensitive cases of SENSITIVE (unconverged or chaotic within the
  shortened run) the CPU runs a third time with one input one bit larger:
  CPU = GPU passes while the GPU difference stays within NOISE_FACTOR times
  that CPU difference (the noise floor of the case), or below the limit.

Each GPU line also gives the profile of the run from `flow.json`: ns per
cell and iteration (or step) on the CPU and the GPU, the speed-up, and the
host transfers (`timings.host_transfers`: copies between the device and the
host by the source file that asked for them; the same counts on both
devices, the seconds of the device that ran) with their share of the GPU
run and the file that moves the most bytes.

`--first-runs` runs the cases of FIRST instead of PARITY and SIZES: the models
whose kernels were built and checked on the CPU only, a few cases whose
kernels take many square roots, and the motion bundle of the engine through
`foehn motion replay --check-host`. Nobody knows their noise floor on a GPU, so
the CPU runs each of them a third time with one input one bit larger, as for
the cases of SENSITIVE, and each field is judged against its own noise.

SIZES (skipped with --no-sizes) runs models on meshes of 10^5 to 10^6
cells, where the GPU is full, for the speed-up of each path.

The table of all runs goes to target/gpu-sweep/sweep_table.md and
target/gpu-sweep/sweep_summary.json (for the gallery chart,
`python3 -m tools.plot.gpu_sweep`). `--only WORDS` runs the builds and then
only the steps whose name contains one of the words (comma separated).
`--profile NAME` builds with another cargo profile (default `ci`).
For the sprays (G8) each GPU line and a second table give the share of
the run spent in the parcel passes and the share of the parcel tracks that
ran as a kernel entry of the flow device (the others run on the host).
`--binary PATH` runs a foehn built elsewhere instead of building one, for
example one of the commit before a change: with --cpu-only its copies are
the "before" of `python3 -m tools.plot.gpu_sweep ... --before`. One line
per step: PASS or FAIL with the numbers; the output of each step is kept in
target/gpu-sweep/NN-step.log. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.check.gpu_same import differences, fields, largest  # noqa: E402
from tools.check.gpu_selected import QUERY, selected  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "gpu-sweep"
CASES = REPO / "examples" / "cases" / "flow"

# largest CPU-GPU difference of a field relative to its range: steady runs of a few hundred
# iterations and transient runs of a few dozen steps stay far below it; a run above it is a
# fault of a device path (or a sensitive flow, which the line then names)
LIMIT = 1e-6
# transient multiphase, scale-resolving and reacting runs: rounding grows with the steps
LIMIT_TRANSIENT = 1e-4
# the all-speed shock flux switches per cell: where it flips, CPU and GPU differ as much as two
# CPU runs with inputs one bit apart (stage AS5); the number is printed, not gated
LIMIT_PRINTED = None

# cases where the shortened run is unconverged or chaotic, so two CPU runs with one input one
# bit apart differ by about as much as CPU and GPU (owner RTX 2080 sweep, 12-20: all ten
# CPU-GPU differences between 0.2 and 2.5 times that noise floor): the input that is bumped.
# The five two-fluid cases left the list with 492: their noise came from the sign of the flux
# through closed planes, and is below 1e-11 now
SENSITIVE = {
    "channel_sst": "fluid.viscosity",
    "channel_heated_periodic": "fluid.viscosity",
    "steam_heated_duct": "energy.initial",
    "swirling_outflow_wedge": "fluid.viscosity",
    "fog_humid_plume": "time.time_step",
    # (owner RTX 2080 sweep, 12-22: CPU-GPU 1.3e-2 and 1.0e-2, the same before and after G8;
    # two CPU runs one bit apart differ by 2e-2 and 1.2e-2)
    "spray_evaporation": "time.time_step",
    "spray_chamber_ecn": "fluid.viscosity",
}
# a GPU difference up to this many times the noise floor is rounding; a device fault is larger
NOISE_FACTOR = 5.0


def steps(n):
    return ["--set", f"time.steps={n}"]


def until(t):
    return ["--set", f"time.end_time={t}", "--set", "output.fields_times=[]"]


def iterations(n):
    return ["--set", f"solver.max_iterations={n}"]


# (model of the audit table, case, extra arguments, limit)
PARITY = (
    ("core: steady SIMPLEC", "cavity_re100", (), LIMIT),
    ("core: transient PISO", "cylinder_re100_short", until(0.025), LIMIT),
    ("RANS: k-omega SST", "channel_sst", iterations(500), LIMIT),
    ("LES: sigma model, KEP", "les_taylor_green_re1600", until(1.0), LIMIT_TRANSIENT),
    ("LES: dynamic procedure", "les_taylor_green_dynamic", until(1.0), LIMIT_TRANSIENT),
    ("LES: RK3 scheme", "les_taylor_green_rk3", until(1.0), LIMIT_TRANSIENT),
    ("LES: IDDES hybrid", "les_channel_iddes_re1000", until(1.0), LIMIT_TRANSIENT),
    ("LES: synthetic inflow", "les_synthetic_inflow_box", until(0.4), LIMIT_TRANSIENT),
    ("LES: wall model", "les_channel_wmles_re1000", until(1.0), LIMIT_TRANSIENT),
    # (G6: the LES add-ons on the device; `case@variant` is a case with other settings)
    ("LES: wall model, filter + TSSC", "les_channel_wmles_re1000@tssc",
     until(1.0) + ["--set", "les.wall_model.time_filter=0.5", "--set", "les.wall_model.tssc=true",
                   "--set", "les.wall_model.tssc_average=0.25"], LIMIT_TRANSIENT),
    ("LES: wall model, heated", "les_channel_wmles_heated_re1000", until(1.0), LIMIT_TRANSIENT),
    ("LES: DDES, shear-layer length", "les_channel_iddes_re1000@ddes-sla",
     until(1.0) + ["--set", 'turbulence.hybrid.model="ddes"', "--set", 'turbulence.hybrid.length="sla"'],
     LIMIT_TRANSIENT),
    ("LES: shielded sigma blend", "les_channel_iddes_re1000@shielded-sigma",
     until(1.0) + ["--set", 'turbulence.hybrid.model="shielded-sigma"',
                   "--set", 'turbulence.hybrid.length="sla"'], LIMIT_TRANSIENT),
    ("LES: synthetic eddy method", "les_synthetic_inflow_box@sem", until(0.4), LIMIT_TRANSIENT),
    ("energy: natural convection", "natural_convection_cavity_ra1e5", iterations(500), LIMIT),
    ("energy: CHT", "cht_heated_wall", iterations(500), LIMIT),
    ("energy: periodic heat transfer", "channel_heated_periodic", iterations(500), LIMIT),
    ("energy: water IF97", "steam_heated_duct", iterations(500), LIMIT),
    ("porous: one temperature", "porous_darcy_block", iterations(500), LIMIT),
    ("heat pipe: slab", "heat_pipe_flat_slab", iterations(300), LIMIT),
    ("radiation: coupled CHT", "cht_concentric_pipes_radiation_periodic", iterations(200), LIMIT),
    ("rotating: MRF", "taylor_couette_mrf", iterations(500), LIMIT),
    ("rotating: sliding mesh", "taylor_couette_sliding", steps(20), LIMIT_TRANSIENT),
    ("rotating: swirl in a wedge", "swirling_outflow_wedge", iterations(500), LIMIT),
    ("immersed: Brinkman cylinder", "immersed_cylinder_re20", iterations(500), LIMIT),
    ("all-speed: wedge Mach 2", "wedge_mach2", iterations(500), LIMIT_PRINTED),
    ("all-speed: nozzle shock", "nozzle_shock", iterations(500), LIMIT_PRINTED),
    # (G1b: the all-speed terms of the pressure correction on the device)
    ("all-speed: Sod shock tube", "shock_tube_sod", steps(40), LIMIT_PRINTED),
    ("all-speed: hydrogen-air shock tube", "hydrogen_shock_tube", steps(40), LIMIT_PRINTED),
    ("all-speed: sound burst in a box", "sound_burst_box", steps(20), LIMIT_TRANSIENT),
    ("all-speed: Sajben diffuser, SST", "sajben_diffuser", iterations(300), LIMIT_PRINTED),
    ("species: coaxial jet", "species_coaxial_jet", iterations(500), LIMIT),
    ("chemistry: laminar flame (JL4)", "flame_methane_air_jl4", steps(40), LIMIT_TRANSIENT),
    ("VOF: dam break", "vof_dam_break", steps(80), LIMIT_TRANSIENT),
    ("VOF: periodic, Rayleigh-Taylor", "vof_rayleigh_taylor", steps(20), LIMIT_TRANSIENT),
    ("VOF: contact angle, drop on a wall", "vof_drop_spread", steps(40), LIMIT_TRANSIENT),
    ("VOF: k-omega SST, hydraulic jump", "vof_hydraulic_jump", steps(40), LIMIT_TRANSIENT),
    ("VOF: moving mesh, wave maker", "vof_wave_maker", steps(15), LIMIT_TRANSIENT),
    ("VOF: cut body, cylinder", "vof_cylinder_impact", until(0.006), LIMIT_TRANSIENT),
    ("VOF: scalar, dye", "vof_dye", until(0.008), LIMIT_TRANSIENT),
    ("VOF: sliding mesh, two layers", "taylor_couette_imprint@two-fluids", steps(20), LIMIT_TRANSIENT),
    ("VOF: LES, k equation and interface terms", "les_vof_dam_break_obstacle", steps(10), LIMIT_TRANSIENT),
    ("VOF: phase change, film boiling", "vof_film_boiling", steps(15), LIMIT_TRANSIENT),
    ("two-fluid: bubble column", "two_fluid_column", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: bubbly pipe", "bubbly_pipe_air_steam", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: flashing", "two_fluid_flashing_box", steps(40), LIMIT_TRANSIENT),
    ("cavitation: venturi", "two_fluid_cavitation_venturi", steps(40), LIMIT_TRANSIENT),
    ("boiling: Bartolomei pipe", "boiling_pipe_bartolomei_b5", steps(40), LIMIT_TRANSIENT),
    ("fog: humid plume", "fog_humid_plume", until(0.04), LIMIT_TRANSIENT),
    ("sprays: parcels in a duct", "spray_duct", until(0.1), LIMIT_TRANSIENT),
    # (G8: the two-way coupled sprays, whose parcel passes run inside the time step)
    ("sprays: two-way momentum", "spray_two_way", steps(40), LIMIT_TRANSIENT),
    ("sprays: two-way heat", "spray_cooling", steps(40), LIMIT_TRANSIENT),
    # (G8, stage 2: the eddies of the turbulent dispersion are drawn in the tracking kernel)
    ("sprays: turbulent dispersion", "spray_dispersion", steps(40), LIMIT_TRANSIENT),
    # (G8, stage 3: the drops evaporate in the tracking kernel; also the Spray A chamber below)
    ("sprays: evaporation", "spray_evaporation", steps(40), LIMIT_TRANSIENT),
    ("sprays: heptane evaporation", "spray_heptane_evaporation", steps(40), LIMIT_TRANSIENT),
    ("sprays: breakup KH-RT", "spray_breakup", steps(20), LIMIT_TRANSIENT),
    ("sprays: ECN Spray G", "spray_g_g1", steps(20), LIMIT_TRANSIENT),
    # (many parcels per cell: the parcel passes on the host are the larger part of the run)
    ("sprays: ECN Spray A chamber", "spray_chamber_ecn", steps(30), LIMIT_TRANSIENT),
    ("sprays: Spray A distortion", "spray_a_distortion", steps(20), LIMIT_TRANSIENT),
    # (G8: the host tracks the parcels by default; this row keeps the kernel on the device checked)
    ("sprays: dispersion, parcel kernel", "spray_dispersion@kernel",
     steps(40) + ["--set", 'spray.tracker="kernel"'], LIMIT_TRANSIENT),
    # GPU plan G3: deforming meshes (the solver is built again on the moved mesh in every step)
    ("moving mesh: piston, low Mach", "motion_piston_adiabatic", steps(40), LIMIT),
    ("moving mesh: piston, all-speed", "compressible_piston_adiabatic", steps(40), LIMIT),
    ("moving mesh: engine piston bundle", "engine_piston_bundle", steps(40), LIMIT),
    ("moving mesh: relief valve", "relief_valve_cold_blowdown", steps(40), LIMIT_PRINTED),
)

# `--first-runs`: models whose kernels no GPU had run before 2.4.3
FIRST = (
    ("scalar: MLP limiter", "scalar_oblique_step_mlp", iterations(200), LIMIT),
    ("adjoint: SST with correction fields", "diffuser_sst_corrected", iterations(200), LIMIT),
    ("melting: channel that freezes", "freezing_channel", steps(40), LIMIT_TRANSIENT),
    ("melting: Neumann's front", "freezing_front_neumann", steps(40), LIMIT_TRANSIENT),
    ("melting: octadecane", "octadecane_melting", steps(40), LIMIT_TRANSIENT),
    ("melting: wax between fins", "wax_fins_melting", steps(20), LIMIT_TRANSIENT),
    ("casting: eutectic front", "casting_eutectic_front", steps(40), LIMIT_TRANSIENT),
    ("casting: mould with a boss", "casting_boss_mould", steps(40), LIMIT_TRANSIENT),
    ("polymer: power-law slit", "power_law_slit", iterations(200), LIMIT),
    ("polymer: power-law slit, heating", "power_law_slit_heating", iterations(200), LIMIT),
    ("polymer: slit die", "melt_slit_die", iterations(200), LIMIT),
    ("polymer: slit filled", "mould_filling_slit", steps(40), LIMIT_TRANSIENT),
    ("polymer: mould with a pin", "mould_filling_pin", steps(10), LIMIT_TRANSIENT),
    ("polymer: two gates", "mould_filling_two_gates", steps(40), LIMIT_TRANSIENT),
    ("polymer: short shot", "mould_filling_short_shot", steps(40), LIMIT_TRANSIENT),
    ("polymer: cure while filling", "mould_filling_cure", steps(40), LIMIT_TRANSIENT),
    ("polymer: fibres while filling", "mould_filling_fibres", steps(40), LIMIT_TRANSIENT),
    ("polymer: two melts in layers", "two_melts_layers", steps(40), LIMIT_TRANSIENT),
    ("polymer: two melts, core", "two_melts_core", steps(20), LIMIT_TRANSIENT),
    ("polymer: foam bubble", "foam_bubble", steps(20), LIMIT_TRANSIENT),
    ("polymer: foam in a mould", "foam_mould", steps(10), LIMIT_TRANSIENT),
    ("polymer: foam rise", "foam_rise", steps(20), LIMIT_TRANSIENT),
    ("polymer: packing, slit", "mould_packing_slit", steps(40), LIMIT_TRANSIENT),
    ("polymer: packing, gate", "mould_packing_gate", steps(40), LIMIT_TRANSIENT),
    ("polymer: pressure diffusion", "melt_pressure_diffusion", steps(40), LIMIT_TRANSIENT),
    ("polymer: crystallisation", "crystallisation_isothermal", steps(40), LIMIT_TRANSIENT),
    ("polymer: crystallisation, slit", "mould_crystallisation_slit", steps(40), LIMIT_TRANSIENT),
    ("polymer: moulding cycle", "mould_cycle_slit", steps(40), LIMIT_TRANSIENT),
    ("polymer: cooled box", "mould_cooled_box", steps(40), LIMIT_TRANSIENT),
    ("polymer: fibres in shear", "fibres_shear_flow", steps(40), LIMIT_TRANSIENT),
    ("polymer: cure, isothermal", "cure_isothermal", steps(40), LIMIT_TRANSIENT),
    ("polymer: cure, insulated", "cure_insulated", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: three phases", "two_fluid_column_three_phase", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: pipe, two sizes", "bubbly_pipe_two_sizes", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: pipe, blended drag", "bubbly_pipe_air_steam_blended", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: oil and water settle", "two_fluid_oil_water_settling", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: oil and water layers", "two_fluid_oil_water_layers", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: sloshing layers", "two_fluid_sloshing_layers", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: turning box", "two_fluid_turning_box", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: column that expands", "two_fluid_expanding_column", steps(40), LIMIT_TRANSIENT),
    ("two-fluid: heat relaxation", "two_fluid_heat_relaxation", steps(40), LIMIT_TRANSIENT),
    ("cavitation: box", "two_fluid_cavitation_box", steps(40), LIMIT_TRANSIENT),
    ("cavitation: orifice", "two_fluid_cavitation_orifice", steps(40), LIMIT_TRANSIENT),
    ("VOF: contact angle, drop on a wall", "vof_drop_spread", steps(40), LIMIT_TRANSIENT),
    ("VOF: phase change, film boiling", "vof_film_boiling", steps(15), LIMIT_TRANSIENT),
    ("all-speed: far field, pressure pulse", "pressure_pulse_far_field", steps(20), LIMIT_TRANSIENT),
    ("all-speed: local step, jet start", "underexpanded_jet_start", iterations(40), LIMIT_PRINTED),
    ("immersed: graded towards the body", "immersed_graded_cylinder_re20", iterations(200), LIMIT),
    ("structure: flag", "fsi_flag", steps(20), LIMIT_TRANSIENT),
    ("structure: reed valve", "fsi_reed_valve", steps(10), LIMIT_TRANSIENT),
    ("steam: superheater channel", "steam_superheater_channel", iterations(200), LIMIT),
    ("moving mesh: piston by expression", "engine_piston_expression", steps(40), LIMIT_TRANSIENT),
    # (square roots by the instruction of the card since 632: cases that take many of them)
    ("square roots: k-omega SST", "channel_sst", iterations(500), LIMIT),
    ("square roots: mixture of species", "flame_methane_air_jl4", steps(40), LIMIT_TRANSIENT),
    ("square roots: parcels on the device", "spray_dispersion@kernel",
     steps(40) + ["--set", 'spray.tracker="kernel"'], LIMIT_TRANSIENT),
)

# the inputs that may be one bit larger in the noise run of a case of FIRST: the first it has
BUMPED = ("time.time_step", "fluid.viscosity", "energy.initial", "fluid.density")

# where that input leaves the flow as it is: the one that moves it (the start temperature of the
# heated slit does not, its viscosity knows no temperature)
BUMPED_IN = {"power_law_slit_heating": "materials.thinning.density"}

# variants that `--set` cannot reach (a key in an array of tables): text replaced in a copy
# of the case below the work folder
VARIANTS = {
    "les_synthetic_inflow_box@sem": ("length_scale = 0.15", 'length_scale = 0.15\nmethod = "sem"'),
    "taylor_couette_imprint@two-fluids": ("[fluid]\n", """[vof]
surface_tension = 0.001

[[vof.phase]]
name = "oil"
density = 0.9
viscosity = 1e-3

[[vof.phase]]
name = "water"
density = 1.0
viscosity = 5e-4

[[vof.region]]
shape = "box"
lower = [-1.0, 0.0, -1.0]
upper = [1.0, 1.0, 1.0]

[fluid]
"""),
}

# (path of the audit, case, extra arguments): meshes where one GPU is full
SIZES = (
    ("size: core, 970k polyhedra", "cavity_poly3d_gpu", ()),
    ("size: energy CHT, 240k", "cht_heated_wall",
     ("--set", "mesh.generate.cells=[800,300,1]", *iterations(100))),
    ("size: LES, 262k", "les_taylor_green_re1600",
     ("--set", "mesh.generate.cells=[64,64,64]", *until(0.5))),
    # (16 384 wall faces, 6 % of the cells: about the share of a mesh around a car)
    ("size: LES wall model, 262k", "les_channel_wmles_re1000",
     ("--set", "mesh.generate.cells=[128,32,64]", "--set", "time.time_step=0.02", *steps(10))),
    ("size: all-speed, 262k", "cavity_re100_compressible",
     ("--set", "mesh.generate.cells=[512,512,1]", *iterations(100))),
    ("size: all-speed transient, 246k", "sound_burst_box",
     ("--set", "mesh.generate.cells=[640,384,1]", "--set", "time.time_step=1.25e-6", *steps(10))),
    ("size: sprays two-way, 288k", "spray_two_way",
     ("--set", "mesh.generate.cells=[480,600,1]", *steps(10))),
    ("size: sprays breakup, 205k", "spray_breakup",
     ("--set", "mesh.generate.cells=[200,32,32]", *steps(10))),
    ("size: sprays dispersion, 162k", "spray_dispersion",
     ("--set", "mesh.generate.cells=[900,180,1]", *steps(30))),
    ("size: sprays evaporation, 162k", "spray_evaporation",
     ("--set", "mesh.generate.cells=[900,180,1]", *steps(10))),
    ("size: VOF, 356k", "vof_dam_break_3d",
     ("--set", "mesh.generate.cells=[100,54,66]", *steps(10))),
    ("size: moving mesh, all-speed piston, 250k", "compressible_piston_adiabatic",
     ("--set", "mesh.generate.cells=[250,1000,1]", *steps(5))),
)

results = []
only = []
SM = "70"
GPU_NAME = "none (dry run on the CPU)"
seconds_of = {}
rows = []


def run(command, env=None, cwd=REPO):
    start = time.time()
    full = dict(os.environ, **(env or {}))
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False, env=full)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge, env=None, cwd=REPO, always=False):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and not always and not any(word in name.lower() for word in only):
        return None
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    if "--out" in command:
        # a run starts from an empty folder (files of an earlier run would end up in the file lists)
        shutil.rmtree(command[command.index("--out") + 1], ignore_errors=True)
    try:
        status, out, err, seconds = run(command, env, cwd)
    except FileNotFoundError as problem:
        status, out, err, seconds = 127, "", str(problem), 0.0
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(map(str, command)) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    seconds_of[name] = seconds
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, AttributeError, ZeroDivisionError,
            StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<52} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def gpu_found(status, out, err):
    global SM, GPU_NAME
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    name, cc, note = selected(out)
    GPU_NAME = name
    SM = cc.replace(".", "")
    ok = int(SM) >= 70
    return ok, f"{name}, compute capability {cc} ({note})" + ("" if ok else "; 7.0 or newer needed")


def case_file(case):
    """The file of a case; of `case@variant` the case itself (its settings come with `--set`)
    or, for one of VARIANTS, a copy with the text replaced."""
    source = CASES / f"{case.split('@')[0]}.toml"
    if case not in VARIANTS:
        return source
    old, new = VARIANTS[case]
    text = source.read_text()
    if old not in text:
        raise SystemExit(f"{source.name}: no `{old}` for the variant {case}")
    copy = WORK / "variants" / f"{case.replace('@', '_')}.toml"
    copy.parent.mkdir(parents=True, exist_ok=True)
    copy.write_text(text.replace(old, new))
    return copy


def flow_command(binary, case, outdir, backend, extra=()):
    # (every run writes its field file: some cases switch it off)
    return [str(binary), "flow", str(case_file(case)), "--backend", backend, "--ranks", "1",
            "--out", str(outdir), "--set", "output.vtkhdf=true", *extra]


def spray_seconds(folder):
    """The spray rows of the run-time table of a run's last solve (G8): the seconds of the parcel
    passes and of all four rows together, and the share of the parcel tracks that ran as a
    kernel entry of the flow device (the others are tracked on the host on every device)."""
    s = json.loads((Path(folder) / "flow.json").read_text())["solves"][-1]
    t = (s.get("timings") or {}).get("spray") or {}
    seconds = sum(float(t.get(k) or 0.0) for k in ("gas", "parcels", "sources", "closing"))
    tracks = float(t.get("tracks") or 0.0)
    device = float(t.get("device_tracks") or 0.0) / tracks if tracks > 0 else 0.0
    return float(t.get("parcels") or 0.0), seconds, device


def profile(folder):
    """ns per cell and iteration (or step), cells, and the host transfers of a run's last solve:
    (ns, cells, transfers) with transfers = (seconds, MB, copies, largest file)."""
    s = json.loads((Path(folder) / "flow.json").read_text())["solves"][-1]
    tr = s.get("transient") or {}
    ns = float(tr.get("ns_per_cell_step") or s.get("ns_per_cell_iteration") or 0.0)
    book = (s.get("timings") or {}).get("host_transfers") or {}
    secs = sum(r["seconds"] for r in book.values())
    mb = sum(r["bytes_down"] + r["bytes_up"] for r in book.values()) / 1e6
    copies = sum(r["downloads"] + r["uploads"] for r in book.values())
    # the line that moves the most bytes, as file:line
    lines = [(f"{k.rsplit('/', 1)[-1]}:{line}", r["bytes_down"] + r["bytes_up"])
             for k, f in book.items() for line, r in (f.get("lines") or {}).items()]
    top = max(lines, key=lambda x: x[1], default=("-", 0))[0]
    return ns, int(s.get("cells") or 0), (secs, mb, copies, top), book


def iterations_of(folder):
    """The steps of a transient run, else the outer iterations, of the last solve."""
    s = json.loads((Path(folder) / "flow.json").read_text())["solves"][-1]
    return int((s.get("transient") or {}).get("steps") or s.get("iterations") or 0)


def state(folder):
    """The cell fields to compare: those of the last field file, or, for a case that writes
    none, the cell arrays of its end restart file (the multigrid arrays left out)."""
    import h5py
    import numpy as np

    folder = Path(folder)
    if (folder / "fields.vtkhdf").is_file():
        return fields(folder)
    out = {}
    with h5py.File(folder / "restart.h5", "r") as f:
        n = f["cell_id"].shape[0]
        for k in f:
            d = f[k]
            if (isinstance(d, h5py.Dataset) and d.dtype.kind == "f" and d.shape == (n,)
                    and not k.startswith(("multigrid", "amg"))):
                out[k] = np.asarray(d[()], dtype=float)
    return out


def ran(folder):
    """A run that wrote its result (exit 2: a case check of the shortened run failed)."""
    def judge(status, out, err):
        if status not in (0, 2) or not (Path(folder) / "flow.json").is_file():
            return False, last_line(err or out)
        ns, cells, (_, mb, copies, top), _ = profile(folder)
        note = f"{cells} cells, {ns:.0f} ns, transfers {copies} ({mb:.1f} MB, top {top})"
        return True, note + (" (a case check failed)" if status == 2 else "")

    return judge


def one_bit_off(case):
    """`--set key=value` with one input of the case one bit larger: the one of SENSITIVE or of
    BUMPED_IN, else the first of BUMPED that is a number other than zero in the case file."""
    settings = tomllib.loads(case_file(case).read_text())
    one = SENSITIVE.get(case) or BUMPED_IN.get(case)
    for key in [one] if one else BUMPED:
        value = settings
        for part in key.split("."):
            value = value.get(part) if isinstance(value, dict) else None
        if isinstance(value, (int, float)) and value != 0:
            break
    else:
        raise SystemExit(f"{case}: none of {', '.join(BUMPED)} to make one bit larger")
    return ["--set", f"{key}={math.nextafter(float(value), math.inf)!r}"]


def compared(model, case, a, b, limit, side, noise_run=None):
    """CPU against GPU: the field difference against `limit` (or the noise floor of a sensitive
    case: CPU against CPU with one input one bit off), the profile of both runs."""
    def judge(status, out, err):
        reference = state(a)
        d, name = largest(reference, state(b))
        noise = largest(reference, state(noise_run))[0] if noise_run else None
        ns_a, cells, _, _ = profile(a)
        ns_b, _, (secs, mb, copies, top), book = profile(b)
        wall = seconds_of.get(f"{model}: {side.upper()}", 0.0)
        share = secs / wall if wall > 0 else 0.0
        speed = ns_a / ns_b if ns_b > 0 else 0.0
        its = iterations_of(b)
        # whole cell fields (one f64 per cell) copied per iteration or step
        per = mb * 1e6 / 8.0 / (cells * its) if cells and its else 0.0
        # the parcels of a spray on the host (G8): their share of the run
        parcels, spray, on_device = spray_seconds(b)
        rows.append({
            "model": model, "case": case, "cells": cells, "ns_cpu": round(ns_a), "ns_gpu": round(ns_b),
            "speed_up": round(speed, 2), "difference": d, "field": name, "limit": limit, "noise": noise,
            "transfer_seconds": round(secs, 3), "transfer_share": round(share, 4),
            "transfer_mb": round(mb, 2), "copies": copies, "top_file": top,
            "iterations": its, "fields_per_iteration": round(per, 2),
            "parcel_share": round(parcels / wall, 4) if wall > 0 else 0.0,
            "spray_share": round(spray / wall, 4) if wall > 0 else 0.0,
            "parcels_on_device": round(on_device, 4),
            "files": {k: {"mb": round((r["bytes_down"] + r["bytes_up"]) / 1e6, 3), "s": round(r["seconds"], 4),
                          "lines": dict(sorted(((line, round((x["bytes_down"] + x["bytes_up"]) / 1e6, 3))
                                               for line, x in (r.get("lines") or {}).items()),
                                              key=lambda kv: -kv[1])[:5])}
                      for k, r in sorted(book.items())},
        })
        if noise is not None and case not in SENSITIVE:
            # a case of FIRST: every field against its own noise, so that a field that is
            # nothing but rounding (the pressure of a uniform flow) cannot hide another one
            floor = differences(reference, state(noise_run))
            far = {k: x for k, x in differences(reference, state(b)).items()
                   if not x <= max(limit or 0.0, NOISE_FACTOR * floor.get(k, 0.0))}
            ok = limit is None or not far
            gate = ("printed only" if limit is None else f"limit {limit:.0e} or noise of the field") + (
                f"; its noise {floor[name]:.1e}" if name else "") + (
                "; too far: " + ", ".join(f"{k} {x:.1e} (noise {floor.get(k, 0.0):.1e})" for k, x in far.items())
                if far and limit is not None else "")
        elif noise is not None:
            ok = d <= max(limit, NOISE_FACTOR * noise)
            gate = f"noise floor {noise:.1e}, {d / noise if noise > 0 else math.inf:.1f}x"
        else:
            ok = limit is None or d <= limit
            gate = "printed only" if limit is None else f"limit {limit:.0e}"
        host = (f", parcel passes {100 * parcels / wall:.1f} % of the run, {100 * on_device:.0f} % of the parcel tracks "
                f"on the device" if spray > 0 and wall > 0 else "")
        return ok, (f"{d:.1e} of the range ({name or 'all fields'}, {gate}); {speed:.2f}x, transfers "
                    f"{100 * share:.1f} % of the run, {per:.1f} fields per iteration, top {top}{host}")

    return [sys.executable, "-c", "pass"], judge


def modules_or_venv():
    """h5py and numpy for the comparisons: where they are missing and pip refuses to install
    into the system Python (Debian, Ubuntu: externally managed), make a virtual environment
    below target/ and start this script again with its Python."""
    if subprocess.run([sys.executable, "-c", "import h5py, numpy"], capture_output=True, check=False).returncode == 0:
        return
    venv = WORK / "venv"
    python = venv / "bin" / "python"
    print(f"h5py or numpy missing: making the virtual environment {venv}", flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    for command in ([sys.executable, "-m", "venv", str(venv)], [str(python), "-m", "pip", "install", "-q", "h5py", "numpy"]):
        done = subprocess.run(command, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            print(f"FAIL  python modules h5py, numpy    {last_line(done.stderr or done.stdout)}\n"
                  "      (on Debian or Ubuntu: sudo apt install python3-venv, or python3-h5py python3-numpy)")
            sys.exit(1)
    os.execv(str(python), [str(python), *sys.argv])


def replayed(status, out, err):
    """`foehn motion replay --check-host`: the report of the JSON object on standard output."""
    report = json.loads(out)["report"]
    checks = {c["name"]: c["passed"] for c in report["checks"]}
    bad = [name for name, ok in checks.items() if not ok]
    ok = status == 0 and not bad and checks.get("device_against_host") is True
    return ok, "device = host bit for bit" if ok else "failed: " + (", ".join(bad) or last_line(err or out))


def script_passed(status, out, err):
    """Another check script: its last line (`ALL N STEPS PASSED`)."""
    return status == 0, last_line(out or err)


def pair(binary, model, case, extra, limit, side, sized=False, first=False):
    where = WORK / ("sizes" if sized else "parity") / case
    a = step(f"{model}: CPU", flow_command(binary, case, where / "cpu", "cpu", extra), ran(where / "cpu"))
    # (the folder of the second run is "gpu" also in a dry run on the CPU)
    b = step(f"{model}: {side.upper()}", flow_command(binary, case, where / "gpu", side, extra), ran(where / "gpu"))
    noise = None
    if a and b and (first or case in SENSITIVE) and not sized:
        # the noise floor of a sensitive case: the CPU again, one input one bit off
        if step(f"{model}: CPU, one bit off", flow_command(binary, case, where / "noise", "cpu",
                                                           extra + one_bit_off(case)), ran(where / "noise")):
            noise = where / "noise"
    if a and b:
        command, judge = compared(model, case, where / "cpu", where / "gpu", limit, side, noise)
        step(f"{model}: CPU = {side.upper()}", command, judge)


def table(side):
    lines = [f"# GPU sweep ({GPU_NAME}, backend {side})", "",
             "| Model | Case | Cells | CPU ns | GPU ns | Speed-up | CPU-GPU difference | Transfers (share of run) | Fields copied per iteration | Top line |",
             "|---|---|---:|---:|---:|---:|---|---:|---:|---|"]
    for r in rows:
        if r.get("noise") is not None:
            gate = f"noise {r['noise']:.1e}"
        else:
            gate = "printed" if r["limit"] is None else f"≤ {r['limit']:.0e}"
        lines.append(f"| {r['model']} | {r['case']} | {r['cells']} | {r['ns_cpu']} | {r['ns_gpu']} | "
                     f"{r['speed_up']:.2f}x | {r['difference']:.1e} ({gate}) | {100 * r['transfer_share']:.1f} % | "
                     f"{r['fields_per_iteration']:.1f} | {r['top_file']} |")
    # the sprays (G8): what stays on the host in the GPU run
    sprays = [r for r in rows if r.get("spray_share")]
    if sprays:
        lines += ["", "| Spray model | Cells | Parcel passes (share of run) | All spray rows (share of run) | "
                  "Parcel tracks on the device |",
                  "|---|---:|---:|---:|---:|"]
        lines += [f"| {r['model']} | {r['cells']} | {100 * r['parcel_share']:.1f} % | {100 * r['spray_share']:.1f} % | "
                  f"{100 * r.get('parcels_on_device', 0.0):.0f} % |"
                  for r in sprays]
    return "\n".join(lines) + "\n"


def main():
    modules_or_venv()
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile_name = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    cpu_only = "--cpu-only" in sys.argv
    side = "cpu" if cpu_only else "cuda"
    feats = [] if cpu_only else ["--features", "cuda"]
    WORK.mkdir(parents=True, exist_ok=True)
    print("GPU parity and profile sweep (G0)" + (" - dry run on the CPU" if cpu_only else ""))
    binary = TARGET / profile_name / "foehn"
    given = sys.argv[sys.argv.index("--binary") + 1] if "--binary" in sys.argv else None

    if not cpu_only:
        if not step("GPU found", QUERY, gpu_found, always=True):
            return finish(side)
        if step("PTX kernels", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
                exit_ok(f"built for sm_{SM}"), always=True):
            step("R10 PTX check", [sys.executable, "-m", "tools.check.kernels"], exit_ok("R10 holds"), always=True)
    step("python modules h5py, numpy", [sys.executable, "-c", "import h5py, numpy"],
         exit_ok("present"), always=True)
    if given:
        binary = Path(given).resolve()
        if not step("foehn given", [str(binary), "--version"], exit_ok(str(binary)), always=True):
            return finish(side)
    elif not step("build foehn" + ("" if cpu_only else " with cuda"),
                ["cargo", "build", "--locked", "--profile", profile_name, "-p", "foehncraft-cli", *feats],
                exit_ok(f"{binary.relative_to(REPO) if binary.is_relative_to(REPO) else binary}"), always=True):
        return finish(side)

    # (the script also runs a build of an earlier commit, gpu_before_after.py: a row that sets
    # a key this build does not know is left out)
    known = run([str(binary), "schema", "--markdown"])[1]
    first = "--first-runs" in sys.argv
    if first:
        step("motion bundle of the engine: device = host",
             [str(binary), "--json", "motion", "replay", str(REPO / "examples/bundles/piston_box"),
              "--backend", side, "--check-host"], replayed)
        # (the plane walk of the bundles changed with 630: device = threads bit for bit again)
        step("radiation: bundles on device = on threads",
             [sys.executable, "tools/check/gpu_radiation.py", "--no-sizes", "--no-tests", "--binary", str(binary),
              *(["--cpu-only"] if cpu_only else [])], script_passed)
    for model, case, extra, limit in FIRST if first else PARITY:
        if any(a.startswith("spray.tracker=") for a in extra) and "`spray.tracker`" not in known:
            continue
        pair(binary, model, case, list(extra), limit, side, first=first)
    if "--no-sizes" not in sys.argv and not first:
        for model, case, extra in SIZES:
            pair(binary, model, case, list(extra), LIMIT_PRINTED, side, sized=True)

    if rows:
        (WORK / "sweep_summary.json").write_text(json.dumps(
            {"backend": side, "gpu": GPU_NAME, "rows": rows}, indent=1))
        (WORK / "sweep_table.md").write_text(table(side))
        # the table on the terminal too: pasting the output is enough for the chart
        # (`python3 -m tools.plot.gpu_sweep OUT table.md` reads it)
        print("\n" + table(side))
    return finish(side)


def finish(side):
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
