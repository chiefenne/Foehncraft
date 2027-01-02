"""The tool registry from Python (D196): every tool once through `call`,
and the catalogue."""

import json
import re
import shutil

from conftest import CASES, needs_native

import foehncraft as fc

ROOT = CASES.parents[2]

ADJOINT_DUCT = """
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [2.0, 1.0, 0.1]
cells = [16, 8, 1]
[constants]
speed = 1.0
[fluid]
density = 1.0
viscosity = 0.05
pressure_values = "gauge"
[boundary.xmin]
type = "velocity-inlet"
velocity = ["speed", 0.0, 0.0]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[[monitor]]
name = "inlet_pressure"
quantity = "mass_average"
boundaries = ["xmin"]
field = "pressure"
[adjoint]
objectives = ["inlet_pressure"]
parameters = ["constants.speed", "fluid.viscosity"]
[solver]
tolerance = 1e-9
max_iterations = 2000
"""


@needs_native
def test_the_catalogue_lists_every_tool():
    cat = fc.commands()
    assert cat["format"] == "foehn.tool-catalogue"
    ids = [t["id"] for t in cat["tools"]]
    assert len(ids) == len(set(ids))
    for t in cat["tools"]:
        assert t["input_schema"]["type"] == "object", t["id"]
        assert t["action"] in ("read", "write-files", "start-run", "control"), t["id"]


@needs_native
def test_every_tool_through_call(tmp_path):
    case = tmp_path / "couette.toml"
    shutil.copy(CASES / "couette_hex.toml", case)
    out = tmp_path / "run"
    # a short spray run with datums for the post.* tools of SP1b
    flow = ROOT / "examples/cases/flow"
    for f in ("spray_datums.toml", "spray_datums_injectors.toml", "spray_datums_section.stl"):
        shutil.copy(flow / f, tmp_path / f)
    spray = tmp_path / "spray_datums.toml"
    spray_out = tmp_path / "spray"
    r = fc.call("flow.run", case=spray, out=spray_out, end_time=0.05)
    assert r["status"] == "finished", r["diagnostics"]
    parcels = (
        spray_out
        / json.loads((spray_out / "series.json").read_text())["entries"][-1]["files"]["parcels"]
    )
    # two fluids for a few steps, for the a-priori test of the subgrid models
    mixing_out = tmp_path / "mixing"
    r = fc.call(
        "flow.run",
        case=flow / "les_vof_rayleigh_taylor.toml",
        out=mixing_out,
        set=["mesh.generate.cells=[8,8,16]", "time.steps=2", "output.fields_every=1"],
    )
    assert r["status"] == "finished", r["diagnostics"]
    compare_case = tmp_path / "compare.toml"
    compare_case.write_text(
        "[compare]\n"
        'reference = "jones-lindstedt-4"\n'
        'mechanisms = ["westbrook-dryer-oxy-h2"]\n'
        "end_time = 0.5\n"
        "fuel = { CH4 = 0.5, CO = 0.3, H2 = 0.2 }\n"
        "temperatures = [1300.0]\n"
        "oxygen = [0.21]\n"
        "equivalence_ratios = [1.0]\n"
    )
    # a two-flamelet premixed table of stage H2, small enough for a test
    table_case = tmp_path / "table.toml"
    table_case.write_text(
        "[table]\n"
        'mechanism = "konnov-h2"\n'
        'kind = "premixed"\n'
        "fuel = { H2 = 1.0 }\n"
        "oxidiser = { O2 = 0.21, N2 = 0.79 }\n"
        "fuel_temperature = 298.0\n"
        "oxidiser_temperature = 298.0\n"
        "progress_variable = { H2O = 1.0 }\n"
        "equivalence_ratios = [0.8, 1.0]\n"
        "width = 0.02\n"
        "mixture_fraction_segregation = [0.0, 1.0]\n"
        "progress_segregation = [0.0, 1.0]\n"
    )
    # a few steps of an engine run for its report (engine stage EN3)
    engine_out = tmp_path / "engine"
    engine_case = tmp_path / "engine.toml"
    text = (flow / "engine_crank_cycles.toml").read_text()
    assert text.count("\ncycles = ") == 1
    text = re.sub(r"\ncycles = [^\n]*", "\nend_angle = 190.0", text)
    bundles = (ROOT / "examples/bundles").as_posix()
    engine_case.write_text(text.replace("../../bundles", bundles))
    r = fc.call("flow.run", case=engine_case, out=engine_out, set=["engine.step_angle=5.0"])
    assert r["status"] == "finished", r["diagnostics"]
    # water at rest as particles, a few steps
    sph_case = tmp_path / "still_water.toml"
    text = (ROOT / "examples/cases/sph/still_water.toml").read_text()
    assert text.count("\nend = ") == 1
    sph_case.write_text(re.sub(r"\nend = .*", "\nend = 0.01", text))
    # a pour for both solvers, the first drops only
    pour_file = tmp_path / "pour.toml"
    text = (ROOT / "examples/cases/pour/syrup_slot.toml").read_text()
    for key, value in (("resolution", "0.002"), ("end", "0.1")):
        text, n = re.subn(rf"\n{key} = \S+", f"\n{key} = {value}", text)
        assert n == 1, key
    pour_file.write_text(text)
    lbl_case = tmp_path / "lbl.toml"
    lbl_case.write_text(
        "[lbl]\n"
        'partition = { H2O = "rigid-rotor" }\n'
        "grid = { start = 1400.0, end = 1800.0, step = 0.05 }\n"
        "spectrum_every = 0\n"
        '[[lbl.synthetic]]\nmolecule = "H2O"\ncentres = [1600.0, 3750.0]\n'
        '[[lbl.state]]\nname = "hot"\ntemperature = 1500.0\nmole_fractions = { H2O = 0.2 }\n'
        "[lbl.slab]\n"
        "walls = [{ temperature = 300.0 }, { temperature = 300.0 }]\n"
        'solver = "exact"\n'
        'layers = [{ thickness = 0.5, state = "hot", parts = 4 }]\n'
    )
    enclosure_case = tmp_path / "enclosure.toml"
    enclosure_case.write_text(
        "[enclosure]\n"
        "size = [1.0, 0.5, 0.1]\n"
        "cells = [8, 4, 1]\n"
        'temperature = "1000 + 200*x"\n'
        "x_h2o = 0.2\nx_co2 = 0.1\n"
        "wall = { temperature = 300.0 }\n"
        "bundles = 20000\ndirections = 8\n"
        '[[enclosure.model]]\nname = "WSGG"\nwsgg = "bordbar2014"\n'
        '[[enclosure.probe]]\nname = "top"\npoint = [0.5, 0.5, 0.05]\nside = "ymax"\n'
    )
    # laminar flow in a short duct with one objective, for the adjoint (L17)
    adjoint_case = tmp_path / "adjoint_duct.toml"
    adjoint_case.write_text(ADJOINT_DUCT)
    inputs = {
        "system.info": {},
        "system.backends": {},
        "system.commands": {},
        "case.schema": {},
        "case.check": {"case": case},
        "case.resolve": {"case": case, "set": ["fluid.viscosity=0.02"]},
        "case.estimate": {"case": case, "out": out},
        "case.upgrade": {"files": [case]},
        "diag.codes": {},
        "materials.list": {"temperature": 320.0},
        "materials.show": {"name": "water"},
        "materials.steam": {"pressure": 4e6, "temperature": 700.0},
        "expression.eval": {"source": "2*x + t", "points": [[1.0, 0.0, 0.0, 0.5]]},
        "mesh.process": {
            "input": ROOT / "examples/cases/mesh/hex_2d.toml",
            "out": tmp_path / "mesh",
        },
        "mesh.surface": {
            "input": ROOT / "examples/cases/flow/spray_datums_section.stl",
        },
        # (a closed body: an open surface is written too, as a failed check)
        "mesh.heal": {
            "input": ROOT / "examples/cases/flow/immersed_sphere.stl",
            "output": tmp_path / "healed.stl",
        },
        "flow.run": {"case": case, "out": out},
        "result.read": {"dir": out},
        "result.page": {"dir": out, "series": "residuals", "limit": 5},
        # the stepping API (D105): `session` is filled in after the open
        "session.open": {"case": CASES / "session_cavity_teacher.toml"},
        "session.info": {"session": None},
        "session.advance": {"session": None, "n": 3},
        "session.get": {"session": None, "fields": ["pressure"]},
        "session.set": {"session": None, "fields": {}},
        "session.snapshot": {"session": None, "name": "a"},
        "session.restore": {"session": None, "name": "a"},
        "session.close": {"session": None},
        "session.list": {},
        # live control (L19): no run listens in a finished run's folder
        "run.status": {"dir": out},
        "run.stop": {"dir": out},
        "run.set": {"dir": out, "set": {"time.time_step": 0.01}},
        # the discrete adjoint of stage A1 (L17)
        "adjoint.solve": {"case": adjoint_case, "out": tmp_path / "adjoint"},
        "adjoint.estimate": {"case": adjoint_case},
        "gradient.check": {"case": adjoint_case},
        "post.derive": {"case": case, "out": out, "fields": ["vorticity"]},
        # the training-data export (D106) of the derived file just written
        "post.dataset": {"source": out / "derived.vtkhdf", "file": tmp_path / "sample.h5"},
        "post.apriori": {
            "source": mixing_out / "fields.vtkhdf",
            "widths": [2],
            "periodic": ["x", "y"],
        },
        "post.aposteriori": {
            "reference": mixing_out,
            "runs": [{"name": "itself", "directory": mixing_out}],
            "density": [3.0, 1.0],
            "periodic": ["x", "y"],
        },
        "post.datums": {"case": spray, "out": spray_out, "datums": ["x06", "outlet"]},
        "post.droplets": {"case": spray, "file": parcels, "datum": "nozzle_box"},
        "post.penetration": {"case": spray, "file": parcels},
        "post.timing": {"directory": out},
        # injector devices (D346)
        "spray.devices": {"file": flow / "spray_multihole_device_injectors.toml"},
        "spray.place": {
            "file": flow / "spray_g_device_injectors.toml",
            "out": tmp_path / "devices",
        },
        "study.scalar": {
            "case": ROOT / "examples/cases/scalar/mms_poly_2d.toml",
            "out": tmp_path / "scalar",
        },
        "study.poisson": {
            "case": ROOT / "examples/cases/poisson/poisson_hex_box.toml",
            "levels": [0],
            "solvers": ["amg"],
            "out": tmp_path / "poisson",
        },
        # the benchmark suite on one tiny mesh, two iterations, its reference
        # recorded into a scratch table (the suite reads its case files
        # below the working directory, copied there below)
        "bench.suite": {
            "cases": ["cavity"],
            "sizes": [2000],
            "iterations": 2,
            "record_reference": True,
            "out": tmp_path / "bench",
            "references": tmp_path / "references.json",
        },
        "study.g1": {
            "case": ROOT / "examples/cases/bench/g1_ci_small.toml",
            "out": tmp_path / "g1",
        },
        # a settings search (D566) of two candidates, counted in iterations
        "study.settings": {
            "case": case,
            "out": tmp_path / "settings",
            "evaluations": 2,
            "objectives": ["iterations", "deviation"],
            "parameters": [{"key": "solver.amg_rebuild", "values": [5, 20]}],
        },
        # the next designs of a search over parameters: no run, only numbers
        "study.propose": {
            "strategy": "bayesian",
            "parameters": [{"name": "angle", "min": -45.0, "max": 45.0}],
            "objectives": ["loss"],
            "evaluated": [
                {"parameters": {"angle": a}, "objectives": {"loss": (a - 10.0) ** 2}}
                for a in (-40.0, -20.0, 0.0, 20.0, 40.0, 30.0, -30.0, -10.0)
            ],
            "count": 2,
        },
        "sph.run": {"case": sph_case, "out": tmp_path / "sph"},
        "sph.fill": {"case": sph_case, "out": tmp_path / "sph_fill"},
        # one pour for the particles and the volume of fluid (step 42)
        "pour.plan": {"pour": pour_file, "out": tmp_path / "pour_plan"},
        "pour.run": {"pour": pour_file, "out": tmp_path / "pour"},
        "pour.report": {"pour": pour_file, "out": tmp_path / "pour"},
        "structure.run": {
            "case": ROOT / "examples/cases/structure/reed_beam.toml",
            "out": tmp_path / "structure",
        },
        "structure.fitclamp": {
            "case": ROOT / "examples/cases/structure/reed_beam_clamp_springs.toml",
            "frequency": 150.0,
        },
        # the water and steam circuits of stage SF7b
        "circuits.run": {
            "case": ROOT / "examples/cases/circuits/drum_natural_circulation.toml",
            "out": tmp_path / "circuits",
        },
        # bodies on spring laws without flow (relief valve stage RV1)
        # the force curve of a coil spring from its wire (relief valve RV9)
        "structure.coilcurve": {
            "case": ROOT / "examples/cases/structure/relief_valve_coil.toml",
            "out": tmp_path / "coil",
        },
        "body.run": {
            "case": ROOT / "examples/cases/body/relief_plate_pop_off.toml",
            "out": tmp_path / "body",
        },
        "body.springcurve": {
            "case": ROOT / "examples/cases/body/spring_library.toml",
            "points": 11,
        },
        # the 0D reactor and the equilibrium of stage SF2a
        "chemistry.reactor": {
            "case": ROOT / "examples/cases/chemistry/reactor_methane_air_jl4.toml",
            "csv": tmp_path / "reactor.csv",
        },
        "chemistry.equilibrium": {
            "case": ROOT / "examples/cases/chemistry/reactor_methane_air_gri30.toml",
        },
        # the gas surrogate of a solid fuel and global mechanisms against a
        # reference in 0D (step 35, BFB-2a and BFB-2b)
        "fuel.surrogate": {
            "case": ROOT / "examples/cases/fuel/surrogate_generic_rdf.toml",
            "toml": tmp_path / "bed.toml",
        },
        "chemistry.compare": {"case": compare_case, "csv": tmp_path / "compare.csv"},
        # one solid fuel particle on the shared kernel (step 35, BFB-5)
        "fuel.particle": {
            "case": ROOT / "examples/cases/fuel/particle_generic_rdf.toml",
            "csv": tmp_path / "particle.csv",
        },
        # the reduced bed at its preset temperature (step 35, BFB-6a)
        "fuel.bed": {
            "case": ROOT / "examples/cases/fuel/bed_generic_rdf.toml",
            "toml": tmp_path / "bed_fragment.toml",
        },
        # hydrogen flamelets and their table (stage H2)
        "chemistry.flamelet": {
            "case": ROOT / "examples/cases/chemistry/flamelet_hydrogen_air_konnov.toml",
            "csv": tmp_path / "flamelet.csv",
        },
        "chemistry.table": {"case": table_case, "output": tmp_path / "table.json"},
        # the line-by-line reference of gas radiation (RA3), a tiny slab
        "radiation.lbl": {"case": lbl_case, "out": tmp_path / "lbl"},
        # a benchmark enclosure of the non-grey gas models (RA4), coarse
        "radiation.enclosure": {"case": enclosure_case, "out": tmp_path / "enclosure"},
        # the Mie table of fog droplets (fog track C9), a few radii only
        "radiation.mie": {
            "output": tmp_path / "mie.json",
            "radii": [1e-7, 1e-5, 4],
            "temperatures": [280.0, 320.0, 20.0],
        },
        # the motion bundle of engine stage EN0: the committed example bundle
        # moved through its cycle, and an example bundle written
        "motion.replay": {"bundle": ROOT / "examples/bundles/piston_box", "step": 30.0},
        "motion.example": {"out": tmp_path / "bundle"},
        "engine.estimate": {"case": engine_case},
        "engine.report": {"dir": engine_out},
        # the call of flow.run in its run record, run again
        "journal.replay": {"script": out / "run.jsonl"},
    }
    shutil.copytree(ROOT / "examples/cases/bench", tmp_path / "examples/cases/bench")
    listed = [t["id"] for t in fc.commands()["tools"]]
    assert sorted(listed) == sorted(inputs), "a tool of the catalogue has no call here"
    results = {}
    for tool in listed:
        r = fc.call(tool, **inputs[tool])
        assert r["format"] == "foehn.tool-result"
        if tool.startswith("run."):
            assert r["status"] == "error", tool
            assert r["diagnostics"][0]["code"] == "TOOL007", tool
            continue
        assert r["status"] == "finished", (tool, r["diagnostics"])
        # the limitations of the output in the envelope (D199)
        assert r["limitations"] == (r["result"] or {}).get("limitations", []), tool
        results[tool] = r["result"]
        if tool == "session.open":
            for v in inputs.values():
                if "session" in v:
                    v["session"] = r["result"]["session"]
    assert results["expression.eval"]["values"] == [2.5]
    assert len(results["session.advance"]["rows"]) == 3
    assert "viscosity = 0.02" in results["case.resolve"]["toml"]
    assert results["case.check"]["ok"]
    assert results["flow.run"]["format"] == "foehncraft.result"
    for k in ("format", "status", "exit_code", "case", "files"):
        assert results["result.read"][k] == results["flow.run"][k], k
    assert results["case.estimate"]["cells"] == results["case.check"]["estimate"]["cells"]
    assert {d["name"] for d in results["post.datums"]["datums"]} == {"x06", "outlet"}
    assert results["post.penetration"]["injectors"][0]["name"] == "nozzle"
    timing = results["post.timing"]
    assert timing["format"] == "foehncraft-timing"
    assert timing["count"] >= 1
    assert abs(sum(p["share"] for p in timing["phases"]) - 1.0) < 1e-9
    assert len(results["spray.devices"]["injectors"]) == 5
    assert (tmp_path / "devices" / "spray" / "devices.vtu").exists()
    assert results["sph.run"]["summary"]["particles"] == 1250
    assert (tmp_path / "sph" / "sph.csv").exists()
    assert (tmp_path / "sph_fill" / "sph" / "particles_000000.vtkhdf").exists()
    assert (tmp_path / "pour_plan" / "vof.toml").exists()
    for tool in ("pour.run", "pour.report"):
        assert [r["solver"] for r in results[tool]["runs"]] == ["particles", "vof"], tool
    speed, viscosity = results["adjoint.solve"]["objectives"][0]["gradient"]
    assert speed["derivative"] > 0.0 and viscosity["derivative"] > 0.0
    assert results["gradient.check"]["passed"]
    assert len(results["gradient.check"]["comparisons"]) == 2
    assert results["adjoint.estimate"]["cells"] == 128
    assert results["structure.run"]["modal"]["sturm"]["ok"]
    assert abs(results["structure.fitclamp"]["frequency"] - 150.0) < 1e-3
    assert results["circuits.run"]["format"] == "foehncraft.circuit-result"
    assert abs(results["body.run"]["bodies"][0]["first_lift_off"] - 0.03) < 1e-12
    assert results["body.springcurve"]["preload"] == 300.0
    coil = results["structure.coilcurve"]
    assert abs(coil["stiffness"] / coil["textbook"] - 1.0) < 0.03
    assert (tmp_path / "coil" / "spring.toml").exists()
    assert results["motion.replay"]["passed"]
    assert len(results["motion.replay"]["report"]["checks"]) == 14
    assert (tmp_path / "bundle" / "motion.json").exists()
    assert results["engine.estimate"]["passed"]
    assert results["engine.report"]["report"]["cycles"][0]["complete"] is False
    assert (engine_out / "engine_report.json").exists()
    assert results["chemistry.reactor"]["failures"] == []
    assert 2690.0 < results["chemistry.equilibrium"]["state"]["temperature"] < 2705.0
    top = results["radiation.enclosure"]["models"][0]["probes"][0]
    assert abs(top["value"] - top["monte_carlo"]) < 6.0 * top["error"]
    assert results["radiation.lbl"]["slab"]["exact_wall_net"][0] > 0.0
    assert results["fuel.surrogate"]["largest_element_difference"] < 1e-12
    assert (tmp_path / "bed.toml").exists()
    assert results["fuel.particle"]["closure"]["mass"] < 1e-10
    assert results["fuel.particle"]["events"]["burnout"] is not None
    assert abs(results["fuel.bed"]["imbalance_share"]) < 1e-10
    assert (tmp_path / "particle.csv").exists()
    assert len(results["chemistry.compare"]["states"]) == 1


@needs_native
def test_wrappers_match_call(tmp_path):
    from foehncraft import _native

    case = CASES / "couette_hex.toml"
    import json

    assert json.loads(_native.check(str(case))) == fc.call("case.check", case=case)["result"]
    assert (
        json.loads(_native.material_database("air", 300.0))
        == (fc.call("materials.show", name="air", temperature=300.0)["result"])
    )


@needs_native
def test_a_bad_call_is_a_diagnostic():
    r = fc.call("flow.rnu")
    assert r["status"] == "error"
    assert r["diagnostics"][0]["code"] == "TOOL001"
    r = fc.call("case.check", cas="x.toml")
    assert r["diagnostics"][0]["code"] == "TOOL002"


@needs_native
def test_calls_go_into_the_journal_and_replay(tmp_path, monkeypatch):
    journal = tmp_path / "session.jsonl"
    monkeypatch.setenv("FOEHN_JOURNAL", str(journal))
    fc.call("materials.show", name="water", temperature=330.0)
    fc.call("expression.eval", source="2*x", points=[[1.0, 0.0, 0.0, 0.0]])
    fc.call("case.chek")
    monkeypatch.delenv("FOEHN_JOURNAL")
    rows = [json.loads(line) for line in journal.read_text().splitlines()]
    assert rows[0]["format"] == "foehn.journal"
    calls = rows[1:]
    assert [c["tool"] for c in calls] == ["materials.show", "expression.eval", "case.chek"]
    assert [c["seq"] for c in calls] == [1, 2, 3]
    assert calls[0]["via"] == "python"
    # the typed input: defaults filled in
    assert calls[0]["input"]["pressure"] == 101325.0
    assert calls[2]["diagnostic"]["code"] == "TOOL001"
    r = fc.call("journal.replay", script=journal)
    assert r["exit_code"] == 0, r
    assert (r["result"]["replayed"], r["result"]["skipped"]) == (2, 1)
    # nothing journaled after the variable is gone
    assert len(journal.read_text().splitlines()) == 4
