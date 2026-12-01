"""The training-data export (D106) from Python: `foehncraft.dataset`."""

import json

import pytest
from conftest import CASES, needs_native

import foehncraft as fc
from foehncraft.study import Study, grid

TEACHER = CASES / "session_cavity_teacher.toml"


@needs_native
def test_a_study_becomes_a_dataset(tmp_path):
    h5py = pytest.importorskip("h5py")
    base = fc.Case.load(TEACHER)
    variants = [
        {
            **v,
            "output.vtkhdf": True,
            "solver.tolerance": 1e-5,
            "mesh.generate.cells": [12, 12, 1],
        }
        for v in grid({"fluid.viscosity": [0.01, 0.02]})
    ]
    Study(base, variants, tmp_path / "study").run()
    path = fc.dataset.export_study(tmp_path / "study", fidelity=lambda row: 0)
    m = json.loads(path.read_text())
    assert m["format"] == "foehncraft.dataset-manifest"
    assert m["parameters"][0] == "fluid.viscosity"
    assert [r["file"] for r in m["runs"]] == ["v0000.h5", "v0001.h5"]
    assert all(r["cells"] == 144 and r["interior_faces"] == 2 * 12 * 11 for r in m["runs"])
    table = [p for p in ("dataset.parquet", "dataset.csv") if (path.parent / p).exists()]
    assert table
    s = fc.dataset.read(path.parent / "v0001.h5")
    assert s["fields"]["velocity"].shape == (144, 3)
    assert s["graph"]["owner"].shape == (2 * 12 * 11,)
    assert s["attrs"]["format"] == "foehncraft.dataset"
    with h5py.File(path.parent / "v0000.h5") as h:
        assert int(h.attrs["fidelity"]) == 0


@needs_native
def test_a_missing_field_carries_its_code(tmp_path):
    base = fc.Case.load(TEACHER).with_values(
        {"output.vtkhdf": True, "solver.max_iterations": 5, "mesh.generate.cells": [8, 8, 1]}
    )
    case = base.save(tmp_path / "c.toml")
    fc.run(case, out=tmp_path / "run")
    with pytest.raises(fc.FoehncraftError) as e:
        fc.dataset.export_run(tmp_path / "run", fields=["vorticity"])
    assert e.value.code == "DATA001"
