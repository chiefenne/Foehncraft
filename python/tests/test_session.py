"""The stepping API (D105) from Python: `foehncraft.Session`."""

import pytest
from conftest import CASES, needs_native

import foehncraft as fc

TEACHER = CASES / "session_cavity_teacher.toml"


@needs_native
def test_advance_get_set_snapshot_restore():
    with fc.Session(TEACHER) as s:
        assert not s.transient
        assert {"velocity_x", "pressure", "x", "volume"} <= set(s.fields)
        rows = s.advance(10)
        assert len(rows) == 10 and rows[-1]["n"] == 10
        s.snapshot("a")
        s.advance(5)
        once = s.get("velocity_x", "pressure")
        s.restore("a")
        assert s.position == 10
        s.advance(5)
        again = s.get("velocity_x", "pressure")
        for k in once:
            assert list(once[k]) == list(again[k]), k
        u = s.get("velocity_x")
        assert len(u) == s.cells
        s.set(velocity_x=[0.5 * x for x in u])
        assert list(s.get("velocity_x")) == [0.5 * x for x in u]


@needs_native
def test_errors_carry_their_codes():
    with fc.Session(TEACHER) as s:
        with pytest.raises(fc.FoehncraftError) as e:
            s.get("nonsense")
        assert e.value.code == "SES003"
        with pytest.raises(fc.FoehncraftError) as e:
            s.restore("never")
        assert e.value.code == "SES004"
    r = fc.call("flow.session.advance", session="s999")
    assert r["diagnostics"][0]["code"] == "SES002"
