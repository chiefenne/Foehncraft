"""The header of the CSV tables (D425): version 2 (TOML in the comment
lines) and version 1 (D75) are both read."""

from foehncraft import Result, read_csv, read_header

V2 = """# format = "foehncraft-residuals"
# version = 2
# foehncraft = "1.8.0"
# case = "cavity"
# solve = "steady"
# index = "iteration"
#
# [columns]
# iteration  = { role = "index", label = "Outer iteration", group = "index" }
# momentum_x = { unit = "-", label = "x residual", group = "residual", scale = "log" }
# "in.mass_flow" = { unit = "kg/s", label = "Mass flow through in", group = "monitor" }
iteration,momentum_x,in.mass_flow
1,1.0e0,2.5e-1
2,5.0e-1,2.5e-1
"""

V1 = """# format foehncraft-boundaries 1; Foehncraft 1.6.0; case cavity; iteration 142
# units: boundary -, area m²
boundary,area
lid,1e-2
"""


def test_version_2_header(tmp_path):
    p = tmp_path / "residuals.csv"
    p.write_text(V2, encoding="utf-8")
    h = read_header(p)
    assert h["format"] == "foehncraft-residuals"
    assert h["version"] == 2
    assert h["solve"] == "steady"
    assert list(h["columns"]) == ["iteration", "momentum_x", "in.mass_flow"]
    assert h["columns"]["momentum_x"]["scale"] == "log"
    assert h["columns"]["in.mass_flow"]["unit"] == "kg/s"
    assert read_csv(p)["momentum_x"] == [1.0, 0.5]
    assert Result(tmp_path, summary={}).header("residuals")["case"] == "cavity"


def test_version_1_header(tmp_path):
    p = tmp_path / "boundaries.csv"
    p.write_text(V1, encoding="utf-8")
    h = read_header(p)
    assert h["format"] == "foehncraft-boundaries"
    assert h["version"] == 1
    assert h["iteration"] == 142
    assert h["foehncraft"] == "1.6.0"
    assert h["units"].startswith("boundary -")
    assert list(h["columns"]) == ["boundary", "area"]
    assert read_csv(p)["area"] == [0.01]
