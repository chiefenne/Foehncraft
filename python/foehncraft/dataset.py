"""Training-data export (D106): runs and studies as learning datasets.

    import foehncraft as fc

    fc.dataset.export_run("output/cavity/fields.vtkhdf", fidelity=0)
    manifest = fc.dataset.export_study("output/visc_study", derived=["turbulence-features"])

`export_run` writes one HDF5 file per run in the format `foehncraft.dataset`
(tool `post.dataset`): cell centres and volumes, the cell fields (vectors
as (cells, 3)), the face graph (owner and neighbour of the interior faces,
area vectors, face centres, centre distances) and the boundary faces with
their patch, plus the provenance of the run (D85). `export_study` does it
for every finished variant of a study (D62) and writes the manifest
`dataset.json` and the table `dataset.parquet` (or `dataset.csv` without
pyarrow): one row per run with its parameters, status, fidelity (the mesh
level, D67) and dataset file, so a learning code reads the whole study
without knowing the solver. With `derived` the invariant features of D166
(`turbulence-features`) and other derived fields (D72) are computed first
(`post.derive`) and exported with the fields.

Data of our own runs come first (D168): the manifest records the
licence given (default `MIT`, the licence of Foehncraft's own results).
"""

from __future__ import annotations

import csv
import json
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path
from typing import Any

from .run import FoehncraftError
from .tools import call

MANIFEST_FORMAT = "foehncraft.dataset-manifest"


def _ok(env: dict) -> dict:
    if env.get("status") == "error":
        d = (env.get("diagnostics") or [{}])[0]
        raise FoehncraftError(d.get("code", "GEN001"), d.get("message", "post.dataset failed"))
    return env["result"]


def fields_file(run_dir: str | Path) -> Path:
    """The fields file of a finished run: the last `fields*.vtkhdf` that
    its `result.json` lists."""
    d = Path(run_dir)
    r = json.loads((d / "result.json").read_text())
    names = [f["name"] if isinstance(f, dict) else str(f) for f in r.get("files", [])]
    cand = [n for n in names if Path(n).name.startswith("fields") and n.endswith(".vtkhdf")]
    if not cand:
        cand = sorted(p.name for p in d.glob("fields*.vtkhdf"))
    if not cand:
        raise FoehncraftError("DATA001", f"{d} has no fields file (fields*.vtkhdf)")
    return d / Path(cand[-1]).name


def export_run(
    source: str | Path,
    file: str | Path | None = None,
    *,
    fields: Iterable[str] = (),
    fidelity: int | None = None,
    **call_kw: Any,
) -> dict:
    """Writes the dataset of one run; `source` is its fields file or its
    output directory. Returns the summary of `post.dataset`."""
    src = Path(source)
    if src.is_dir():
        src = fields_file(src)
    inp: dict[str, Any] = {"source": str(src), "fields": list(fields)}
    if file is not None:
        inp["file"] = str(file)
    if fidelity is not None:
        inp["fidelity"] = int(fidelity)
    return _ok(call("post.dataset", **inp, **call_kw))


def _fidelity(row: dict, how: str | Callable[[dict], Any] | None) -> int | None:
    if callable(how):
        v = how(row)
        return None if v is None else int(v)
    for k in [how] if how else ("fidelity", "mesh.generate.refine", "level"):
        v = row.get(k)
        if v not in (None, ""):
            try:
                return int(float(v))
            except ValueError:
                pass
    return None


def export_study(
    root: str | Path,
    *,
    table: str = "study.csv",
    out: str | Path | None = None,
    fields: Iterable[str] = (),
    derived: Sequence[str] | None = None,
    licence: str = "MIT",
    fidelity: str | Callable[[dict], Any] | None = None,
    statuses: Sequence[str] = ("finished", "stopped"),
    **call_kw: Any,
) -> Path:
    """Exports every finished variant of the study in `root` (its
    `study.csv`) and writes the manifest; returns its path. `fidelity` is
    the column of the table that holds the mesh level, or a function of
    the row that gives it (default: a column `fidelity`,
    `mesh.generate.refine` or `level`). Runs whose status is not in
    `statuses` (for example `failed-checks`, a run that did not converge)
    get a row without a file."""
    root = Path(root)
    out = Path(out) if out is not None else root / "dataset"
    out.mkdir(parents=True, exist_ok=True)
    with open(root / table, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    # the parameters are the columns between `id` and `status` (write_table)
    head = list(rows[0]) if rows else []
    params = head[1 : head.index("status")] if "status" in head else []
    runs = []
    for row in rows:
        vid = row["id"]
        d = root / vid
        entry: dict[str, Any] = {"id": vid, "status": row.get("status", "")}
        entry.update({k: row[k] for k in params if k in row})
        if row.get("status") not in statuses or not (d / "result.json").exists():
            entry["file"] = ""
            runs.append(entry)
            continue
        src = fields_file(d)
        if derived:
            case = d / f"{vid}.toml"
            r = call(
                "post.derive",
                case=str(case),
                out=str(d),
                fields=list(derived),
                file=str(d / "derived_dataset.vtkhdf"),
                **call_kw,
            )
            if r.get("status") == "error":
                raise FoehncraftError(r["diagnostics"][0]["code"], r["diagnostics"][0]["message"])
            src = d / "derived_dataset.vtkhdf"
        fid = _fidelity(row, fidelity)
        res = export_run(src, out / f"{vid}.h5", fields=fields, fidelity=fid, **call_kw)
        entry.update(
            {
                "fidelity": "" if fid is None else fid,
                "file": f"{vid}.h5",
                "cells": res["cells"],
                "interior_faces": res["interior_faces"],
            }
        )
        prov = res.get("provenance") or {}
        entry["case_hash"] = prov.get("case_hash", "")
        entry["commit"] = prov.get("commit", "")
        runs.append(entry)
    manifest = {
        "format": MANIFEST_FORMAT,
        "format_version": 1,
        "study": str(root),
        "table": table,
        "licence": licence,
        "parameters": params,
        "runs": runs,
    }
    path = out / "dataset.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n")
    _write_table(out, runs)
    return path


def _write_table(out: Path, runs: list[dict]) -> Path:
    cols: list[str] = []
    for r in runs:
        for k in r:
            if k not in cols:
                cols.append(k)
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq

        t = pa.table({c: [str(r.get(c, "")) for r in runs] for c in cols})
        p = out / "dataset.parquet"
        pq.write_table(t, p)
        return p
    except ImportError:
        p = out / "dataset.csv"
        with open(p, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            for r in runs:
                w.writerow({c: r.get(c, "") for c in cols})
        return p


def read(file: str | Path) -> dict:
    """Reads a dataset file into NumPy arrays (needs h5py): `cells`,
    `fields`, `graph`, `boundary` and the attributes under `attrs`."""
    import h5py

    out: dict[str, Any] = {}
    with h5py.File(file, "r") as h:
        for g in ("cells", "fields", "graph", "boundary"):
            out[g] = {k: h[g][k][()] for k in h[g]}
        out["attrs"] = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in h.attrs.items()}
    return out
