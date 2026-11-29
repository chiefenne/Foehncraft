"""The stepping API (D105): a flow solver kept in memory between calls.

    import numpy as np
    import foehncraft as fc

    with fc.Session("examples/cases/flow/session_cavity_teacher.toml") as s:
        s.advance(200)                      # outer iterations (steady) or time steps
        u = s.get("velocity_x")             # NumPy array, one value per cell
        s.snapshot("base")                  # the whole state, in memory
        s.set(velocity_x=0.9 * u)           # a start from someone else's state
        rows = s.advance(50)                # residuals of each iteration
        s.restore("base")                   # back, bit-identical when advanced again

The class is a thin layer over the tools `flow.session.*` of the registry
(D196), so an MCP host or `fc.call` reaches exactly the same functions.
It needs the native module: a session lives in the process that opened it,
on the thread that opened it. Models never run inside the solver; what
comes from outside enters as field values (here) or as correction fields
and expressions of the case (D104).
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import Any

from .run import FoehncraftError, native_available
from .tools import call


def _np():
    try:
        import numpy

        return numpy
    except ImportError:  # pragma: no cover - NumPy is optional
        return None


def _result(tool: str, **fields: Any) -> dict:
    env = call(tool, backend="native", **fields)
    if env.get("status") == "error" or env.get("exit_code", 0) == 1:
        d = (env.get("diagnostics") or [{}])[0]
        raise FoehncraftError(d.get("code", "GEN001"), d.get("message", f"{tool} failed"))
    return env["result"]


class Session:
    """A flow solver of one case, held in memory (D105)."""

    def __init__(
        self,
        case: str | Path | Any,
        *,
        set: Iterable[str] = (),  # noqa: A002 - the name of the tool input
        threads: int | None = None,
        backend: str | None = None,
    ) -> None:
        if not native_available():
            raise FoehncraftError(
                "SES002", "a flow session needs the native module (pip install foehncraft)"
            )
        path = case
        if hasattr(case, "save") and not isinstance(case, (str, Path)):
            import tempfile

            tmp = Path(tempfile.mkdtemp(prefix="foehn_session_")) / "case.toml"
            case.save(tmp)
            path = tmp
        fields: dict[str, Any] = {"case": str(path), "set": list(set)}
        if threads is not None:
            fields["threads"] = threads
        if backend is not None:
            fields["backend"] = backend
        r = _result("flow.session.open", **fields)
        self.id: str = r["session"]
        self.cells: int = r["cells"]
        self.transient: bool = r["transient"]
        self._closed = False

    # -- state ---------------------------------------------------------
    def info(self) -> dict:
        """Position, time, the fields and the snapshots."""
        return _result("flow.session.info", session=self.id)

    @property
    def fields(self) -> list[str]:
        """The names of the fields `get` reads."""
        return [f["name"] for f in self.info()["fields"]]

    @property
    def position(self) -> int:
        """Outer iteration (steady) or time step (transient)."""
        return self.info()["position"]

    @property
    def time(self) -> float | None:
        """Time of the current level in s (transient)."""
        return self.info().get("time")

    # -- stepping ------------------------------------------------------
    def advance(self, n: int = 1, dt: float | None = None) -> list[dict]:
        """`n` outer iterations or time steps; the residual rows of each."""
        fields: dict[str, Any] = {"session": self.id, "n": int(n)}
        if dt is not None:
            fields["dt"] = float(dt)
        return _result("flow.session.advance", **fields)["rows"]

    # -- fields --------------------------------------------------------
    def get(self, *names: str) -> Any:
        """One field as an array, or a dict of arrays for several (all without names)."""
        r = _result("flow.session.get", session=self.id, fields=list(names))["fields"]
        np = _np()
        if np is not None:
            r = {k: np.asarray(v, dtype=float) for k, v in r.items()}
        if len(names) == 1:
            return r[names[0]]
        return r

    def set(self, fields: dict[str, Any] | None = None, **more: Any) -> list[str]:
        """Sets fields from arrays (one value per cell each)."""
        all_fields = dict(fields or {})
        all_fields.update(more)
        clean = {k: [float(x) for x in v] for k, v in all_fields.items()}
        return _result("flow.session.set", session=self.id, fields=clean)["set"]

    # -- snapshots -----------------------------------------------------
    def snapshot(self, name: str) -> list[dict]:
        """Keeps the whole state in memory as `name`; the snapshots after it."""
        return _result("flow.session.snapshot", session=self.id, name=name)["snapshots"]

    def restore(self, name: str) -> None:
        """Puts snapshot `name` back."""
        _result("flow.session.restore", session=self.id, name=name)

    def drop(self, name: str) -> None:
        """Drops snapshot `name`."""
        _result("flow.session.snapshot", session=self.id, name=name, drop=True)

    # -- lifetime ------------------------------------------------------
    def close(self) -> None:
        """Frees the solver and its snapshots."""
        if not self._closed:
            self._closed = True
            _result("flow.session.close", session=self.id)

    def __enter__(self) -> Session:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def __del__(self) -> None:  # pragma: no cover - best effort
        try:
            self.close()
        except Exception:
            pass

    def __repr__(self) -> str:
        kind = "transient" if self.transient else "steady"
        return f"Session({self.id!r}, {self.cells} cells, {kind})"
