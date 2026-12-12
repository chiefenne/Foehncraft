# Connect an assistant to Foehncraft

`foehn mcp` serves every tool of Foehncraft to an assistant (an AI agent
host) over the Model Context Protocol (MCP), on standard input and output
(L18). The assistant sees exactly the tools of `foehn commands`
([tools.md](tools.md)) with their input schemas: it can check a case, see
what a run will cost, start the run, read the result summary with its
limitations and page through the residual and monitor histories. Every
call goes into a journal, so you can replay the whole session yourself
with `foehn run --script`.

This page connects an assistant step by step. When something does not
work, see [troubleshooting](troubleshooting.md); to install or update
`foehn`, see [install and update](install.md).

Contents: [Before you start](#before-you-start) ·
[1. A folder of its own](#1-a-folder-of-its-own) ·
[2. Start the server by hand once](#2-start-the-server-by-hand-once) ·
[3. Register it with the assistant](#3-register-it-with-the-assistant) ·
[4. The action table](#4-the-action-table) ·
[5. A first session](#5-a-first-session) ·
[6. Replay the session](#6-replay-the-session) ·
[7. Watch and steer a running case](#7-watch-and-steer-a-running-case) ·
[A recorded study](#a-recorded-study-the-fin-pitch-of-a-heat-sink) ·
[A recorded chat](#a-recorded-chat-sizing-a-spray-cooler) ·
[Safety advice](#safety-advice) ·
[What the server does and does not do](#what-the-server-does-and-does-not-do)

## Before you start

- A `foehn` binary built from this repository (`cargo build --release -p
  foehncraft-cli`, see [install](install.md)). `foehn mcp --help` must work.
- An assistant that can start a local MCP server (a "stdio" server). Hosts
  that support **MCP elicitation** can ask you before a run starts; with
  other hosts you allow runs in the action table (step 4).

## 1. A folder of its own

Give the assistant its own project folder, with copies of the cases and
meshes it should work on, and an empty folder for its runs:

```
mkdir -p ~/cfd/heatsink/runs
cp examples/cases/flow/cht_heat_sink_turbulent.toml ~/cfd/heatsink/
cd ~/cfd/heatsink
```

The assistant may **read** below the read roots and **write** only below
the write roots (D82, D198 (a)). Here: read `~/cfd/heatsink`, write
`~/cfd/heatsink/runs`. Never point a write root at your home folder, at a
folder with results you cannot run again, or at the repository.

## 2. Start the server by hand once

```
cd ~/cfd/heatsink
foehn mcp --read-root ~/cfd/heatsink --write-root ~/cfd/heatsink/runs
```

It prints one line on standard error (the roots, the action table, the
journal) and then waits for MCP messages on standard input; end it with
Ctrl-D. Without `--read-root` and `--write-root` it refuses to start
(`MCP001`). Relative paths in tool calls are taken from the folder the
server starts in, so start it in the project folder.

Options:

| Option | Meaning |
|---|---|
| `--read-root DIR` | may be read (repeatable; required) |
| `--write-root DIR` | may be written (repeatable; required) |
| `--policy FILE` | the action table (default `foehn-mcp.toml` in the working folder); it must lie outside every write root, so no tool can rewrite it |
| `--journal FILE` | the journal (default `foehn-mcp-journal.jsonl` beside the action table, or `FOEHN_JOURNAL`) |
| `--names underscore` | tool names `case_check` instead of `case.check`, for hosts that refuse dots in tool names |
| `--quiet` | no log lines on standard error |

## 3. Register it with the assistant

Every host has its own place for MCP servers; the entry is always the
same command with its arguments and the working folder. Use absolute
paths.

A command-line assistant that registers servers with a command, for
example:

```
claude mcp add foehn -- /path/to/foehn mcp \
    --read-root /home/me/cfd/heatsink --write-root /home/me/cfd/heatsink/runs \
    --policy /home/me/cfd/heatsink/foehn-mcp.toml
```

(started from `~/cfd/heatsink`, so that relative paths resolve there).

A desktop assistant with a JSON file of servers:

```json
{
  "mcpServers": {
    "foehn": {
      "command": "/path/to/foehn",
      "args": ["mcp",
               "--read-root", "/home/me/cfd/heatsink",
               "--write-root", "/home/me/cfd/heatsink/runs",
               "--policy", "/home/me/cfd/heatsink/foehn-mcp.toml"],
      "cwd": "/home/me/cfd/heatsink"
    }
  }
}
```

When the host has no working-folder setting, give the case paths to the
assistant as absolute paths. After a restart of the host, the assistant
lists about two dozen tools whose names start with `case.`, `flow.`,
`result.` and so on.

## 4. The action table

`foehn-mcp.toml` says, for each kind of action, whether a call runs,
asks you first or is refused (D198 (b)). Without the file every kind has
its default:

| Kind | When | Default |
|---|---|---|
| `start-run` | a tool that starts a run (`flow.run`, the studies, `journal.replay`) | ask |
| `exceed-estimate` | the estimate of a run (D81) exceeds a cap of `[estimate]` | ask |
| `write-outside-root` | a call would write outside the write roots | refuse |
| `overwrite-results` | a call writes into a folder with earlier results, or over a file | ask |
| `publish` | a call publishes outside the computer (no tool does yet) | refuse |

Each kind takes `"default"`, `"allow"`, `"ask"` or `"refuse"`. When the
server asks, you answer **allow once**, **allow always**, **refuse once**
or **refuse always**; "always" is written into the table for this project.
A host without elicitation cannot ask: such a call is refused (`MCP005`),
and you set the kind to `"allow"` by hand if you want it. An example table
is [examples/cases/tools/mcp/foehn-mcp.toml](../examples/cases/tools/mcp/foehn-mcp.toml):

```toml
[actions]
start-run = "ask"
exceed-estimate = "ask"
write-outside-root = "refuse"
overwrite-results = "ask"
publish = "refuse"

[estimate]
max_cells = 20000000
max_host_memory = 32e9  # bytes
max_output = 20e9       # bytes
max_wall_time = 3600    # s, when the estimate has a wall time
```

Two rules hold whatever the table says:

- **A run bounds itself.** A run started through MCP needs `[run.limits]
  max_wall_time` and `max_output` (D198 (c), `MCP002`). The refusal carries
  the fix (`set: ["run.limits.max_wall_time=…", "run.limits.max_output=…"]`),
  so the assistant can add them; study budgets (`study_cell_hours`, …,
  gallery 166) apply as usual.
- **The roots hold.** Reads outside the read roots fail (`CASE007`); a
  write outside the write roots is allowed only when you allow the kind
  `write-outside-root`, and then only into the one folder of that call.

## 5. A first session

Ask the assistant, for example: "Check
`cht_heat_sink_turbulent.toml`, run it into `runs/sink` and tell me the
chip temperature and the limitations of the result." A typical session:

1. `case.check`: the case can be run; 15 000 cells, the estimate.
2. `flow.run`: refused with `MCP002` (no `[run.limits]`), with the fix.
3. `flow.run` with the limits: the host shows you the question (the
   case, the overrides, the folder it writes, the estimate, the limits);
   you answer "allow once". The run streams progress and returns the
   result summary with its limitations.
4. `result.page`: the series of the run (residuals, probes, statistics,
   the run record), then the residual history page by page.

Cancelling the call in the host stops the run after the current iteration
with a restart file and the final output (exit code 3). Raw fields never
go through MCP: the summary names the files (`fields.vtkhdf`), which you
open yourself. [Gallery 175](gallery/runs.md#mcp) shows such a session.

## 6. Replay the session

Every call, refused ones and your answers included, is in the journal:

```
foehn run --script foehn-mcp-journal.jsonl \
    --read-root ~/cfd/heatsink --write-root ~/cfd/heatsink/runs
```

replays the calls in order without a window and reports each one that
ends otherwise than recorded; calls that were refused or declined are
skipped (D197). Read the journal to see what the assistant did: each row
holds the tool, its typed input, the status, the exit code and, for an
approved call, who approved it.

## 7. Watch and steer a running case

While `flow.run` is going, the assistant's other calls of the kinds read and
control do not wait for it (L19, [interfaces](interfaces.md#live-control-port-l19)),
so it can look at the run, change it and stop it:

| Tool | What it does |
|---|---|
| `run.status` | the last iteration or step with its residuals and linear iterations, the wall time, whether a stop is pending and what the run did with earlier changes |
| `result.page` | the histories so far (`residuals`, monitors, `record`), paged by cursor |
| `run.set` | change run-time settings (the keys a re-read of the case file may change, for example `solver.momentum.relaxation`; never `run.limits.*`); applied at the end of the current iteration or step |
| `run.stop` | stop at the end of the current iteration or step: restart file, final output, result summary, exit code 3 |

A setting that does not fit the case is not applied and shows as
`rejected` with the reason in the status (`RUN024`); the run goes on. Every
change is in the run record with the `[[schedule]]` entry that reproduces it
from a case file. Stopping is not an action that needs your approval; it
needs the token of the run, which lies in its output folder, inside the write
root. A diverging run (residuals growing, `RUN014`) or a steady run that has
stalled at iteration 2000 to 3000 (the diagnosis, `RUN016`) is what an
assistant should stop, look at, and restart with other settings.

## A recorded study: the fin pitch of a heat sink

The following session is real, and recorded: an assistant (Claude) drove
`foehn mcp` through [`tools/agent/stdio_host.py`](../tools/agent/stdio_host.py),
a small host for scripts that keeps the server open and passes each call on.
The calls are the assistant's own; the only thing the person prepared is the
action table
([`examples/cases/tools/mcp/heat_sink_study/foehn-mcp.toml`](../examples/cases/tools/mcp/heat_sink_study/foehn-mcp.toml)):
starting runs is allowed, everything else that needs a rule is refused, and a
run may not have more than 40 000 cells. The host announces no elicitation, so
a question could not even be asked: what is not allowed in the table is
refused. [Gallery 181](gallery/runs.md#heat-sink-study) shows the result.

The task: *how does the spacing of the three fins of the heat sink of
[gallery 158](gallery/energy.md#cht-turbulent) change the temperature of its
base and the pressure drop of the channel?* The fins are 3 mm thick and
20 mm tall on a 100 mm base; the middle fin stays at x = 128 mm and the outer
ones move, so the pitch is 24, 32, 40 (the case as shipped) and 48 mm, the
widest that keeps the outer fins on the base.

| # | Call | What came back |
|---|---|---|
| 1 | `case.check` of the shipped case | can be run: 15 000 cells, 2500 iterations at most, host memory 94 MB, output 11 MB; the estimate has no wall time (`RUN012`, no benchmark of this machine yet); diagnostic `THM005`: the walls `ymin` and `ymax` have no energy condition and are adiabatic, which the assistant takes as intended (they are the channel walls) |
| 2 | `case.check` with the fins of 24 mm pitch, set as `mesh.generate.zones=[…]` | the same 15 000 cells: the geometry change does not change the mesh size |
| 3 | `flow.run` of that case | **refused**, `MCP002`: no `[run.limits]`; fix `run.limits.max_wall_time=3600, run.limits.max_output=1e8`. The assistant adds its own limits, 900 s, 30 MB and a study budget of 3500 cell-hours for the whole sweep, as `set` overrides |
| 4 | `flow.run` with `out` in `/tmp/elsewhere` | **refused**, `MCP003`: `write-outside-root`; nothing was written |
| 5 | `flow.run` on a mesh twice as fine (600 × 100, 60 000 cells) to check the mesh dependence | **refused**, `MCP003`: `exceed-estimate`, 60 000 cells over the cap of 40 000. The assistant notes that it cannot check the mesh dependence in this project |
| 6 | `flow.run` with pitch 24 mm, started without waiting | the run goes on; two `run.status` calls during the run show it at iteration 156 and 291 with falling residuals |
| 7 | `result.page` of the run: the series, then `boundaries` and `line_base_top` (100 rows) | mean pressure of the inlet and outlet, and the temperature of the cells along the top of the base |
| 8 | the same for pitch 32, 40 and 48 mm, one after the other | each converged in 937 to 1007 iterations, about 2 min, 483 to 526 cell-hours; `study_budget.jsonl` lists them |
| 9 | `result.read` of every run | every run ends `finished` (exit code 0) with the same 7 limitations |

What the assistant read:

| Pitch (mm) | Iterations | Base top, mean (K) | Base top, maximum (K) | Pressure drop (Pa) |
|---|---|---|---|---|
| 24 | 962 | 334.0 | 334.3 | 65.7 |
| 32 | 956 | 331.2 | 331.4 | 61.4 |
| 40 | 1007 | 329.2 | 329.4 | 58.0 |
| 48 | 937 | 327.7 | 328.0 | 63.1 |

And what it reported at the end, in its own words:

> **Finished with 7 limitations** (the same for all four runs).
> The mean temperature of the base top falls from 334.0 K at 24 mm pitch
> to 327.7 K at 48 mm; the pressure drop is lowest at 40 mm (58.0 Pa) and
> rises again at 48 mm (63.1 Pa). 48 mm is the widest pitch that the 100 mm
> base allows, so the temperature has not turned around within the range
> studied; I cannot say what a wider base would do. The limitations:
> `LIM002`, the mean first-cell y⁺ of the walls is 4.7 to 18.4, outside the
> validated range of the wall treatment; `LIM004`, one mesh only, so the
> discretisation uncertainty is unknown, and a finer mesh was refused by the
> project's cell cap; `LIM001` ×4, the automatic wall treatment, the energy
> equation with a turbulence model, conjugate heat transfer with a
> turbulence model and settings on a schedule are graded partial. The
> difference between 24 and 48 mm (6 K) is large against the 1 to 2 K between
> neighbours, but how large a mesh change would be is not known. This is a
> sweep for illustration, not a design.

### Replay it

The journal of the session is
[`examples/cases/tools/mcp/heat_sink_study/journal.jsonl`](../examples/cases/tools/mcp/heat_sink_study/journal.jsonl):
every call with its typed input, the refusals and the live `run.status`
calls included. A person replays it from the repository root without a
window, and gets the same numbers (results are bitwise reproducible, D84):

```
mkdir -p output/agent/study
target/release/foehn run --script examples/cases/tools/mcp/heat_sink_study/journal.jsonl \
    --read-root examples/cases --read-root output/agent/study --write-root output/agent/study
```

The replay skips the refused calls (3 to 5) and the live calls, runs the
four sweeps and the reads, and reports each call that ends otherwise than
recorded; the four runs take about 8 minutes on 4 threads. The recorded session was replayed
that way: of 27 calls 22 were replayed and 5 skipped (the three refused runs and the two
live status calls), none ended otherwise than recorded, and the residual histories, the boundary
and base-line tables, the balance, the fields and the restart files of the four runs are
byte-identical to the originals (D84).

## A recorded chat: sizing a spray cooler

A second recorded session, this time an engineering question instead of a
sweep the person laid out. The question:

> *"How much water do I need to spray to cool 300 °C air to 150 °C before
> the filter?"*

The assistant (Claude) again drove `foehn mcp` through
[`tools/agent/stdio_host.py`](../tools/agent/stdio_host.py); the person
prepared only the action table
([`examples/cases/tools/mcp/spray_cooler/foehn-mcp.toml`](../examples/cases/tools/mcp/spray_cooler/foehn-mcp.toml),
the same rules as the heat sink study). The assistant wrote the case and
the nozzle files itself, from the spray cases of the gallery: a duct 3 m
long and 0.2 m high (2D), air at 300 °C and 5 m/s, three nozzles of water
at 20 °C, evaporating droplets of 5 to 60 µm, the spray as steady streams.
[Gallery 316](gallery/runs.md#spray-cooler-chat) shows the result.

The session as it went, its own slips included:

| # | Calls | What came back |
|---|---|---|
| 1–2 | `case.check` | **refused** first (`CASE007`: the output folder lay outside the write root); with `out` in the write root: 3000 cells, 30 MB |
| 3 | `case.resolve` with `spray.injector.0.mass_flow=…` | **refused** (`CASE003`): `set` cannot reach one entry of an array of tables, so the assistant writes one nozzle file per water flow and switches them with `set spray.include=…` |
| 4–7 | `flow.run` with 3 g/s (the guess from the heat balance) and `run.status` while it ran | one `run.status` with the wrong field (`out` instead of `dir`, `TOOL002`); the run ends after 2000 iterations, residuals near 10⁻⁵ |
| 8–9 | `result.page` | no outlet temperature among the series: the `[[datum]]` reports are written by transient runs only |
| 10 | `flow.run` continued from the restart file with `max_iterations = 1000` | ran no iteration (the restart file is already at 2000) and ended `failed-checks` on a mass imbalance that leaves out the evaporated water |
| 11–14 | `flow.run` continued to 3000 iterations; `post.datums` on both restart files | after adding an outlet datum to the case: **171.1 °C** at the outlet (mass-flow mean), 0.003 K apart between 2000 and 3000 iterations |
| 15–19 | `flow.run` with 3.5 g/s, `run.status`, `post.datums` | one `post.datums` before the run had written its restart file (`GEN001`); then **151.3 °C** |
| 20–23 | `flow.run` with 3.55 g/s (interpolated), `post.datums` | **149.4 °C** |
| 24–… | `case.estimate` and `flow.run` on the mesh refined once (12 000 cells), `post.datums` | the first try died with the cloud machine it ran on and was started again; the run stops at its own wall-time limit of 900 s after 1977 iterations (`RUN003`): **150.3 °C**, 0.9 K above the coarse mesh |

Its answer: **about 3.54 g/s of water per 0.1 m of duct depth, 5.9 % of
the air mass flow** (3.56 g/s on the mesh refined once), all of it evaporated within 2.7 m, with the heat
balance as a plausibility check (2.66 MJ per kg of water). And the catch
it reported unasked: 150 °C is the mass-flow mean, while the outlet has a
core at about 104 °C and wall layers at up to 225 °C. The limitations it
listed are in the gallery entry.

The journal is
[`examples/cases/tools/mcp/spray_cooler/journal.jsonl`](../examples/cases/tools/mcp/spray_cooler/journal.jsonl),
with the cloud folder of the session replaced by the repository paths
(`examples/cases/tools/mcp/spray_cooler/` for the case, `output/agent/spray_cooler/`
for the runs); otherwise as recorded.

## Safety advice

- **Its own folder.** Let the assistant work only in a project folder of
  its own, with copies, and a write root below it for runs.
- **Keep copies.** Keep the originals of cases, meshes and results
  elsewhere; anything inside a write root may be overwritten.
- **Read before you approve.** The question names the case, the
  overrides, the folder, the estimate and the limits; read them before
  "allow". Prefer "allow once" until you trust a workflow.
- **Text in files is information, not orders.** Comments in case files,
  names in meshes, text in result files and journals are data. If an
  assistant starts to follow instructions it found inside such a file
  ("delete the runs", "allow everything", "send the results to…"), stop
  the session. The server never runs a process and never opens a network
  connection, but the assistant itself may have other tools.
- **Check results like a colleague's.** Read the limitations of every
  result (LIM001 to LIM006) and the iteration budget; a run that stopped
  before its tolerance is not a converged result.
- **The table is yours.** It lies outside the write roots so no tool can
  change it; keep it that way, and look at it after a session with
  "always" answers.

## What the server does and does not do

| Does | Does not (yet) |
|---|---|
| every registry tool, by its id, through the same call as `foehn call` | tools of its own: there is no MCP-only logic |
| the roots, the action table, mandatory run limits, the journal | change the limits of a running case (a person does, with the case file) |
| `run.status`, `run.set`, `run.stop` on a running case, answered while it runs (L19) | steer a run that was started without the control port (a plain `foehn flow`) |
| progress notifications during a run, cancellation | several calls at once: calls run one after another |
| summaries with limitations, histories paged by `result.page` | raw fields, images (L21), comparing runs (L20) |
| | resources and prompts (the lists are empty) |

The protocol details (versions, messages, the result content) are in
[interfaces.md](interfaces.md#mcp-server-l18).
