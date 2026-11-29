//! `flow.session.*`: the stepping API (D105) as tools.
//!
//! A session keeps a flow solver in memory between calls
//! ([`foehncraft_flow::session::Session`]): open it from a case file,
//! advance it by outer iterations or time steps, read and set cell fields
//! as arrays, keep snapshots in memory and go back to them, close it. The
//! Python class `foehncraft.Session` and an MCP host call these tools; the
//! command line has no use for them (a session lives as long as its
//! process).
//!
//! Sessions belong to the thread that opened them (the solver's device is
//! not shared between threads); another thread gets SES002. They write no
//! files.

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_flow::session::{AdvanceRow, FieldInfo, Session};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::path::PathBuf;

thread_local! {
    static SESSIONS: RefCell<BTreeMap<String, Session>> = const { RefCell::new(BTreeMap::new()) };
    static NEXT: RefCell<usize> = const { RefCell::new(1) };
}

/// Format of the outputs.
pub const FORMAT: &str = "foehn.session";

/// The largest number of iterations or steps of one `advance` call.
pub const MAX_ADVANCE: usize = 100_000;

fn unknown(id: &str) -> anyhow::Error {
    let open: Vec<String> = SESSIONS.with(|s| s.borrow().keys().cloned().collect());
    diag::err(Diagnostic::new(
        diag::SES_UNKNOWN,
        format!(
            "no flow session `{id}` is open on this thread (open: {})",
            if open.is_empty() {
                "none".to_string()
            } else {
                open.join(", ")
            }
        ),
    ))
}

/// Runs `f` on the open session `id`.
fn with<R>(id: &str, f: impl FnOnce(&mut Session) -> Result<R>) -> Result<R> {
    SESSIONS.with(|s| {
        let mut map = s.borrow_mut();
        let Some(sess) = map.get_mut(id) else {
            drop(map);
            return Err(unknown(id));
        };
        f(sess)
    })
}

/// The state of a session as the outputs show it.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SessionState {
    /// `foehn.session`.
    pub format: &'static str,
    /// Session id, as the other calls take it.
    pub session: String,
    /// Number of cells.
    pub cells: usize,
    /// Transient case: `advance` takes time steps.
    pub transient: bool,
    /// Outer iteration (steady) or time step (transient) of the solver.
    pub position: usize,
    /// Time of the current level in s (transient).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<f64>,
    /// Time step of `advance` in s (transient).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time_step: Option<f64>,
    /// Iterations or steps done since the session was opened.
    pub done: usize,
}

fn state(id: &str, s: &Session) -> SessionState {
    SessionState {
        format: FORMAT,
        session: id.into(),
        cells: s.cells(),
        transient: s.transient(),
        position: s.position(),
        time: s.time(),
        time_step: s.time_step(),
        done: s.done(),
    }
}

/// Input of `flow.session.open`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OpenInput {
    /// Flow case file (TOML).
    pub case: PathBuf,
    /// Case keys to override, `key=value` with a TOML value, in order (D62).
    #[serde(default)]
    pub set: Vec<String>,
    /// CPU threads (overrides `run.threads`).
    #[serde(default)]
    pub threads: Option<usize>,
    /// Where the solver runs: cpu or cuda (overrides `run.backend`).
    #[serde(default)]
    pub backend: Option<String>,
}

/// Output of `flow.session.open` and `flow.session.info`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct InfoOutput {
    /// The session.
    #[serde(flatten)]
    pub state: SessionState,
    /// The fields `get` reads and `set` sets.
    pub fields: Vec<FieldInfo>,
    /// The snapshots in memory.
    pub snapshots: Vec<SnapshotInfo>,
}

/// One snapshot of a session.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SnapshotInfo {
    /// Name.
    pub name: String,
    /// Outer iteration or time step it was taken at.
    pub position: usize,
    /// Memory it holds (bytes, about).
    pub bytes: usize,
}

fn info(id: &str, s: &mut Session) -> Result<InfoOutput> {
    Ok(InfoOutput {
        state: state(id, s),
        fields: s.fields()?,
        snapshots: s
            .snapshots()
            .into_iter()
            .map(|(name, position, bytes)| SnapshotInfo {
                name,
                position,
                bytes,
            })
            .collect(),
    })
}

/// `flow.session.open`.
pub struct Open;

impl Tool for Open {
    const ID: &'static str = "flow.session.open";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Open a flow session (D105): build the solver of a case once and keep it in memory for `advance`, `get`, `set`, `snapshot` and `restore`; writes no files.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = OpenInput;
    type Output = InfoOutput;

    fn call(a: OpenInput, ctx: &mut Ctx<'_>) -> Result<InfoOutput> {
        let mut case = foehncraft_flow::engine::load(&a.case, &a.set, &ctx.roots)?;
        if let Some(t) = a.threads {
            case.run.threads = Some(t);
        }
        if let Some(b) = a.backend {
            case.run.backend = b;
        }
        let mut lines = Vec::new();
        let mut sess = Session::open(&case, &mut |l: &str| lines.push(l.to_string()))?;
        for l in &lines {
            ctx.line(l);
        }
        let id = NEXT.with(|n| {
            let mut n = n.borrow_mut();
            let id = format!("s{}", *n);
            *n += 1;
            id
        });
        let out = info(&id, &mut sess)?;
        SESSIONS.with(|s| s.borrow_mut().insert(id, sess));
        Ok(out)
    }
}

/// Input of the calls that name a session only.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SessionInput {
    /// Session id (from `flow.session.open`).
    pub session: String,
}

/// `flow.session.info`.
pub struct Info;

impl Tool for Info {
    const ID: &'static str = "flow.session.info";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str =
        "The state of a flow session: position, time, its fields and its snapshots.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = SessionInput;
    type Output = InfoOutput;

    fn call(a: SessionInput, _ctx: &mut Ctx<'_>) -> Result<InfoOutput> {
        with(&a.session, |s| info(&a.session, s))
    }
}

/// Input of `flow.session.advance`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AdvanceInput {
    /// Session id.
    pub session: String,
    /// Outer iterations (steady) or time steps (transient), at most 100000.
    #[serde(default = "one")]
    pub n: usize,
    /// Time step in s (transient; default the case's `time.time_step`).
    #[serde(default)]
    pub dt: Option<f64>,
}

fn one() -> usize {
    1
}

/// Output of `flow.session.advance`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct AdvanceOutput {
    /// The session after the call.
    #[serde(flatten)]
    pub state: SessionState,
    /// One row per outer iteration or time step.
    pub rows: Vec<AdvanceRow>,
}

/// `flow.session.advance`.
pub struct Advance;

impl Tool for Advance {
    const ID: &'static str = "flow.session.advance";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Advance a flow session by n outer iterations (steady) or n time steps (transient); returns the residuals of each.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = AdvanceInput;
    type Output = AdvanceOutput;

    fn call(a: AdvanceInput, ctx: &mut Ctx<'_>) -> Result<AdvanceOutput> {
        if a.n > MAX_ADVANCE {
            return Err(diag::err(Diagnostic::new(
                diag::TOOL_INPUT,
                format!("n = {} is above the limit of {MAX_ADVANCE} per call", a.n),
            )));
        }
        let (st, rows) = with(&a.session, |s| {
            let rows = s.advance(a.n, a.dt)?;
            Ok((state(&a.session, s), rows))
        })?;
        if let Some(r) = rows.last() {
            ctx.line(&format!(
                "{}: {} {} to {}, continuity {:.3e}",
                a.session,
                rows.len(),
                if st.transient { "steps" } else { "iterations" },
                r.n,
                r.continuity
            ));
        }
        Ok(AdvanceOutput { state: st, rows })
    }
}

/// Input of `flow.session.get`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GetInput {
    /// Session id.
    pub session: String,
    /// The fields (none: every field of `flow.session.info`).
    #[serde(default)]
    pub fields: Vec<String>,
}

/// Output of `flow.session.get`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct GetOutput {
    /// The session.
    #[serde(flatten)]
    pub state: SessionState,
    /// One value per cell for each field, in the cell order of the mesh.
    pub fields: BTreeMap<String, Vec<f64>>,
}

/// `flow.session.get`.
pub struct Get;

impl Tool for Get {
    const ID: &'static str = "flow.session.get";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Read cell fields of a flow session as arrays (velocity, pressure, turbulence, scalars, cell centres and volumes).";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = GetInput;
    type Output = GetOutput;

    fn call(a: GetInput, _ctx: &mut Ctx<'_>) -> Result<GetOutput> {
        with(&a.session, |s| {
            Ok(GetOutput {
                fields: s.get(&a.fields)?,
                state: state(&a.session, s),
            })
        })
    }
}

/// Input of `flow.session.set`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SetInput {
    /// Session id.
    pub session: String,
    /// One value per cell for each field to set.
    pub fields: BTreeMap<String, Vec<f64>>,
}

/// Output of `flow.session.set`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SetOutput {
    /// The session.
    #[serde(flatten)]
    pub state: SessionState,
    /// The fields set.
    pub set: Vec<String>,
}

/// `flow.session.set`.
pub struct Set;

impl Tool for Set {
    const ID: &'static str = "flow.session.set";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Set cell fields of a flow session from arrays (a start from a surrogate's state); a new velocity gets the face fluxes of its interpolation.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = SetInput;
    type Output = SetOutput;

    fn call(a: SetInput, _ctx: &mut Ctx<'_>) -> Result<SetOutput> {
        with(&a.session, |s| {
            Ok(SetOutput {
                set: s.set(&a.fields)?,
                state: state(&a.session, s),
            })
        })
    }
}

/// Input of `flow.session.snapshot` and `flow.session.restore`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SnapshotInput {
    /// Session id.
    pub session: String,
    /// Snapshot name.
    pub name: String,
    /// `flow.session.snapshot` only: drop the snapshot instead of taking it.
    #[serde(default)]
    pub drop: bool,
}

/// Output of `flow.session.snapshot` and `flow.session.restore`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SnapshotOutput {
    /// The session.
    #[serde(flatten)]
    pub state: SessionState,
    /// The snapshots in memory after the call.
    pub snapshots: Vec<SnapshotInfo>,
}

fn snapshot_output(id: &str, s: &Session) -> SnapshotOutput {
    SnapshotOutput {
        state: state(id, s),
        snapshots: s
            .snapshots()
            .into_iter()
            .map(|(name, position, bytes)| SnapshotInfo {
                name,
                position,
                bytes,
            })
            .collect(),
    }
}

/// `flow.session.snapshot`.
pub struct Snapshot;

impl Tool for Snapshot {
    const ID: &'static str = "flow.session.snapshot";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Keep the whole state of a flow session in memory under a name (what a restart file holds), or drop a snapshot.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = SnapshotInput;
    type Output = SnapshotOutput;

    fn call(a: SnapshotInput, _ctx: &mut Ctx<'_>) -> Result<SnapshotOutput> {
        with(&a.session, |s| {
            if a.drop {
                if !s.drop_snapshot(&a.name) {
                    s.restore(&a.name)?; // the SES004 error with the names
                }
            } else {
                s.snapshot(&a.name)?;
            }
            Ok(snapshot_output(&a.session, s))
        })
    }
}

/// `flow.session.restore`.
pub struct Restore;

impl Tool for Restore {
    const ID: &'static str = "flow.session.restore";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Put a snapshot of a flow session back; advancing from it again gives bit-identical fields.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = SnapshotInput;
    type Output = SnapshotOutput;

    fn call(a: SnapshotInput, _ctx: &mut Ctx<'_>) -> Result<SnapshotOutput> {
        with(&a.session, |s| {
            s.restore(&a.name)?;
            Ok(snapshot_output(&a.session, s))
        })
    }
}

/// Output of `flow.session.close`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct CloseOutput {
    /// `foehn.session`.
    pub format: &'static str,
    /// The session closed.
    pub session: String,
    /// The sessions still open on this thread.
    pub open: Vec<String>,
}

/// `flow.session.close`.
pub struct Close;

impl Tool for Close {
    const ID: &'static str = "flow.session.close";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Close a flow session and free its solver and snapshots.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = SessionInput;
    type Output = CloseOutput;

    fn call(a: SessionInput, _ctx: &mut Ctx<'_>) -> Result<CloseOutput> {
        let removed = SESSIONS.with(|s| s.borrow_mut().remove(&a.session));
        if removed.is_none() {
            return Err(unknown(&a.session));
        }
        Ok(CloseOutput {
            format: FORMAT,
            session: a.session,
            open: SESSIONS.with(|s| s.borrow().keys().cloned().collect()),
        })
    }
}

/// Output of `flow.session.list`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ListOutput {
    /// `foehn.session`.
    pub format: &'static str,
    /// The sessions open on this thread.
    pub sessions: Vec<SessionState>,
}

/// `flow.session.list`.
pub struct List;

impl Tool for List {
    const ID: &'static str = "flow.session.list";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "The flow sessions open on this thread.";
    const CATEGORY: Category = Category::Flow;
    const ACTION: Action = Action::Read;
    type Input = crate::NoInput;
    type Output = ListOutput;

    fn call(_a: crate::NoInput, _ctx: &mut Ctx<'_>) -> Result<ListOutput> {
        Ok(ListOutput {
            format: FORMAT,
            sessions: SESSIONS.with(|s| {
                s.borrow()
                    .iter()
                    .map(|(id, sess)| state(id, sess))
                    .collect()
            }),
        })
    }
}
