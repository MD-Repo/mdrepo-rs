//! The file steps of `mdr-process promote` (#153, #154): move a simulation's
//! iRODS collection and its previews from staging to production, then write
//! the production id into its processed mmCIFs.
//!
//! Each step tells from the files themselves whether it has run, so a rerun
//! after a failure picks up where the last one stopped:
//!
//! - **iRODS**: staging and production collections live in one zone
//!   (`/iplant/home/shared/mdrepo/{staging,prod}/release`), so the move is
//!   `gocmd mv`, a catalog rename: nothing is copied, replicas included.
//!   Only staging's collection there: move it. Only production's: done.
//!   Both: stop, a person has to look.
//! - **Previews**: one media host, sibling directories
//!   (`/home/web/mdrepo/{staging,prod}/MDR...`), the same filesystem; `mv`
//!   over the SSH connection `push_sim_files.py` uses (simulation-processing's
//!   `.env`, `MEDIA_*`), decided the same way.
//! - **mmCIFs**: `full.mmcif` and `minimal.mmcif` carry the MDR id in their
//!   header (`data_`, `_entry.id`, and `entry_id` under `_struct`, `_cell`
//!   and `_symmetry`). Fetched, rewritten, put back, and their md5 and size
//!   updated on the production row. A file already carrying the new id is
//!   not rewritten; its row is brought up to date. `minimal.mmcif` is also
//!   on the media host (`push_sim_files.py`'s `MEDIA_FILES`), so the
//!   rewritten file replaces the copy in the moved preview directory too.

use crate::promote::slug;
use anyhow::{Result, anyhow, bail};
use libmdrepo::common::get_md5;
use log::{debug, info, warn};
use mdr_db::{
    models::{ProcessedFile, ProcessedFileUpdate},
    ops,
};
use std::{fs, path::Path, process::Command};

/// Where each server's released simulations live in iRODS
/// (`push_sim_files.py`)
pub fn irods_collection(server: &str, id: i64) -> String {
    format!("/iplant/home/shared/mdrepo/{server}/release/{}", slug(id))
}

/// The processed-file types whose files carry the MDR id
pub const MMCIF_FILE_TYPES: [&str; 2] =
    ["Processed mmCIF structure", "Minimal mmCIF structure"];

// --------------------------------------------------
/// Where a file or directory is, before a move
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Placement {
    /// On staging only: to be moved
    Staging,
    /// On production only: moved already
    Production,
    /// On both: stop
    Both,
    /// On neither: stop
    Neither,
}

impl Placement {
    pub fn of(on_staging: bool, on_production: bool) -> Self {
        match (on_staging, on_production) {
            (true, false) => Placement::Staging,
            (false, true) => Placement::Production,
            (true, true) => Placement::Both,
            (false, false) => Placement::Neither,
        }
    }
}

// --------------------------------------------------
/// What happened to one thing promote moves or rewrites
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Step {
    Done,
    Already,
    Planned,
}

/// Move a placement-checked thing: `mv` when it is still on staging
fn move_by_placement(
    what: &str,
    placement: Placement,
    dry_run: bool,
    mv: impl FnOnce() -> Result<()>,
) -> Result<Step> {
    match placement {
        Placement::Production => Ok(Step::Already),
        Placement::Staging if dry_run => Ok(Step::Planned),
        Placement::Staging => mv().map(|_| Step::Done),
        Placement::Both => {
            bail!(
                "{what} is on both staging and production; look before promoting again"
            )
        }
        Placement::Neither => bail!("{what} is on neither staging nor production"),
    }
}

// --------------------------------------------------
/// Move the iRODS collection of staging `old` to production `new`
pub fn move_irods(old: i64, new: i64, dry_run: bool) -> Result<Step> {
    let from = irods_collection("staging", old);
    let to = irods_collection("prod", new);
    let placement = Placement::of(irods_exists(&from)?, irods_exists(&to)?);
    let step = move_by_placement(
        &format!("the iRODS collection ({from}, {to})"),
        placement,
        dry_run,
        || gocmd(&["mv", &from, &to]).map(|_| ()),
    )?;
    info!("{}: iRODS {from} -> {to}: {step:?}", slug(old));
    Ok(step)
}

fn irods_exists(path: &str) -> Result<bool> {
    let output = Command::new("gocmd").args(["ls", path]).output()?;
    if output.status.success() {
        return Ok(true);
    }
    let err = String::from_utf8_lossy(&output.stderr);
    if err.contains("is not found") {
        Ok(false)
    } else {
        bail!("gocmd ls {path}: {err}")
    }
}

fn gocmd(args: &[&str]) -> Result<String> {
    let mut cmd = Command::new("gocmd");
    cmd.args(args);
    debug!("Running {cmd:?}");
    let output = cmd.output()?;
    if !output.status.success() {
        bail!("{cmd:?}: {}", String::from_utf8_lossy(&output.stderr));
    }
    Ok(String::from_utf8_lossy(&output.stdout).into_owned())
}

// --------------------------------------------------
/// Run on the media host over SSH with simulation-processing's fabric and
/// `.env` (`MEDIA_HOST`, `MEDIA_PORT`, `MEDIA_USER`, `MEDIA_PASSWORD`), as
/// `push_sim_files.py` connects. `argv`: `state OLD NEW` prints whether
/// staging's and production's preview directories exist; `move OLD NEW`
/// renames the one to the other, refusing to overwrite; `put-mmcif OLD NEW
/// LOCAL` replaces production's `minimal.mmcif` with the local file, through
/// a temporary name, and prints `absent` if production has none.
const MEDIA_PY: &str = r#"
import re, sys, fabric
from dotenv import dotenv_values
action, old, new = sys.argv[1:4]
for slug in (old, new):
    if not re.fullmatch(r"MDR\d{8}", slug):
        sys.exit(f"not an MDR id: {slug}")
env = dotenv_values()
c = fabric.Connection(env["MEDIA_HOST"], port=env["MEDIA_PORT"], user=env["MEDIA_USER"],
                      connect_kwargs={"password": env["MEDIA_PASSWORD"]})
src, dst = f"/home/web/mdrepo/staging/{old}", f"/home/web/mdrepo/prod/{new}"
if action == "state":
    r = c.run(f'for d in {src} {dst}; do test -d "$d" && echo 1 || echo 0; done', hide=True)
    print(" ".join(r.stdout.split()))
elif action == "move":
    c.run(f'test -d {src} && test ! -e {dst} && mv -T {src} {dst}', hide=True)
elif action == "put-mmcif":
    target = f"{dst}/minimal.mmcif"
    if c.run(f'test -f {target}', warn=True, hide=True).ok:
        c.put(sys.argv[4], remote=f"{target}.promote")
        c.run(f'mv -f {target}.promote {target}', hide=True)
        print("put")
    else:
        print("absent")
else:
    sys.exit(f"unknown action {action}")
"#;

/// Run [`MEDIA_PY`] in simulation-processing's uv environment
fn media(script_dir: &Path, uv: &Path, args: &[&str]) -> Result<String> {
    let mut cmd = Command::new(uv);
    cmd.current_dir(script_dir)
        .args(["run", "--quiet", "python", "-c", MEDIA_PY])
        .args(args);
    debug!("Running {uv:?} run python -c MEDIA_PY {args:?}");
    let output = cmd.output()?;
    if !output.status.success() {
        bail!(
            "media host ({}): {}",
            args.join(" "),
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(String::from_utf8_lossy(&output.stdout).trim().to_string())
}

/// Move staging `old`'s preview directory to production `new`
pub fn move_previews(
    script_dir: &Path,
    uv: &Path,
    old: i64,
    new: i64,
    dry_run: bool,
) -> Result<Step> {
    let (o, n) = (slug(old), slug(new));
    let state = media(script_dir, uv, &["state", &o, &n])?;
    let placement = match state.as_str() {
        "1 0" => Placement::Staging,
        "0 1" => Placement::Production,
        "1 1" => Placement::Both,
        "0 0" => Placement::Neither,
        other => bail!("media host state for {o}: '{other}'"),
    };
    let step = move_by_placement(
        &format!("the preview directory ({o}, {n})"),
        placement,
        dry_run,
        || media(script_dir, uv, &["move", &o, &n]).map(|_| ()),
    )?;
    info!("{o}: previews staging/{o} -> prod/{n}: {step:?}");
    Ok(step)
}

// --------------------------------------------------
/// What [`rewrite_mmcif_id`] found
#[derive(Debug, PartialEq)]
pub enum MmcifId {
    /// The text with the old id replaced by the new one
    Rewritten(String),
    /// The file has the new id already
    AlreadyNew,
}

/// Replace the MDR id `old` with `new` in an mmCIF header that
/// `mmcif_writer` wrote: `data_<id>`, `_entry.id`, `_struct.entry_id`, and,
/// when the structure has a box, `_cell.entry_id` and `_symmetry.entry_id`.
/// Anything else is refused rather than guessed at: the id anywhere outside
/// those lines, or a header missing one of the first three.
pub fn rewrite_mmcif_id(text: &str, old: &str, new: &str) -> Result<MmcifId> {
    const KEYS: [&str; 4] = [
        "_entry.id",
        "_struct.entry_id",
        "_cell.entry_id",
        "_symmetry.entry_id",
    ];
    let header = |id: &str| -> Vec<String> {
        let mut lines = vec![format!("data_{id}")];
        lines.extend(KEYS.iter().map(|k| format!("{k} {id}")));
        lines
    };
    let (olds, news) = (header(old), header(new));

    let mut out = String::with_capacity(text.len());
    let mut found = vec![];
    for line in text.split_inclusive('\n') {
        let (body, end) = match line.strip_suffix('\n') {
            Some(b) => (b, "\n"),
            None => (line, ""),
        };
        if let Some(i) = olds.iter().position(|h| h == body) {
            out.push_str(&news[i]);
            out.push_str(end);
            found.push(i);
        } else {
            out.push_str(line);
        }
    }

    if found.is_empty() {
        let has_new = text.lines().next() == Some(news[0].as_str());
        if has_new && !text.contains(old) {
            return Ok(MmcifId::AlreadyNew);
        }
        bail!("no '{}' header line", olds[0]);
    }
    if let Some(missing) = olds
        .iter()
        .take(3)
        .enumerate()
        .find(|(i, _)| !found.contains(i))
    {
        bail!("the header has no '{}'", missing.1);
    }
    let mut sorted = found.clone();
    sorted.sort();
    sorted.dedup();
    if sorted.len() != found.len() {
        bail!("a header line appears twice");
    }
    if out.contains(old) {
        bail!("{old} appears outside the header lines; not rewriting");
    }
    Ok(MmcifId::Rewritten(out))
}

// --------------------------------------------------
/// The processed mmCIFs among a simulation's processed files
pub fn mmcifs(files: &[ProcessedFile]) -> Vec<&ProcessedFile> {
    files
        .iter()
        .filter(|f| MMCIF_FILE_TYPES.contains(&f.file_type.as_str()))
        .collect()
}

/// Write `new`'s id into the processed mmCIFs `files` (rows of either
/// server), which carry `old`'s, read from and put back into `collection`.
/// With `prod`, each row's md5 and size are updated after the file is put
/// back, so `files` must then be production's rows. With `media_host`
/// (simulation-processing's directory and `uv`), the rewritten
/// `minimal.mmcif` also replaces the copy in production's preview
/// directory. A dry run only checks that each file can be rewritten.
#[allow(clippy::too_many_arguments)]
pub fn rewrite_mmcifs(
    mut prod: Option<&mut diesel::PgConnection>,
    media_host: Option<(&Path, &Path)>,
    files: &[&ProcessedFile],
    collection: &str,
    work_dir: &Path,
    old: i64,
    new: i64,
    dry_run: bool,
) -> Result<Vec<(String, Step)>> {
    let dir = work_dir.join(format!("promote-{}", slug(old)));
    fs::create_dir_all(&dir)?;
    let (o, n) = (slug(old), slug(new));
    let mut done = vec![];
    for f in files {
        // MDR.../processed/full.mmcif -> processed/full.mmcif
        let rel = f
            .local_file_path
            .split_once('/')
            .map(|(_, rest)| rest)
            .ok_or_else(|| {
                anyhow!("'{}' has no simulation directory", f.local_file_path)
            })?;
        let irods_path = format!("{collection}/{rel}");
        let local = dir.join(rel.replace('/', "__"));
        if local.exists() {
            fs::remove_file(&local)?;
        }
        gocmd(&[
            "get",
            "--thread_num_per_file",
            "1",
            &irods_path,
            &local.to_string_lossy(),
        ])?;
        let text = fs::read_to_string(&local)?;

        let step = match (rewrite_mmcif_id(&text, &o, &n)?, prod.as_deref_mut()) {
            (_, _) if dry_run => Step::Planned,
            (MmcifId::Rewritten(out), Some(conn)) => {
                fs::write(&local, &out)?;
                gocmd(&[
                    "put",
                    "-f",
                    "--verify_checksum",
                    "--thread_num_per_file",
                    "1",
                    &local.to_string_lossy(),
                    &irods_path,
                ])?;
                update_row(conn, f.id, &local)?;
                put_media_mmcif(media_host, rel, &local, &o, &n)?;
                Step::Done
            }
            (MmcifId::AlreadyNew, Some(conn)) => {
                // Put back by an earlier run, which may have stopped before
                // the row was updated
                update_row(conn, f.id, &local)?;
                // ...or before the media host's copy was replaced
                put_media_mmcif(media_host, rel, &local, &o, &n)?;
                Step::Already
            }
            (_, None) => bail!("rewriting {rel} needs the production database"),
        };
        info!("{o} -> {n}: {rel}: {step:?}");
        done.push((rel.to_string(), step));
        fs::remove_file(&local)?;
    }
    Ok(done)
}

/// Replace production `new`'s `minimal.mmcif` on the media host with
/// `local`, the rewritten file, when `rel` is the minimal mmCIF. Idempotent,
/// so a rerun that finds the iRODS copy rewritten already does it again.
fn put_media_mmcif(
    media_host: Option<(&Path, &Path)>,
    rel: &str,
    local: &Path,
    old: &str,
    new: &str,
) -> Result<()> {
    let Some((script_dir, uv)) = media_host else {
        return Ok(());
    };
    if Path::new(rel).file_name().and_then(|n| n.to_str()) != Some("minimal.mmcif") {
        return Ok(());
    }
    match media(
        script_dir,
        uv,
        &["put-mmcif", old, new, &local.to_string_lossy()],
    )?
    .as_str()
    {
        "put" => info!("{old} -> {new}: media host minimal.mmcif replaced"),
        "absent" => warn!("{old} -> {new}: no minimal.mmcif on the media host"),
        other => bail!("media host put-mmcif for {new}: '{other}'"),
    }
    Ok(())
}

fn update_row(
    prod: &mut diesel::PgConnection,
    file_id: i64,
    local: &Path,
) -> Result<()> {
    let md5 = get_md5(local)?;
    let size = i64::try_from(fs::metadata(local)?.len())?;
    ops::update_processed_file(
        prod,
        file_id,
        ProcessedFileUpdate {
            md5_hash: Some(Some(md5)),
            file_size_bytes: Some(Some(size)),
            ..Default::default()
        },
    )?;
    Ok(())
}

// --------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "data_MDR00004934\n#\n_entry.id MDR00004934\n#\n\
        _struct.entry_id MDR00004934\n_struct.title 'a title'\n#\n\
        _cell.entry_id MDR00004934\n_cell.length_a 67.444\n#\n\
        _symmetry.entry_id MDR00004934\n_symmetry.space_group_name_H-M 'P 1'\n#\n\
        loop_\n_atom_site.id\nATOM 4934 H HW1 . HOH B 2 . ? 37.590 53.790 18.160\n";

    #[test]
    fn rewrites_the_five_header_lines_and_nothing_else() {
        let MmcifId::Rewritten(out) =
            rewrite_mmcif_id(HEADER, "MDR00004934", "MDR00108600").unwrap()
        else {
            panic!("not rewritten");
        };
        assert_eq!(out, HEADER.replace("MDR00004934", "MDR00108600"));
        assert!(out.contains("ATOM 4934 H"));
        assert_eq!(out.len(), HEADER.len());
    }

    #[test]
    fn a_header_without_a_box_has_three_lines() {
        let text = "data_MDR00004934\n#\n_entry.id MDR00004934\n#\n\
            _struct.entry_id MDR00004934\n#\nloop_\n";
        let MmcifId::Rewritten(out) =
            rewrite_mmcif_id(text, "MDR00004934", "MDR00108600").unwrap()
        else {
            panic!("not rewritten");
        };
        assert_eq!(out, text.replace("MDR00004934", "MDR00108600"));
    }

    #[test]
    fn a_rewritten_file_is_already_new() {
        let new = HEADER.replace("MDR00004934", "MDR00108600");
        assert_eq!(
            rewrite_mmcif_id(&new, "MDR00004934", "MDR00108600").unwrap(),
            MmcifId::AlreadyNew
        );
    }

    #[test]
    fn keeps_a_missing_final_newline() {
        let text =
            "data_MDR00004934\n_entry.id MDR00004934\n_struct.entry_id MDR00004934";
        let MmcifId::Rewritten(out) =
            rewrite_mmcif_id(text, "MDR00004934", "MDR00108600").unwrap()
        else {
            panic!("not rewritten");
        };
        assert_eq!(out, text.replace("MDR00004934", "MDR00108600"));
    }

    #[test]
    fn refuses_what_it_does_not_recognize() {
        let cases = [
            // Another simulation's file
            HEADER.replace("MDR00004934", "MDR00000001"),
            // The id somewhere else too
            HEADER.replace("'a title'", "'MDR00004934 window'"),
            // A required line missing
            HEADER.replace("_entry.id MDR00004934\n", ""),
            // Padded differently from what mmcif_writer writes
            HEADER.replace("_entry.id MDR", "_entry.id   MDR"),
            // Twice
            format!("{HEADER}_entry.id MDR00004934\n"),
        ];
        for text in cases {
            assert!(
                rewrite_mmcif_id(&text, "MDR00004934", "MDR00108600").is_err(),
                "{text}"
            );
        }
    }

    #[test]
    fn placement_decides_the_move() {
        let moved = std::cell::Cell::new(0);
        let mv = || {
            moved.set(moved.get() + 1);
            Ok(())
        };
        assert_eq!(
            move_by_placement("x", Placement::Staging, true, mv).unwrap(),
            Step::Planned
        );
        assert_eq!(
            move_by_placement("x", Placement::Production, false, mv).unwrap(),
            Step::Already
        );
        assert!(move_by_placement("x", Placement::Both, false, mv).is_err());
        assert!(move_by_placement("x", Placement::Neither, false, mv).is_err());
        assert_eq!(moved.get(), 0);
        assert_eq!(
            move_by_placement("x", Placement::Staging, false, mv).unwrap(),
            Step::Done
        );
        assert_eq!(moved.get(), 1);
    }

    #[test]
    fn collections_are_siblings() {
        assert_eq!(
            irods_collection("staging", 4934),
            "/iplant/home/shared/mdrepo/staging/release/MDR00004934"
        );
        assert_eq!(
            irods_collection("prod", 108600),
            "/iplant/home/shared/mdrepo/prod/release/MDR00108600"
        );
    }
}
