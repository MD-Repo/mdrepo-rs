//! `mdr-process process` checks an upload against its manifest before doing
//! anything else, and that check refuses a simulation whose files add up to
//! more than 40 GiB (42,949,672,960 bytes), the same limit md-repo-cli applies
//! before uploading.
//!
//! The manifests here list a file that is not on disk, so no test writes a
//! 40 GiB file: the size check sums the manifest's sizes, and the missing
//! file only adds its own "Missing expected file" error.

use anyhow::Result;
use assert_cmd::cargo_bin_cmd;
use std::{fs, path::Path};
use tempfile::tempdir;

const MANIFEST: &str = "mdrepo-submission.completed.json";
const LIMIT: u64 = 42_949_672_960;

/// Write a manifest listing one (absent) file per size in `sizes`.
fn write_manifest(dir: &Path, sizes: &[u64]) {
    let files: Vec<String> = sizes
        .iter()
        .enumerate()
        .map(|(i, size)| {
            format!(r#"{{"irods_path":"f{i}.xtc","size":{size},"md5_hash":"{i:032}"}}"#)
        })
        .collect();
    let json = format!(
        r#"{{"total_filenum":{},"total_filesize":{},"status":"completed","files":[{}]}}"#,
        sizes.len(),
        sizes.iter().sum::<u64>(),
        files.join(",")
    );
    fs::write(dir.join(MANIFEST), json).unwrap();
}

/// Run `mdr-process process` on a manifest of `sizes`; return (success, stderr).
fn process(sizes: &[u64]) -> Result<(bool, String)> {
    let dir = tempdir()?;
    write_manifest(dir.path(), sizes);
    let out = cargo_bin_cmd!("mdr-process")
        .arg("process")
        .arg(dir.path())
        .output()?;
    Ok((out.status.success(), String::from_utf8(out.stderr)?))
}

#[test]
fn over_the_limit_is_refused_with_the_limit_in_bytes() -> Result<()> {
    let (ok, stderr) = process(&[LIMIT + 1])?;
    assert!(!ok);
    assert!(
        stderr.contains("Total file size (42949672961) exceeds limit 42949672960"),
        "{stderr}"
    );
    Ok(())
}

#[test]
fn exactly_at_the_limit_has_no_size_error() -> Result<()> {
    // Still fails (the file is missing), but not on size.
    let (ok, stderr) = process(&[LIMIT])?;
    assert!(!ok);
    assert!(stderr.contains("Missing expected file"), "{stderr}");
    assert!(!stderr.contains("exceeds limit"), "{stderr}");
    Ok(())
}

#[test]
fn forty_billion_bytes_is_no_longer_refused() -> Result<()> {
    // The old limit was 40 * 10^9 bytes.
    let (_, stderr) = process(&[40_000_000_001])?;
    assert!(!stderr.contains("exceeds limit"), "{stderr}");
    Ok(())
}

#[test]
fn several_files_are_summed() -> Result<()> {
    // Each file is well under the limit; together they are over it.
    let (ok, stderr) = process(&[20_000_000_000, 20_000_000_000, 3_000_000_000])?;
    assert!(!ok);
    assert!(stderr.contains("exceeds limit"), "{stderr}");
    Ok(())
}

#[test]
fn several_files_summing_under_the_limit_pass_the_size_check() -> Result<()> {
    let (_, stderr) = process(&[20_000_000_000, 20_000_000_000, 2_949_672_960])?;
    assert!(!stderr.contains("exceeds limit"), "{stderr}");
    Ok(())
}
