//! Atomic, crash-safe snapshot file I/O with optional backup rotation.
//!
//! # Safety Guarantee
//!
//! [`save_snapshot`] never writes directly over an existing checkpoint file:
//! 1. Validates and serializes the entire envelope in memory first. If
//!    validation fails, the filesystem is untouched.
//! 2. Creates a unique sibling temporary file in the destination directory,
//!    writes all bytes, and calls `sync_all()`.
//! 3. Under [`WritePolicy::CreateNew`], refuses to overwrite an existing file
//!    with [`StorageError::SnapshotAlreadyExists`].
//! 4. Under [`WritePolicy::OverwriteWithBackup`], when the destination already
//!    exists, copies it to a sibling temporary backup file, calls `sync_all()`,
//!    and atomically renames that copy to [`backup_path_for`] (`<path>.bak`)
//!    *before* renaming the new snapshot into place — so the destination path
//!    is never absent or partially written at any moment.
//! 5. Cleans up any leftover temporary file on error via an RAII guard.

use std::{
    ffi::OsString,
    fs::{self, File, OpenOptions},
    io::Write,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

use crate::{SnapshotEnvelopeV1, StorageError, parse_and_verify_snapshot};

static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Policy controlling behavior when the snapshot destination already exists.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum WritePolicy {
    /// Fail with [`StorageError::SnapshotAlreadyExists`] if the target exists.
    CreateNew,
    /// Atomically copy the existing target to `<path>.bak` before replacing it.
    OverwriteWithBackup,
    /// Atomically replace the existing target without keeping a `.bak` copy.
    Overwrite,
}

/// Summary returned after successfully writing a snapshot file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WriteOutcome {
    /// Final snapshot path written.
    pub path: PathBuf,
    /// Path of the backup created prior to overwrite, if any.
    pub backup_path: Option<PathBuf>,
    /// Number of bytes written to `path`.
    pub bytes_written: usize,
    /// Verified lowercase hex SHA-256 of the stored snapshot payload.
    pub payload_sha256: String,
}

/// Returns the deterministic backup path associated with `path` by appending
/// `.bak` to its filename (e.g., `snap.json` → `snap.json.bak`).
#[must_use]
pub fn backup_path_for(path: &Path) -> PathBuf {
    let mut os: OsString = path.as_os_str().to_os_string();
    os.push(".bak");
    PathBuf::from(os)
}

struct TempFileGuard {
    path: PathBuf,
    armed: bool,
}

impl TempFileGuard {
    fn new(path: PathBuf) -> Self {
        Self { path, armed: true }
    }

    fn path(&self) -> &Path {
        &self.path
    }

    fn disarm(&mut self) {
        self.armed = false;
    }
}

impl Drop for TempFileGuard {
    fn drop(&mut self) {
        if self.armed {
            let _ = fs::remove_file(&self.path);
        }
    }
}

/// Atomically writes `bytes` to `path` using a unique sibling temporary file,
/// `sync_all()`, optional `.bak` backup rotation under
/// [`WritePolicy::OverwriteWithBackup`], and `hard_link`/`rename` replacement.
///
/// Returns `Ok(Some(backup_path))` when a backup copy was created, or
/// `Ok(None)` otherwise.
pub fn write_bytes_atomic(
    path: &Path,
    bytes: &[u8],
    policy: WritePolicy,
) -> Result<Option<PathBuf>, StorageError> {
    let file_name = path
        .file_name()
        .and_then(|n| n.to_str())
        .filter(|n| !n.is_empty())
        .ok_or_else(|| StorageError::InvalidPath {
            path: path.display().to_string(),
        })?;
    let parent = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };

    let target_meta = match fs::symlink_metadata(path) {
        Ok(m) => {
            if m.is_dir() {
                return Err(StorageError::InvalidSnapshotPayload(format!(
                    "destination `{}` is a directory",
                    path.display()
                )));
            }
            if policy == WritePolicy::CreateNew {
                return Err(StorageError::SnapshotAlreadyExists {
                    path: path.display().to_string(),
                });
            }
            Some(m)
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => return Err(StorageError::io("stat", path, e)),
    };

    let mut tmp = create_and_write_sibling_temp(parent, file_name, "tmp", bytes)?;

    let backup_path = if target_meta.is_some() && policy == WritePolicy::OverwriteWithBackup {
        let existing_bytes =
            fs::read(path).map_err(|e| StorageError::io("read for backup", path, e))?;
        let mut bak_tmp =
            create_and_write_sibling_temp(parent, file_name, "bak.tmp", &existing_bytes)?;
        let bak_dest = backup_path_for(path);
        fs::rename(bak_tmp.path(), &bak_dest)
            .map_err(|e| StorageError::io("rename backup", &bak_dest, e))?;
        bak_tmp.disarm();
        sync_dir_best_effort(parent)?;
        Some(bak_dest)
    } else {
        None
    };

    if policy == WritePolicy::CreateNew {
        match fs::hard_link(tmp.path(), path) {
            Ok(()) => {
                drop(tmp);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                return Err(StorageError::SnapshotAlreadyExists {
                    path: path.display().to_string(),
                });
            }
            Err(_) => {
                if path.exists() {
                    return Err(StorageError::SnapshotAlreadyExists {
                        path: path.display().to_string(),
                    });
                }
                fs::rename(tmp.path(), path).map_err(|e| StorageError::io("rename", path, e))?;
                tmp.disarm();
            }
        }
    } else {
        fs::rename(tmp.path(), path).map_err(|e| StorageError::io("rename", path, e))?;
        tmp.disarm();
    }

    sync_dir_best_effort(parent)?;
    Ok(backup_path)
}

/// Validates and atomically writes `envelope` as JSON to `path`.
///
/// Because `payload_sha256` hashes the compact canonical JSON of `payload`,
/// both pretty and compact modes preserve the identical digest and exact
/// IEEE-754 `f64` values.
pub fn save_snapshot(
    path: &Path,
    envelope: &SnapshotEnvelopeV1,
    policy: WritePolicy,
    pretty: bool,
) -> Result<WriteOutcome, StorageError> {
    envelope.validate()?;

    let mut bytes = if pretty {
        serde_json::to_vec_pretty(envelope)
    } else {
        serde_json::to_vec(envelope)
    }
    .map_err(|source| StorageError::JsonSerialize {
        context: "snapshot envelope",
        source,
    })?;
    if pretty {
        bytes.push(b'\n');
    }

    let backup_path = write_bytes_atomic(path, &bytes, policy)?;

    Ok(WriteOutcome {
        path: path.to_path_buf(),
        backup_path,
        bytes_written: bytes.len(),
        payload_sha256: envelope.payload_sha256.clone(),
    })
}

/// Reads, parses, and verifies a snapshot file from `path`.
pub fn load_snapshot(path: &Path) -> Result<SnapshotEnvelopeV1, StorageError> {
    let raw = fs::read_to_string(path).map_err(|e| StorageError::io("read", path, e))?;
    parse_and_verify_snapshot(&raw)
}

fn create_and_write_sibling_temp(
    parent: &Path,
    file_name: &str,
    tag: &str,
    bytes: &[u8],
) -> Result<TempFileGuard, StorageError> {
    let pid = std::process::id();
    for _ in 0..64 {
        let seq = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let candidate = parent.join(format!(".{file_name}.{tag}.{pid}.{seq}"));
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&candidate)
        {
            Ok(mut file) => {
                let guard = TempFileGuard::new(candidate);
                file.write_all(bytes)
                    .map_err(|e| StorageError::io("write temp", guard.path(), e))?;
                file.sync_all()
                    .map_err(|e| StorageError::io("sync temp", guard.path(), e))?;
                return Ok(guard);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(StorageError::io("create temp", &candidate, e)),
        }
    }
    Err(StorageError::InvalidSnapshotPayload(format!(
        "could not allocate unique temporary file in `{}` after 64 attempts",
        parent.display()
    )))
}

fn sync_dir_best_effort(dir: &Path) -> Result<(), StorageError> {
    match File::open(dir) {
        Ok(handle) => match handle.sync_all() {
            Ok(()) => Ok(()),
            // Some virtual/network filesystems return EINVAL/EBADF/Unsupported on directory fsync.
            Err(e)
                if matches!(
                    e.kind(),
                    std::io::ErrorKind::InvalidInput
                        | std::io::ErrorKind::Unsupported
                        | std::io::ErrorKind::PermissionDenied
                ) =>
            {
                Ok(())
            }
            Err(e) => Err(StorageError::io("sync dir", dir, e)),
        },
        Err(e) if e.kind() == std::io::ErrorKind::PermissionDenied => Ok(()),
        Err(e) => Err(StorageError::io("open dir for sync", dir, e)),
    }
}
