//! Two-level long-term checkpoint rotation and latest-checkpoint discovery (\1I4\2).
//!
//! Layout under a checkpoint directory `dir` when rotation is active:
//! - level 1: `dir/recent/checkpoint_step_<NNNNNN>.json` — rolling window of
//!   the newest `recent_keep` periodic checkpoints;
//! - level 2: `dir/milestones/checkpoint_step_<NNNNNN>.json` — every
//!   `milestone_every` steps a durable copy is retained (newest
//!   `milestone_keep`, `0` = keep all).
//!
//! Interval guidance (Young/Daly; not enforced): the level-1 period near
//! `sqrt(2 mu C)` from the mean time between failures `mu` and checkpoint
//! cost `C`; level 2 every `n` level-1 checkpoints per the two-level optimum
//! (see `docs/RESEARCH.md` §4 (P2-9)). [`find_latest_checkpoint`]
//! scans both levels plus legacy flat `dir/checkpoint_step_*.json` files, so
//! checkpoints written before rotation existed remain resumable.

use std::fs;
use std::path::{Path, PathBuf};

use cosmogenesis_storage::StorageError;

use crate::EngineError;

/// Subdirectory of rolling level-1 checkpoints.
pub const RECENT_SUBDIR: &str = "recent";
/// Subdirectory of durable level-2 milestone checkpoints.
pub const MILESTONE_SUBDIR: &str = "milestones";

/// Two-level checkpoint rotation policy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CheckpointRotation {
    /// Number of rolling `recent/` checkpoints retained (`>= 1`).
    pub recent_keep: usize,
    /// Retain a milestone copy every this many steps (`0` = no milestones).
    pub milestone_every: u64,
    /// Number of milestones retained (`0` = keep all).
    pub milestone_keep: usize,
}

impl Default for CheckpointRotation {
    fn default() -> Self {
        Self {
            recent_keep: 4,
            milestone_every: 0,
            milestone_keep: 8,
        }
    }
}

impl CheckpointRotation {
    /// Validates the policy bounds.
    pub fn validate(&self) -> Result<(), EngineError> {
        if self.recent_keep == 0 {
            return Err(EngineError::InvalidConfig(
                "checkpoint rotation recent_keep must be >= 1".to_owned(),
            ));
        }
        Ok(())
    }

    /// `true` when a milestone copy is retained at `step`.
    pub fn is_milestone(&self, step: u64) -> bool {
        self.milestone_every > 0 && step % self.milestone_every == 0
    }
}

/// Canonical checkpoint file name for a step.
pub fn checkpoint_filename(step: u64) -> String {
    format!("checkpoint_step_{step:06}.json")
}

/// Parses the step number out of a `checkpoint_step_<NNNNNN>.json` file name.
pub fn checkpoint_step_from_filename(name: &str) -> Option<u64> {
    let rest = name.strip_prefix("checkpoint_step_")?;
    let digits = rest.strip_suffix(".json")?;
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    digits.parse::<u64>().ok()
}

/// Outcome of a retention pass.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RotationOutcome {
    /// Files deleted from `recent/` in this pass (canonical names).
    pub pruned_recent: Vec<String>,
    /// Files deleted from `milestones/` in this pass (canonical names).
    pub pruned_milestones: Vec<String>,
}

fn list_checkpoint_files(dir: &Path) -> Result<Vec<(u64, String)>, EngineError> {
    let mut found = Vec::new();
    let entries = match fs::read_dir(dir) {
        Ok(e) => e,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(found),
        Err(e) => {
            return Err(StorageError::Io {
                operation: "read checkpoint directory",
                path: dir.display().to_string(),
                source: e,
            }
            .into());
        }
    };
    for entry in entries {
        let entry = entry.map_err(|e| StorageError::Io {
            operation: "read checkpoint directory entry",
            path: dir.display().to_string(),
            source: e,
        })?;
        let name = entry.file_name().to_string_lossy().into_owned();
        if let Some(step) = checkpoint_step_from_filename(&name) {
            if entry.path().is_file() {
                found.push((step, name));
            }
        }
    }
    // Deterministic order: step ascending, then name ascending.
    found.sort();
    Ok(found)
}

fn prune_to(dir: &Path, keep: usize) -> Result<Vec<String>, EngineError> {
    let mut files = list_checkpoint_files(dir)?;
    let mut pruned = Vec::new();
    while files.len() > keep {
        let (_, name) = files.remove(0);
        let path = dir.join(&name);
        fs::remove_file(&path).map_err(|e| StorageError::Io {
            operation: "prune checkpoint",
            path: path.display().to_string(),
            source: e,
        })?;
        pruned.push(name);
    }
    Ok(pruned)
}

/// Applies the retention policy after a checkpoint at `step` was written:
/// prunes `dir/recent/` to `rotation.recent_keep` entries and, when
/// `rotation.is_milestone(step)`, prunes `dir/milestones/` to
/// `rotation.milestone_keep` (unless `0` = keep all).
pub fn apply_rotation(
    dir: &Path,
    rotation: &CheckpointRotation,
) -> Result<RotationOutcome, EngineError> {
    rotation.validate()?;
    let outcome = RotationOutcome {
        pruned_recent: prune_to(&dir.join(RECENT_SUBDIR), rotation.recent_keep)?,
        pruned_milestones: if rotation.milestone_every > 0 && rotation.milestone_keep > 0 {
            prune_to(&dir.join(MILESTONE_SUBDIR), rotation.milestone_keep)?
        } else {
            Vec::new()
        },
    };
    Ok(outcome)
}

/// Finds the highest-step checkpoint under `dir`, scanning
/// `dir/recent/`, `dir/milestones/`, and legacy flat `dir/*.json`.
/// Ties on the step number resolve to the lexicographically greatest path
/// (deterministic). Returns `Ok(None)` when no checkpoint exists.
pub fn find_latest_checkpoint(dir: &Path) -> Result<Option<PathBuf>, EngineError> {
    let mut best: Option<(u64, PathBuf)> = None;
    for sub in [
        Some(PathBuf::from(RECENT_SUBDIR)),
        Some(PathBuf::from(MILESTONE_SUBDIR)),
        None,
    ] {
        let scan_dir = match &sub {
            Some(s) => dir.join(s),
            None => dir.to_path_buf(),
        };
        for (step, name) in list_checkpoint_files(&scan_dir)? {
            let path = scan_dir.join(&name);
            let candidate = (step, path.clone());
            let better = match &best {
                None => true,
                Some(b) => {
                    let b_key = (b.0, b.1.display().to_string());
                    let c_key = (candidate.0, candidate.1.display().to_string());
                    c_key > b_key
                }
            };
            if better {
                best = Some(candidate);
            }
        }
    }
    Ok(best.map(|(_, p)| p))
}
