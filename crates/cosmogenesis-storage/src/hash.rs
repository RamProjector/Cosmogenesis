//! Deterministic SHA-256 hashing and canonical compact JSON encoding.
//!
//! Canonicalization here guarantees that hashing depends only on the semantic
//! field values, struct declaration order, and `BTreeMap` key ordering — not
//! on TOML comments, pretty-printing indentation, or `LF` vs. `CRLF` line
//! endings. Floating-point fields are expected to have `-0.0` normalized to
//! `+0.0` before hashing.

use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::StorageError;

/// Checksum algorithm identifier embedded in snapshot envelopes.
pub const CHECKSUM_ALGORITHM: &str = "sha256";

const HEX_LOWER: &[u8; 16] = b"0123456789abcdef";

/// Computes the lowercase 64-character hexadecimal SHA-256 digest of `bytes`.
///
/// Output matches standard `sha256sum` formatting.
#[must_use]
pub fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    encode_hex_lower(&digest)
}

/// Encodes arbitrary bytes as lowercase ASCII hexadecimal.
pub(crate) fn encode_hex_lower(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(bytes.len() * 2);
    for &b in bytes {
        out.push(HEX_LOWER[(b >> 4) as usize] as char);
        out.push(HEX_LOWER[(b & 0x0f) as usize] as char);
    }
    out
}

/// Decodes a fixed-length lowercase ASCII hexadecimal string into `N` bytes.
pub(crate) fn decode_hex_lower_exact<const N: usize>(hex: &str) -> Option<[u8; N]> {
    if hex.len() != N * 2 {
        return None;
    }
    let bytes = hex.as_bytes();
    let mut out = [0u8; N];
    for (slot, pair) in out.iter_mut().zip(bytes.chunks_exact(2)) {
        let hi = decode_nibble_lower(pair[0])?;
        let lo = decode_nibble_lower(pair[1])?;
        *slot = (hi << 4) | lo;
    }
    Some(out)
}

#[inline]
fn decode_nibble_lower(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        _ => None,
    }
}

/// Returns `true` iff `s` is exactly 64 lowercase hexadecimal ASCII characters.
#[must_use]
pub fn is_valid_sha256_hex(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

/// Serializes `value` into compact canonical JSON bytes without trailing
/// whitespace or indentation.
///
/// Callers must ensure `T` contains no `HashMap` / `HashSet` (use `BTreeMap` /
/// `BTreeSet` instead) and no unnormalized `-0.0` floats.
pub fn canonical_json_bytes<T: Serialize>(
    value: &T,
    context: &'static str,
) -> Result<Vec<u8>, StorageError> {
    serde_json::to_vec(value).map_err(|source| StorageError::JsonSerialize { context, source })
}

/// Computes the lowercase hex SHA-256 digest of `value`'s compact canonical
/// JSON encoding.
pub fn hash_canonical_json<T: Serialize>(
    value: &T,
    context: &'static str,
) -> Result<String, StorageError> {
    let bytes = canonical_json_bytes(value, context)?;
    Ok(sha256_hex(&bytes))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_standard_nist_sha256_vectors() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }

    #[test]
    fn hex_validation_rejects_uppercase_and_wrong_length() {
        let valid = sha256_hex(b"cosmogenesis");
        assert!(is_valid_sha256_hex(&valid));
        assert!(!is_valid_sha256_hex(&valid.to_uppercase()));
        assert!(!is_valid_sha256_hex(&valid[..63]));
        assert!(!is_valid_sha256_hex("not-hex"));
    }
}
