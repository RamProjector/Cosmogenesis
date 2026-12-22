//! COSMOGENESIS live universe environment — library (Stage C).
//!
//! Layers: physics (`cosmogenesis-universe`) → observation → persistent Rust
//! scene → browser scene transport + CPU Canvas ImageData rasterizer. The Rust
//! software rasterizer remains available for explicit diagnostic captures;
//! live browser updates use revisioned structured scene data, not PNG frames.

pub mod app;
pub mod camera_ctl;
pub mod scene;
pub mod server;
pub mod www;
