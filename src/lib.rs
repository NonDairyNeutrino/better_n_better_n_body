#![doc = include_str!("../README.md")]
//!
#![doc = include_str!("../PHYSICS.md")]
//!
//! # Reading the code
//!
//! The modules, simplest first: [`direct`], [`barnes_hut`], [`fmm`]. What all
//! three share (the [`Body`](shared::Body) type, the [`System`](shared::System) container and
//! the force law [`gravity`](shared::gravity)) is in [`shared`].
//!
//! # Building these docs
//!
//! Some items are private, so plain `cargo doc` leaves them out. Use
//!
//! ```sh
//! cargo doc --document-private-items --open
//! ```

// The docs link into internal modules (the FMM operators, the trees) on purpose:
// they are meant to be read with `--document-private-items`, as described above.
// Those links resolve under that flag, so the warning about them is not useful.
#![allow(rustdoc::private_intra_doc_links)]

pub mod barnes_hut;
pub mod cli;
pub mod direct;
pub mod eval;
pub mod fmm;
pub mod shared;
