#![doc = include_str!("../README.md")]
//!
#![doc = include_str!("../PHYSICS.md")]
//!
//! # Reading the code
//!
//! The modules, simplest first: [`direct`], [`barnes_hut`], [`fmm`]. What all
//! three share (the [`Body`] type, the [`System`](shared::System) container and
//! the force law [`gravity`](shared::gravity)) is in [`shared`].
//!
//! # Building these docs
//!
//! Some items are private, so plain `cargo doc` leaves them out. Use
//!
//! ```sh
//! cargo doc --document-private-items --open
//! ```

pub mod barnes_hut;
pub mod cli;
pub mod direct;
pub mod eval;
pub mod fmm;
pub mod shared;
