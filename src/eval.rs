//! Measuring and comparing the methods.
//!
//! - [`sweep`] times every method over a range of N and parameters and checks
//!   each against a full direct sum.
//! - [`results`] is the saved form of one sweep: a CSV with the commit and the
//!   machine in its header.
//! - [`equal_error`] reads off the time each method needs to reach a given error.
//! - [`report`] compares two saved sweeps (a baseline and a new run) with plots
//!   and a printed table.
pub mod equal_error;
pub mod report;
pub mod results;
pub mod sweep;
