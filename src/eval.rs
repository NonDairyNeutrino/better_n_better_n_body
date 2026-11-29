//! Measuring and comparing the methods.
//!
//! - [`sweep`] times every method over a range of N and parameters and checks
//!   each against a full direct sum.
//! - [`results`] is the saved form of one sweep: a CSV with the commit and the
//!   machine in its header.
//! - [`report`] compares two saved sweeps (a baseline and a new run) with plots
//!   and a printed table.
pub mod report;
pub mod results;
pub mod sweep;
