//! Independent reproduction of “Localized Double Screening of Bernstein Bounds on Global Minimum-Value Error”.
#![forbid(unsafe_code)]
#![deny(missing_docs)]
pub mod bernstein;
pub mod branch_and_bound;
pub mod experiment;
pub mod fit;
pub mod hand;
pub mod interval;
pub mod parallel;
pub mod rational;
pub mod recovery;
pub mod reference;
pub mod screening;
pub mod source;
pub mod verification;
