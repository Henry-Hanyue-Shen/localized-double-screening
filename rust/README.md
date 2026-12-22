**Localized Double Screening of Bernstein Bounds on Global Minimum-Value Error**  
Henry H. Shen and Pavel B. Dubovski

This crate computes minimum-value error bounds for the 18-mode linearized Cahn–Hilliard example. It builds the samples, degree-2 and degree-3 sampled-dual splines, degree-five recovery and recovery bounds. It computes B2, Double Screening (DS), adaptive branch and bound (B&B), and their intersections. B&B uses five tolerances from 10^-2 to 10^-12 and stops only on convergence or at the caps of 400000 splits per level and depth 60. Reference brackets and the hand example are recomputed with the included integer and rational arithmetic.

Requirements: Rust 1.94.1 and IEEE-754 binary64 arithmetic with gradual underflow. The crate uses only the standard library. Run these commands from `rust/`:

```sh
cargo build --release --offline -j 8
./target/release/reproduce
./target/release/verify
```

Measured wall times: build 5.64 s; reproduce 25.15 s; verify 25.53 s. `cargo test --release --offline -j 8` took 0.83 s; `./target/release/hand_example` took less than 0.01 s. Numerical runs use at most 12 workers, including the calling thread. Use `--threads=1` for a serial run.

| Paper item | Command and output |
|---|---|
| Table 2 | `./target/release/reproduce`: terminal and `results/table.csv` |
| Figure 1, panels (b) and (c) | `./target/release/reproduce`: `results/figure.csv` |
| Displayed intervals in the numerical example | `./target/release/reproduce`: `results/table.csv`; `./target/release/verify`: printed rounding checks |
| Tables of Online Resource 1 | `./target/release/reproduce`: `results/metrics.csv`; `./target/release/verify`: printed rounding checks |
| Section 3.1, hand-worked example | `./target/release/hand_example`: full arithmetic; `./target/release/verify`: scalar checks |

`verify` recomputes all ten configurations. It compares counts and statuses exactly, unrounded floating values with absolute tolerance **2^-50 = 8.881784197001252e-16**, and printed values at their stated rounding. This tolerance allows eight binary64 unit roundoffs at unit scale for differences in summation, conversion and subdivision before subtraction produces small endpoints. It does not widen the computed intervals. Printed values receive no extra tolerance.

There is one documented difference. For p = 3, n = 32 and eta = 10^-12, last-bit differences in floating-point sums cause one extra split: 1206244 fit boxes versus 1206240 in the archive. The same four boxes raise the table maximum from 2332140 to 2332144. These two counts are in `data/known_differences.csv`. Only exact matches to both listed values are `DOCUMENTED`; other discrepancies are `FAIL`. The full log is `results/verify.txt`. Exit code 0 means no `FAIL`.

The paper's numbers come from the original Python implementation, whose archived output is in `data/`; this crate is a separate Rust implementation of the same algorithms, checked against that output. Only verification reads the comparison data.
