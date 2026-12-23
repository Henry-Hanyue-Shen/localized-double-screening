# Localized Double Screening of Bernstein Bounds on Global Minimum-Value Error

Henry H. Shen and Pavel B. Dubovski, Department of Mathematical Sciences, Stevens Institute of Technology

Data and programs behind the numerical example of the paper (linearized Cahn-Hilliard source, quadratic and cubic
splines, n = 32 to 512).

| File | Content |
|---|---|
| `data/RESULTS_SURROGATE_BNB_PDE.csv` | One row per configuration: endpoints of the unscreened (`B2`), Double Screening (`SD`) and B&B (`BNB`) intervals, reference brackets, retained cells and box counts |
| `data/field-scale-20261103/TARGET_SCALES.csv` | Field range of the source |
| `data/sub-comparison-20261105/independent-evidence/CASE_METRICS.csv` | Exact-rational root brackets per configuration |
| `scripts/ch_only/ch_numbers.py` | Recomputes the reported numbers from these files |
| `rust/` | Computes the example from scratch and checks every number against the archived results |

Numbers from the archived results, with Python 3 (standard library only):

```
python3 scripts/ch_only/ch_numbers.py
```

Full computation, with Rust 1.94.1 (standard library only, about half a minute on 12 threads):

```
cd rust
cargo build --release
./target/release/reproduce
./target/release/verify
```

See `rust/README.md` for the command behind each table and figure.

The code is released under the MIT + NO CLAUDE License (MITNC-1.0).
