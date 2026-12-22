//! Comparisons with archived values and printed rounding, Numerical example.
use crate::{
    experiment::{self, Case},
    hand,
};
use std::{collections::BTreeMap, fmt::Write, io, path::Path};
/// Absolute binary64 comparison allowance, 2^-50 physical units; see README.
pub const ENDPOINT_TOLERANCE: f64 = f64::from_bits(973u64 << 52);
/// Verification totals and maximum observed endpoint differences by method.
pub struct Summary {
    /// Number of scalar comparisons that passed.
    pub pass: usize,
    /// Exact matches to documented differences from the archived counts.
    pub documented: usize,
    /// Number of scalar comparisons that failed.
    pub fail: usize,
    /// Comparisons outside a selected preliminary grid set.
    pub skipped: usize,
    /// Largest absolute endpoint difference for each numerical method.
    pub endpoint_differences: BTreeMap<String, f64>,
    /// Complete per-number verification output, for reproducible reporting.
    pub text: String,
}
fn scientific(x: f64, d: usize) -> String {
    format!("{x:.d$e}")
}
fn in_scope(key: &str, cases: &[Case], full: bool) -> bool {
    if full {
        return true;
    }
    if key.starts_with("hand.") {
        return true;
    }
    if let Some((p, tail)) = key.strip_prefix('p').and_then(|v| v.split_once(".n")) {
        if let Some(n) = tail.split('.').next().and_then(|s| s.parse::<usize>().ok()) {
            return cases.iter().any(|c| c.p.to_string() == p && c.n == n);
        }
    }
    full
}
struct KnownDifference {
    archived: f64,
    computed: f64,
    reason: String,
}
fn known_differences(data: &Path) -> io::Result<BTreeMap<String, KnownDifference>> {
    let input = std::fs::read_to_string(data.join("known_differences.csv"))?;
    let mut lines = input.lines();
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid known difference");
    if lines.next() != Some("id,archived_value,crate_value,reason") {
        return Err(invalid());
    }
    let mut differences = BTreeMap::new();
    for line in lines {
        let fields: Vec<_> = line.split(',').collect();
        if fields.len() != 4 || fields[0].is_empty() || fields[3].is_empty() {
            return Err(invalid());
        }
        let count = |s: &str| -> io::Result<f64> {
            let n = s.parse::<u64>().map_err(|_| invalid())?;
            if n > 1 << 53 {
                return Err(invalid());
            }
            Ok(n as f64)
        };
        let difference = KnownDifference {
            archived: count(fields[1])?,
            computed: count(fields[2])?,
            reason: fields[3].into(),
        };
        if difference.archived == difference.computed
            || differences.insert(fields[0].into(), difference).is_some()
        {
            return Err(invalid());
        }
    }
    Ok(differences)
}
/// Recompute comparisons, with exact counts and literal printed rounding.
pub fn compare(cases: &[Case], data: &Path) -> io::Result<Summary> {
    let differences = known_differences(data)?;
    let mut actual = experiment::numbers(cases);
    actual.extend(hand::numbers());
    let statuses = experiment::statuses(cases);
    let full = cases.len() == 10;
    let mut summary = Summary {
        pass: 0,
        documented: 0,
        fail: 0,
        skipped: 0,
        endpoint_differences: BTreeMap::new(),
        text: String::new(),
    };
    for file in ["archived.csv", "printed.csv", "hand.csv"] {
        let input = std::fs::read_to_string(data.join(file))?;
        for line in input.lines().skip(1) {
            let fields: Vec<_> = line.split(',').collect();
            if fields.len() != 5 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "expected five CSV columns",
                ));
            }
            let (key, rule, digits, expected, location) =
                (fields[0], fields[1], fields[2], fields[3], fields[4]);
            if !in_scope(key, cases, full) {
                summary.skipped += 1;
                continue;
            }
            let (ok, shown) = if rule == "status" {
                let a = statuses
                    .get(key)
                    .cloned()
                    .unwrap_or_else(|| "MISSING".into());
                (a == expected, a)
            } else if let Some(&a) = actual.get(key) {
                let e = expected.parse::<f64>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid expected number")
                })?;
                let d = digits.parse::<usize>().unwrap_or(0);
                let (ok, shown) = match rule {
                    "exact" => (a == e, format!("{a:.17e}")),
                    "absolute" => ((a - e).abs() <= ENDPOINT_TOLERANCE, format!("{a:.17e}")),
                    "fixed" => {
                        let s = format!("{a:.d$}");
                        (s == format!("{e:.d$}"), s)
                    }
                    "sci" => {
                        let s = scientific(a, d);
                        (s == scientific(e, d), s)
                    }
                    "le" => (a <= e, format!("{a:.17e}")),
                    "ge" => (a >= e, format!("{a:.17e}")),
                    "out_lower" | "out_upper" => {
                        let step = digits.parse::<f64>().unwrap();
                        let r = if rule == "out_lower" {
                            (a / step).floor()
                        } else {
                            (a / step).ceil()
                        };
                        (r == (e / step).round(), format!("{:.17e}", r * step))
                    }
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "unknown comparison rule",
                        ))
                    }
                };
                if file == "archived.csv"
                    && (key.ends_with(".lower")
                        || key.ends_with(".upper")
                        || key.ends_with(".e_lower")
                        || key.ends_with(".e_upper"))
                {
                    let method = if key.ends_with(".e_lower") || key.ends_with(".e_upper") {
                        "reference"
                    } else {
                        key.split('.').nth(2).unwrap()
                    };
                    let v = summary
                        .endpoint_differences
                        .entry(method.into())
                        .or_insert(0.0);
                    *v = v.max((a - e).abs());
                }
                (ok, shown)
            } else {
                (false, "MISSING".into())
            };
            let documented = differences.get(key).filter(|difference| {
                !ok && rule == "exact"
                    && expected.parse::<f64>() == Ok(difference.archived)
                    && actual.get(key) == Some(&difference.computed)
            });
            let outcome = if ok {
                summary.pass += 1;
                "PASS"
            } else if documented.is_some() {
                summary.documented += 1;
                "DOCUMENTED"
            } else {
                summary.fail += 1;
                "FAIL"
            };
            let reason = documented.map_or(String::new(), |d| format!(" reason={}", d.reason));
            writeln!(
                summary.text,
                "{outcome} {key} [{rule}; {location}] actual={shown} expected={expected}{reason}"
            )
            .unwrap();
        }
    }
    for (method, difference) in &summary.endpoint_differences {
        writeln!(
            summary.text,
            "MAX_ENDPOINT_DIFFERENCE {method} {difference:.17e}"
        )
        .unwrap();
    }
    writeln!(
        summary.text,
        "ABSOLUTE_TOLERANCE {:.17e}",
        ENDPOINT_TOLERANCE
    )
    .unwrap();
    writeln!(
        summary.text,
        "SUMMARY PASS={} DOCUMENTED={} FAIL={} SKIP={}",
        summary.pass, summary.documented, summary.fail, summary.skipped
    )
    .unwrap();
    Ok(summary)
}
