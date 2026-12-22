use localized_double_screening::verification::{self, ENDPOINT_TOLERANCE};
use std::{fs, path::PathBuf};

struct Fixture(PathBuf);
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn documented_counts_require_both_exact_values_and_the_exact_rule() {
    let data = Fixture(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("target")
            .join(format!("verification-test-{}", std::process::id())),
    );
    fs::create_dir_all(&data.0).unwrap();
    let header = "item,rule,digits,expected,source\n";
    fs::write(data.0.join("archived.csv"), header).unwrap();
    fs::write(data.0.join("printed.csv"), header).unwrap();
    fs::write(
        data.0.join("known_differences.csv"),
        "id,archived_value,crate_value,reason\n\
         hand.active_fit,1,2,One additional cell\n\
         hand.active_source,3,5,A different count\n\
         hand.error,3,5,A different archived value\n\
         hand.missing,1,2,A missing computed value\n",
    )
    .unwrap();
    fs::write(
        data.0.join("hand.csv"),
        format!(
            "{header}\
             hand.active_fit,exact,0,1,Hand example\n\
             hand.active_source,exact,0,3,Hand example\n\
             hand.error,exact,0,4,Hand example\n\
             hand.DS0.upper,exact,0,39,Hand example\n\
             hand.missing,exact,0,1,Hand example\n\
             hand.active_fit,sci,0,1,Hand example\n\
             hand.active_fit,fixed,0,2,Hand example\n\
             hand.DS.lower,exact,0,-4,Hand example\n\
             hand.error,absolute,0,5.0000000000000009,Hand example\n\
             hand.error,absolute,0,5.0000000000000018,Hand example\n"
        ),
    )
    .unwrap();
    let summary = verification::compare(&[], &data.0).unwrap();
    assert_eq!((summary.pass, summary.documented, summary.fail), (3, 1, 6));
    assert_eq!(summary.skipped, 0);
    assert!(summary.text.contains(
        "DOCUMENTED hand.active_fit [exact; Hand example] actual=2.00000000000000000e0 expected=1 reason=One additional cell"
    ));
    assert!(summary.text.contains("FAIL hand.active_source [exact;"));
    assert!(summary.text.contains("FAIL hand.error [exact;"));
    assert!(summary.text.contains("FAIL hand.DS0.upper [exact;"));
    assert!(summary.text.contains("FAIL hand.missing [exact;"));
    assert!(summary.text.contains("FAIL hand.active_fit [sci;"));
    assert!(summary.text.contains("FAIL hand.error [absolute;"));
    assert_eq!(ENDPOINT_TOLERANCE, 2.0_f64.powi(-50));
}
