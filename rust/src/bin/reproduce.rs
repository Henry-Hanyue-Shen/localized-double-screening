use localized_double_screening::{experiment, parallel};
fn main() {
    let mut grids = vec![32, 64, 128, 256, 512];
    for arg in std::env::args().skip(1) {
        if let Some(s) = arg.strip_prefix("--grids=") {
            grids = s
                .split(',')
                .map(|x| x.parse().expect("integer grid size"))
                .collect();
        } else if let Some(s) = arg.strip_prefix("--threads=") {
            parallel::set_threads(s.parse().expect("integer thread count"));
        } else {
            eprintln!("usage: reproduce [--grids=32,64,...] [--threads=1..12]");
            std::process::exit(2);
        }
    }
    let t = std::time::Instant::now();
    let cases = experiment::run(&grids);
    experiment::print_table(&cases);
    experiment::write_results(
        &cases,
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("results"),
    )
    .expect("write results");
    eprintln!(
        "reproduce {:.3}s; {} workers",
        t.elapsed().as_secs_f64(),
        parallel::threads()
    );
}
