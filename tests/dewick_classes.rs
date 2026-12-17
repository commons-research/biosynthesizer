//! Checks the class of every row of `classes.tsv` against the section of Dewick (2009), or the paper, that names the compound.

use biosynthesizer::{Attributor, Class};

const CASES: &str = include_str!("classes.tsv");

/// Rows that carry the status `miss` are known disagreements. They must keep disagreeing,
/// so that a rule change which settles one of them is recorded in the table.
#[test]
fn every_case_gets_the_class_of_its_dewick_section() {
    let attributor = Attributor::new();
    let mut failures = Vec::new();
    for line in CASES.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, smiles, class, status, _reference, _pubchem] = fields[..] else {
            panic!("row `{line}` does not hold six fields");
        };
        let expected: Class = class.parse().expect("class name is known");
        let attribution = attributor.attribute(smiles).expect("case SMILES parses");
        let agrees = attribution.class() == Some(expected);
        let should_agree = match status {
            "ok" => true,
            "miss" => false,
            other => panic!("row `{name}` has the unknown status `{other}`"),
        };
        if agrees != should_agree {
            failures.push(format!(
                "{name}\n  status   {status}\n  expected {expected}\n  found    {}",
                attribution.class_summary()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} cases differ\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn known_misses_stay_a_small_share_of_the_table() {
    let (rows, misses) = CASES
        .lines()
        .skip(1)
        .fold((0_usize, 0_usize), |(rows, misses), line| {
            let is_miss = line.split('\t').nth(3) == Some("miss");
            (rows + 1, misses + usize::from(is_miss))
        });
    assert!(
        misses * 20 <= rows,
        "{misses} of {rows} rows are known misses"
    );
}
