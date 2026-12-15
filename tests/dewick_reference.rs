//! Checks the attribution of every row of `cases.tsv` against its literature carbon counts.

use std::collections::BTreeMap;

use biosynthesizer::{Attributor, Pathway};

const CASES: &str = include_str!("cases.tsv");

fn expected_counts(expected: &str) -> BTreeMap<Pathway, usize> {
    expected
        .split(';')
        .map(|entry| {
            let (pathway, carbons) = entry
                .split_once('=')
                .expect("entry is written pathway=carbons");
            (
                pathway.parse().expect("pathway name is known"),
                carbons.parse().expect("carbon count is a number"),
            )
        })
        .collect()
}

#[test]
fn every_case_gets_its_literature_carbon_counts() {
    let attributor = Attributor::new();
    let mut failures = Vec::new();
    for line in CASES.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, smiles, expected, _reference] = fields[..] else {
            panic!("row `{line}` does not hold four fields");
        };
        let attribution = attributor.attribute(smiles).expect("case SMILES parses");
        let found: BTreeMap<Pathway, usize> = attribution
            .pathways()
            .into_iter()
            .map(|share| (share.pathway, share.carbons))
            .collect();
        let expected = expected_counts(expected);
        if found != expected {
            let units: Vec<String> = attribution
                .units()
                .iter()
                .map(|unit| format!("{}({}) by {}", unit.block(), unit.carbons(), unit.rule()))
                .collect();
            failures.push(format!(
                "{name}\n  expected {expected:?}\n  found    {found:?}\n  units    {units:?}"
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
