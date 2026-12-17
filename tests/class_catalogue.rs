//! Checks what the class table says about itself.

use std::collections::BTreeSet;

use biosynthesizer::{Class, ClassRule, class_rules, rules};

const CASES: &str = include_str!("classes.tsv");

fn rows(class: Class) -> Vec<&'static ClassRule> {
    class_rules()
        .iter()
        .filter(|row| row.class() == class)
        .collect()
}

fn sentences(row: &ClassRule) -> Vec<String> {
    row.requirements()
        .iter()
        .map(|requirement| requirement.text().to_owned())
        .collect()
}

#[test]
fn a_row_states_units_rules_and_markers_in_words() {
    let ergot = rows(Class::ErgotAlkaloids);
    let [row] = ergot[..] else {
        panic!("the ergot alkaloids have {} rows", ergot.len());
    };
    assert_eq!(
        sentences(row),
        [
            "At least one indole.C2N unit is found.",
            "A unit is located by the rule ergoline-isoprene.",
            "The structure has the marker ergoline tricycle.",
        ]
    );
    let requirements = row.requirements();
    assert_eq!(requirements[1].rule(), Some("ergoline-isoprene"));
    assert_eq!(requirements[1].smarts(), None);
    assert_eq!(requirements[2].rule(), None);
    assert!(requirements[2].smarts().is_some());
}

#[test]
fn a_row_states_what_must_be_absent() {
    assert_eq!(
        sentences(rows(Class::PurineAlkaloids)[0]),
        [
            "At least one purine unit is found.",
            "No sugar unit is found.",
        ]
    );
    assert_eq!(
        sentences(rows(Class::IndolizidineAlkaloids)[0])[1],
        "The structure lacks the marker aromatic atom."
    );
}

#[test]
fn a_row_states_carbon_counts_with_and_without_an_upper_bound() {
    assert_eq!(
        sentences(rows(Class::Macrolides)[0])[1],
        "The acetate pathway supplies at least 8 carbons of the skeleton."
    );
    assert_eq!(
        sentences(rows(Class::Monoterpenes)[0]),
        [
            "The terpenoid pathway supplies more carbons of the skeleton than any other.",
            "The terpenoid skeleton holds 6 to 10 carbons.",
        ]
    );
    assert_eq!(
        sentences(rows(Class::Lignans)[0])[0],
        "At least 2 C6C3 units are found."
    );
}

#[test]
fn every_rule_a_row_names_is_in_the_rule_table() {
    for row in class_rules() {
        for requirement in row.requirements() {
            if let Some(name) = requirement.rule() {
                assert!(
                    rules().iter().any(|rule| rule.name() == name),
                    "a row of {} names the unknown rule `{name}`",
                    row.class()
                );
            }
        }
    }
}

#[test]
fn every_class_of_the_reference_table_has_a_row() {
    let with_rows: BTreeSet<Class> = class_rules().iter().map(ClassRule::class).collect();
    for line in CASES.lines().skip(1) {
        let class: Class = line
            .split('\t')
            .nth(2)
            .expect("row holds a class")
            .parse()
            .expect("class name is known");
        assert!(with_rows.contains(&class), "no row files under {class}");
    }
}
