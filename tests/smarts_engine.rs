//! Probes of the SMARTS engine behaviour the rule table depends on.

use core::str::FromStr;

use smarts_rs::{CompiledQuery, PreparedTarget, QueryMol};
use smiles_rs::Smiles;

fn matches(smarts: &str, smiles: &str) -> Vec<Vec<usize>> {
    let query = CompiledQuery::new(QueryMol::from_str(smarts).expect("SMARTS parses"))
        .expect("SMARTS compiles");
    let target = PreparedTarget::new(Smiles::from_str(smiles).expect("SMILES parses"));
    query
        .substructure_matches(&target)
        .iter()
        .map(|atoms| atoms.to_vec())
        .collect()
}

#[test]
fn kekule_and_aromatic_benzene_both_match_aromatic_query() {
    assert_eq!(matches("c1ccccc1", "c1ccccc1").len(), 1);
    assert_eq!(matches("c1ccccc1", "C1=CC=CC=C1").len(), 1);
}

#[test]
fn matches_list_target_atoms_in_query_order() {
    assert_eq!(matches("[#8]-[#6]-[#6]", "CCO"), vec![vec![2, 1, 0]]);
}

#[test]
fn symmetric_query_gives_one_match_per_atom_set() {
    assert_eq!(matches("[#6]~[#6]", "CCC").len(), 2);
}

#[test]
fn recursive_and_nested_recursive_environments() {
    let terminal_carbon = "[#6;!$([#6](~[#6])~[#6])]";
    assert_eq!(matches(terminal_carbon, "CC(C)C").len(), 3);
    let carbon_next_to_terminal = "[#6;$([#6]~[#6;!$([#6](~[#6])~[#6])])]";
    assert_eq!(
        matches(carbon_next_to_terminal, "CC(C)CC"),
        vec![vec![1], vec![3]]
    );
}

#[test]
fn recursive_ring_environment_tells_benzene_from_pyranone_carbons() {
    let not_in_benzene = "[#6;!$(c1ccccc1)]";
    let chromone = "O=c1ccoc2ccccc12";
    assert_eq!(matches(not_in_benzene, chromone).len(), 3);
}

#[test]
fn ring_size_degree_and_hydrogen_primitives() {
    assert_eq!(
        matches("[CX4;R]1[OX2][CX4][CX4][CX4][CX4]1", "C1CCOCC1").len(),
        1
    );
    assert_eq!(matches("[#6;!r5;!r6]", "C1CCCCC1CC1CCCCCCC1").len(), 9);
    assert_eq!(matches("[CH3]-[#8,#7]", "COc1ccccc1N(C)C").len(), 3);
}

#[test]
fn strychnine_parses_and_contains_the_indoline_c2n_unit() {
    let strychnine = "O=C1C[C@@H]2OCC=C3CN4CC[C@]56[C@@H]4C[C@@H]3[C@@H]2[C@@H]5N1c1ccccc16";
    let indole_c2n = "c1cccc2c1~[#6](~[#6]~[#6]~[#7])~[#6]~[#7]~2";
    assert_ne!(matches(indole_c2n, strychnine), Vec::<Vec<usize>>::new());
}

#[test]
fn empty_and_invalid_smiles_are_rejected_by_the_parser() {
    assert!(Smiles::from_str("").is_err());
    assert!(Smiles::from_str("C1CC").is_err());
    assert!(Smiles::from_str("not a smiles").is_err());
}
