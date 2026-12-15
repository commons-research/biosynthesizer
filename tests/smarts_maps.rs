//! Probes of atom-map handling in the SMARTS engine, which template rules rely on.

use core::str::FromStr;

use smarts_rs::{AtomExpr, CompiledQuery, PreparedTarget, QueryMol};
use smiles_rs::Smiles;

#[test]
fn atom_maps_are_readable_and_do_not_constrain_matching() {
    let query = QueryMol::from_str("[#6:1]~[#6:1](~[#8])~[#7:2]").expect("SMARTS parses");
    let maps: Vec<Option<u32>> = query
        .atoms()
        .iter()
        .map(|atom| match &atom.expr {
            AtomExpr::Bracket(bracket) => bracket.atom_map,
            AtomExpr::Wildcard | AtomExpr::Bare { .. } => None,
        })
        .collect();
    assert_eq!(maps, vec![Some(1), Some(1), None, Some(2)]);

    let compiled = CompiledQuery::new(query).expect("SMARTS compiles");
    let acetamide = PreparedTarget::new(Smiles::from_str("CC(=O)N").expect("SMILES parses"));
    let matches = compiled.substructure_matches(&acetamide);
    assert_eq!(matches.len(), 1);
    assert_eq!(matches[0].to_vec(), vec![0, 1, 2, 3]);
}

#[test]
fn reaction_smarts_is_refused_by_the_parser() {
    assert!(QueryMol::from_str("[C:1][OH]>>[C:1]=O").is_err());
}
