//! The core skeleton of a structure and the partners that hang on it through esters, ethers or sugars.

use biosynthesizer::{Attribution, Attributor, BuildingBlock};

fn attribute(smiles: &str) -> Attribution {
    Attributor::new()
        .attribute(smiles)
        .expect("the test structure parses")
}

#[test]
fn an_ester_partner_is_set_apart_from_the_core() {
    let bornyl_cinnamate = attribute("CC1(C)C2CCC1(C)C(C2)OC(=O)C=Cc1ccccc1");
    let core = bornyl_cinnamate.core().expect("the bornane skeleton");
    assert_eq!(core.carbon_atoms().len(), 10);
    assert_eq!(core.formula(), [(BuildingBlock::C5, 2)]);
    let [cinnamoyl] = bornyl_cinnamate.partners() else {
        panic!("one partner is expected");
    };
    assert_eq!(cinnamoyl.carbon_atoms().len(), 9);
    assert_eq!(cinnamoyl.formula(), [(BuildingBlock::C6C3, 1)]);
}

#[test]
fn partners_are_listed_largest_first() {
    let diester = attribute("CC1(C)C2CC(OC(C)=O)C1(C)C(C2)OC(=O)C=Cc1ccccc1");
    assert_eq!(diester.core_summary(), "C5:2");
    assert_eq!(diester.partner_summary(), "C6C3:1|C2:1");
}

#[test]
fn the_larger_of_two_ester_linked_skeletons_is_the_core() {
    let chlorogenic_acid = attribute("OC1CC(O)(CC(OC(=O)C=Cc2ccc(O)c(O)c2)C1O)C(=O)O");
    assert_eq!(chlorogenic_acid.core_summary(), "C6C3:1");
    assert_eq!(chlorogenic_acid.partner_summary(), "C6C1:1");
}

#[test]
fn a_one_carbon_unit_on_carbon_belongs_to_the_skeleton_it_is_bonded_to() {
    let ergosterol = attribute("CC(C)C(C)C=CC(C)C1CCC2C3=CC=C4CC(O)CCC4(C)C3CCC12C");
    assert_eq!(ergosterol.core_summary(), "C1:1;C5:6");
    let core = ergosterol.core().expect("the ergostane skeleton");
    assert_eq!(core.carbon_atoms().len(), 28);
}

#[test]
fn a_one_carbon_unit_on_oxygen_belongs_to_no_skeleton() {
    let vanillin = attribute("COc1cc(C=O)ccc1O");
    assert_eq!(vanillin.core_summary(), "C6C1:1");
    assert_eq!(vanillin.partner_summary(), "");
}

#[test]
fn chain_units_are_counted_from_their_carbons() {
    let cholesteryl_acetate = attribute("CC(C)CCCC(C)C1CCC2C3CC=C4CC(OC(C)=O)CCC4(C)C3CCC12C");
    assert_eq!(cholesteryl_acetate.core_summary(), "C5:6");
    assert_eq!(cholesteryl_acetate.partner_summary(), "C2:1");
}

#[test]
fn blocks_joined_by_carbon_to_carbon_bonds_form_one_skeleton() {
    let naringenin = attribute("O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12");
    assert_eq!(naringenin.core_summary(), "C2:3;C6C3:1");
    assert_eq!(naringenin.partners(), []);
    assert_eq!(naringenin.partner_summary(), "");
}

#[test]
fn an_amide_bond_holds_a_peptide_together() {
    let alanylvaline = attribute("CC(N)C(=O)NC(C(C)C)C(=O)O");
    let core = alanylvaline.core().expect("the dipeptide");
    assert_eq!(core.carbon_atoms().len(), 8);
    assert_eq!(alanylvaline.partners(), []);
}

#[test]
fn an_amide_bond_joins_blocks_of_different_pathways() {
    let capsaicin = attribute("COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O");
    assert_eq!(capsaicin.core_summary(), "C2:5;C6C1:1");
    assert_eq!(capsaicin.partners(), []);

    let piperine = attribute("O=C(/C=C/C=C/c1ccc2OCOc2c1)N1CCCCC1");
    assert_eq!(piperine.core_summary(), "C2:1;C6C3:1;C5N:1");
    assert_eq!(piperine.partners(), []);
}

#[test]
fn an_ester_is_a_partner_where_an_amide_is_not() {
    let diacetyltyramine = attribute("CC(=O)NCCc1ccc(OC(C)=O)cc1");
    assert_eq!(diacetyltyramine.core_summary(), "C2:1;C6C2N:1");
    assert_eq!(diacetyltyramine.partner_summary(), "C2:1");
}

#[test]
fn a_sugar_is_neither_core_nor_partner() {
    let salicin = attribute("OCC1OC(Oc2ccccc2CO)C(O)C(O)C1O");
    assert_eq!(salicin.core_summary(), "C6C1:1");
    assert_eq!(salicin.partners(), []);

    let glucose = attribute("OCC1OC(O)C(O)C(O)C1O");
    assert_eq!(glucose.core(), None);
    assert_eq!(glucose.core_summary(), "");
}

#[test]
fn a_unit_whose_carbons_are_separated_by_heteroatoms_stays_whole() {
    let caffeine = attribute("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
    let core = caffeine.core().expect("the purine ring");
    assert_eq!(core.carbon_atoms().len(), 5);
    assert_eq!(core.formula(), [(BuildingBlock::Purine, 1)]);
    assert_eq!(caffeine.partners(), []);
}

#[test]
fn another_molecule_of_a_mixture_is_not_a_partner() {
    let mixture = attribute("CCCCCCCC(=O)O.CC(=O)O");
    assert_eq!(mixture.core_summary(), "C2:4");
    assert_eq!(mixture.partners(), []);
}
