//! Inputs at the boundary of what an attribution accepts.

use biosynthesizer::{Attributor, BuildingBlock, Class, Error, Pathway, Unit};

#[test]
fn blank_input_is_refused_as_empty() {
    let attributor = Attributor::new();
    assert!(matches!(attributor.attribute(""), Err(Error::EmptySmiles)));
    assert!(matches!(
        attributor.attribute("  \t"),
        Err(Error::EmptySmiles)
    ));
}

#[test]
fn malformed_input_is_refused_as_invalid() {
    let attributor = Attributor::new();
    assert!(matches!(
        attributor.attribute("C1CC"),
        Err(Error::InvalidSmiles(_))
    ));
    assert!(matches!(
        attributor.attribute("not a smiles"),
        Err(Error::InvalidSmiles(_))
    ));
}

#[test]
fn a_structure_without_carbon_has_no_pathway() {
    let attribution = Attributor::new().attribute("O").expect("water parses");
    assert_eq!(attribution.carbon_count(), 0);
    assert_eq!(attribution.pathways(), Vec::new());
    assert!(attribution.coverage().abs() < f64::EPSILON);
}

#[test]
fn a_structure_without_carbon_has_no_class() {
    let attribution = Attributor::new().attribute("O").expect("water parses");
    assert_eq!(attribution.class(), None);
    assert_eq!(attribution.class_summary(), "");
}

#[test]
fn an_ester_does_not_decide_the_class_of_the_skeleton_it_decorates() {
    let attributor = Attributor::new();
    let bornyl_cinnamate = attributor
        .attribute("CC1(C)C2CCC1(C)C(C2)OC(=O)C=Cc1ccccc1")
        .expect("bornyl cinnamate parses");
    assert_eq!(bornyl_cinnamate.carbons(Pathway::Shikimate), 9);
    assert_eq!(bornyl_cinnamate.carbons(Pathway::Terpenoid), 10);
    assert_eq!(bornyl_cinnamate.class(), Some(Class::Monoterpenes));
}

#[test]
fn a_glycoside_takes_the_class_of_its_aglycone() {
    let salicin = Attributor::new()
        .attribute("OCC1OC(Oc2ccccc2CO)C(O)C(O)C1O")
        .expect("salicin parses");
    assert_eq!(salicin.class(), Some(Class::BenzoicAcids));
    assert_eq!(
        salicin.class_summary(),
        "aromatic amino acids and phenylpropanoids > benzoic acids"
    );
}

#[test]
fn a_sugar_with_a_small_acyl_group_stays_a_carbohydrate() {
    let acetylglucosamine = Attributor::new()
        .attribute("CC(=O)NC1C(O)OC(CO)C(O)C1O")
        .expect("N-acetylglucosamine parses");
    assert_eq!(acetylglucosamine.class(), Some(Class::Aminoglycosides));
}

#[test]
fn a_counter_ion_leaves_the_organic_part_attributed() {
    let attribution = Attributor::new()
        .attribute("CCCCCCCC(=O)[O-].[Na+]")
        .expect("salt parses");
    assert_eq!(attribution.carbons(Pathway::Acetate), 8);
}

#[test]
fn each_component_of_a_mixture_is_attributed() {
    let attribution = Attributor::new()
        .attribute("CCCCCC(=O)O.OCC1OC(O)C(O)C(O)C1O")
        .expect("mixture parses");
    assert_eq!(attribution.carbons(Pathway::Acetate), 6);
    assert_eq!(attribution.carbons(Pathway::Carbohydrate), 6);
}

#[test]
fn charged_atoms_do_not_hide_a_unit() {
    let attribution = Attributor::new()
        .attribute("C[N+](C)(C)CC(=O)[O-]")
        .expect("glycine betaine parses");
    assert_eq!(attribution.carbons(Pathway::OneCarbon), 3);
    assert_eq!(attribution.carbons(Pathway::AminoAcid), 2);
}

#[test]
fn explicit_hydrogens_and_isotopes_do_not_change_the_answer() {
    let attributor = Attributor::new();
    for smiles in ["[H]C([H])([H])CCCCC(=O)O", "[13CH3]CCCCC(=O)O"] {
        let attribution = attributor.attribute(smiles).expect("labelled acid parses");
        assert_eq!(attribution.carbons(Pathway::Acetate), 6, "{smiles}");
    }
}

#[test]
fn a_macrocycle_is_attributed_whole() {
    let attribution = Attributor::new()
        .attribute("O=C1CCCCCCCCCCCCCCCO1")
        .expect("macrolide parses");
    assert_eq!(attribution.carbons(Pathway::Acetate), 16);
    assert_eq!(attribution.unassigned_carbons(), Vec::<usize>::new());
}

#[test]
fn summaries_list_pathways_by_share_and_blocks_by_appearance() {
    let attribution = Attributor::new()
        .attribute("O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12")
        .expect("naringenin parses");
    assert_eq!(attribution.pathway_summary(), "shikimate:9;acetate:6");
    assert_eq!(attribution.block_summary(), "C6C3:1;C2:3");
}

#[test]
fn an_acetyl_group_on_the_nitrogen_of_a_lysine_unit_stays_acetate() {
    let attribution = Attributor::new()
        .attribute("O=C1C=CC=C2N1CC3CN(C(=O)C)CC2C3")
        .expect("N-acetylcytisine parses");
    assert_eq!(attribution.carbons(Pathway::AminoAcid), 11);
    assert_eq!(attribution.carbons(Pathway::Acetate), 2);
}

#[test]
fn a_formyl_group_on_the_nitrogen_of_a_lysine_unit_is_not_a_lysine_carbon() {
    let attribution = Attributor::new()
        .attribute("O=CN1CC2CN3C=CC(=O)CC3C(C2)C1CC=C")
        .expect("the N-formyl quinolizidine parses");
    assert_eq!(attribution.carbons(Pathway::AminoAcid), 14);
    assert_eq!(attribution.unassigned_carbons(), vec![1]);
}

#[test]
fn a_lactam_carbon_in_the_ring_of_a_lysine_unit_stays_a_lysine_carbon() {
    let attribution = Attributor::new()
        .attribute("O=C1CCCC2C3CCCN4CCCC(CN12)C34")
        .expect("matrine parses");
    assert_eq!(attribution.carbons(Pathway::AminoAcid), 15);
}

#[test]
fn unassigned_carbons_are_reported_by_index() {
    let attribution = Attributor::new().attribute("C").expect("methane parses");
    assert_eq!(attribution.unassigned_carbons(), vec![0]);
    assert!(attribution.coverage().abs() < f64::EPSILON);
}

#[test]
fn fawcettimine_reads_alike_as_carbinolamine_and_as_keto_amine() {
    let attributor = Attributor::new();
    for smiles in [
        "CC1CC2CC(=O)C3C24CCCN(C4(C1)O)CCC3",
        "CC1CC2CC(=O)C3C2(CCCNCCC3)C(=O)C1",
    ] {
        let attribution = attributor.attribute(smiles).expect("fawcettimine parses");
        assert_eq!(
            attribution.class(),
            Some(Class::LycopodiumAlkaloids),
            "{smiles}"
        );
        assert_eq!(attribution.carbons(Pathway::AminoAcid), 10, "{smiles}");
        assert_eq!(attribution.carbons(Pathway::Acetate), 6, "{smiles}");
    }
}

#[test]
fn a_third_pelletierine_unit_reads_alike_open_fused_or_as_a_plain_piperidine() {
    let attributor = Attributor::new();
    for (smiles, acetate, one_carbon) in [
        (
            "CC(=O)N1CCCC2=C(CC3CCCC(CC4=C5CCCN(C)C5CC(C)C4)N3)CC(C)CC21",
            14,
            1,
        ),
        (
            "CC(=O)N1CCCC2C(CC3CCC4C5CC6C(CC4N3)CC(C)CC6N(C)C5)CC(C)CC21",
            14,
            1,
        ),
        ("CC1CC(CC2CCCC3CC(C)CC(CC4CCCCN4)N23)=C2CCCNC2C1", 12, 0),
    ] {
        let attribution = attributor.attribute(smiles).expect("the alkaloid parses");
        assert_eq!(attribution.carbons(Pathway::AminoAcid), 15, "{smiles}");
        assert_eq!(attribution.carbons(Pathway::Acetate), acetate, "{smiles}");
        assert_eq!(
            attribution.carbons(Pathway::OneCarbon),
            one_carbon,
            "{smiles}"
        );
    }
}

#[test]
fn an_aromatic_ring_fused_to_a_nitrogen_ring_is_no_pelletierine_unit() {
    let attribution = Attributor::new()
        .attribute("O=C1c2ccccc2NC23C4=C(CCN=C4c4nccc5c4c2nc2ccccc25)NCC13")
        .expect("the pyridoacridine parses");
    assert_eq!(attribution.carbons(Pathway::AminoAcid), 0);
}

#[test]
fn a_pyridone_nitrogen_makes_an_alkaloid_whichever_tautomer_is_written() {
    let attributor = Attributor::new();
    for smiles in [
        "Oc1ccccn1",
        "O=c1cccc[nH]1",
        "Cc1cnc(O)nc1O",
        "Cc1c[nH]c(=O)[nH]c1=O",
    ] {
        let attribution = attributor.attribute(smiles).expect("pyridone parses");
        assert_eq!(attribution.class(), Some(Class::Alkaloids), "{smiles}");
    }
}

#[test]
fn a_4_hydroxycoumarin_is_a_coumarin_whichever_tautomer_is_written() {
    let attributor = Attributor::new();
    for smiles in ["O=c1cc(O)c2cccc(O)c2o1", "Oc1cc(=O)c2cccc(O)c2o1"] {
        let attribution = attributor
            .attribute(smiles)
            .expect("hydroxycoumarin parses");
        assert_eq!(attribution.class(), Some(Class::Coumarins), "{smiles}");
        assert_eq!(attribution.carbons(Pathway::Shikimate), 9, "{smiles}");
    }
}

#[test]
fn the_c_24_methyl_of_a_sterol_is_found_beside_a_terminal_methylene() {
    let attribution = Attributor::new()
        .attribute("C=C(C)C(C)CCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C")
        .expect("the 24-methylcholesta-5,25-dienol parses");
    assert_eq!(attribution.carbons(Pathway::OneCarbon), 1);
    assert_eq!(attribution.carbons(Pathway::Terpenoid), 27);
}

#[test]
fn the_c_24_methyl_of_a_withanolide_is_found_inside_its_lactone() {
    let attribution = Attributor::new()
        .attribute("CC1=C(C)C(=O)OC(C(C)C2CCC3C4CC5OC56C(O)C=CC(=O)C6(C)C4CCC23C)C1")
        .expect("the withanolide parses");
    assert_eq!(attribution.carbons(Pathway::OneCarbon), 1);
    assert_eq!(attribution.carbons(Pathway::Terpenoid), 27);
}

#[test]
fn a_ring_methyl_of_a_diterpenoid_is_not_a_sterol_methyl() {
    let attribution = Attributor::new()
        .attribute("CC(CCC1(C)C(=O)CCC2OC21C)C1CC(c2ccoc2)OC1=O")
        .expect("the seco-diterpenoid lactone parses");
    assert_eq!(attribution.carbons(Pathway::OneCarbon), 0);
    assert_eq!(attribution.carbons(Pathway::Terpenoid), 20);
}

#[test]
fn a_branched_chain_on_an_indoline_is_not_a_sterol_side_chain() {
    let attribution = Attributor::new()
        .attribute("CC(C)=C(C)CCC(C)(O)C1Cc2cc(C(=O)O)ccc2N1")
        .expect("the indoline parses");
    assert_eq!(attribution.carbons(Pathway::OneCarbon), 0);
}

#[test]
fn a_cytochalasan_is_phenylalanine_closing_a_polyketide_chain() {
    let cytochalasin_d = Attributor::new()
        .attribute("C=C1C(C)C2C(Cc3ccccc3)NC(=O)C23C(OC(C)=O)C=CC(C)(O)C(=O)C(C)CC=CC3C1O")
        .expect("cytochalasin D parses");
    assert_eq!(cytochalasin_d.carbons(Pathway::Shikimate), 9);
    assert_eq!(cytochalasin_d.carbons(Pathway::Acetate), 21);
}

#[test]
fn an_aspochalasin_keeps_its_leucine_apart_from_the_polyketide_chain() {
    let aspochalasin_d = Attributor::new()
        .attribute("CC1=CC2C=C(C)C(C)C3C(CC(C)C)NC(=O)C23C(=O)C=CC(O)C(O)CC1")
        .expect("aspochalasin D parses");
    assert_eq!(aspochalasin_d.carbons(Pathway::AminoAcid), 6);
    assert_eq!(aspochalasin_d.carbons(Pathway::Acetate), 18);
}

#[test]
fn a_tyrosine_tetramic_acid_anchors_its_polyketide_chain() {
    let militarinone_c = Attributor::new()
        .attribute("CCC(C)CC(C)C=C(C)C=CC=CC(O)=C1C(=O)NC(Cc2ccc(O)cc2)C1=O")
        .expect("militarinone C parses");
    assert_eq!(militarinone_c.carbons(Pathway::Shikimate), 9);
    assert_eq!(militarinone_c.carbons(Pathway::Acetate), 17);
}

#[test]
fn the_prenyl_lactam_of_a_cyclopiazonic_acid_relative_is_not_an_isoindolone() {
    let speradine = Attributor::new()
        .attribute("CN1C(=O)C2(O)c3c(cccc31)CC1C2C(=O)NC1(C)C")
        .expect("the oxindole parses");
    assert_eq!(speradine.carbons(Pathway::Shikimate), 10);
    assert_eq!(speradine.carbons(Pathway::Terpenoid), 5);
}

#[test]
fn a_polyketide_chain_closed_by_an_amino_acid_makes_a_hybrid() {
    let attributor = Attributor::new();
    for (name, smiles) in [
        (
            "equisetin",
            "CC=CC1C=CC2CC(C)CCC2C1(C)C(O)=C1C(=O)C(CO)N(C)C1=O",
        ),
        (
            "tenellin",
            "CCC(C)C=C(C)C=CC(=O)c1c(O)c(-c2ccc(O)cc2)cn(O)c1=O",
        ),
        (
            "cytochalasin B",
            "C=C1C(C)C2C(Cc3ccccc3)NC(=O)C23OC(=O)C=CC(O)CCCC(C)CC=CC3C1O",
        ),
        (
            "chaetoglobosin A",
            "CC1=CC(C)CC=CC2C3OC3(C)C(C)C3C(Cc4c[nH]c5ccccc45)NC(=O)C23C(=O)C=CC(=O)C1O",
        ),
    ] {
        let attribution = attributor.attribute(smiles).expect("the hybrid parses");
        assert_eq!(
            attribution.class(),
            Some(Class::PolyketideAminoAcidHybrids),
            "{name}"
        );
    }
}

#[test]
fn a_polyketide_amino_acid_hybrid_is_filed_with_the_polyketides() {
    assert_eq!(
        Class::PolyketideAminoAcidHybrids.parent(),
        Some(Class::FattyAcidsAndPolyketides)
    );
    assert_eq!(
        Class::PolyketideAminoAcidHybrids.name(),
        "polyketide-amino acid hybrids"
    );
}

#[test]
fn a_reverse_prenyl_group_on_oxygen_is_an_isoprene_unit() {
    let trunkamide_a = Attributor::new()
        .attribute("C=CC(C)(C)OCC1NC(=O)C(C(C)OC(C)(C)C=C)NC(=O)C2CSC(=N2)C(Cc2ccccc2)NC(=O)C2CCCN2C(=O)C(C)NC(=O)C(C(C)CC)NC1=O")
        .expect("trunkamide A parses");
    assert_eq!(trunkamide_a.carbons(Pathway::Terpenoid), 10);
}

#[test]
fn a_reverse_prenyl_group_on_a_ring_carbon_beside_an_aromatic_ring_is_an_isoprene_unit() {
    let roquefortine_c = Attributor::new()
        .attribute("C=CC(C)(C)C12CC3C(=O)NC(=Cc4cnc[nH]4)C(=O)N3C1Nc1ccccc12")
        .expect("roquefortine C parses");
    assert_eq!(roquefortine_c.carbons(Pathway::Terpenoid), 5);
}

#[test]
fn an_irregular_monoterpene_keeps_both_of_its_isoprene_units() {
    let artemisia_ketone = Attributor::new()
        .attribute("C=CC(C)(C)C(=O)C=C(C)C")
        .expect("artemisia ketone parses");
    assert_eq!(artemisia_ketone.carbons(Pathway::Terpenoid), 10);
}

#[test]
fn a_dehydrohistidine_beside_a_reverse_prenyl_group_stays_a_histidine() {
    let attributor = Attributor::new();
    let aurantiamine = attributor
        .attribute("C=CC(C)(C)c1[nH]cnc1C=C1NC(=O)C(C(C)C)NC1=O")
        .expect("aurantiamine parses");
    assert_eq!(aurantiamine.carbons(Pathway::Terpenoid), 5);
    assert_eq!(aurantiamine.carbons(Pathway::AminoAcid), 11);
    let roquefortine_c = attributor
        .attribute("C=CC(C)(C)C12CC3C(=O)NC(=Cc4cnc[nH]4)C(=O)N3C1Nc1ccccc12")
        .expect("roquefortine C parses");
    assert_eq!(roquefortine_c.carbons(Pathway::AminoAcid), 6);
}

#[test]
fn a_methyl_branched_azaphilone_holds_no_isoprene_unit() {
    let chaetoviridin_a = Attributor::new()
        .attribute("CCC(C)C=CC1=CC2=C(Cl)C(=O)C3(C)OC(=O)C(C(=O)C(C)C(C)O)=C3C2=CO1")
        .expect("chaetoviridin A parses");
    assert_eq!(chaetoviridin_a.carbons(Pathway::Terpenoid), 0);
    assert_eq!(chaetoviridin_a.carbons(Pathway::Acetate), 23);
}

#[test]
fn an_apocarotenoid_cut_at_both_ends_keeps_its_isoprene_units() {
    let bixin = Attributor::new()
        .attribute("COC(=O)C=CC(C)=CC=CC(C)=CC=CC=C(C)C=CC=C(C)C=CC(=O)O")
        .expect("bixin parses");
    assert_eq!(bixin.carbons(Pathway::Terpenoid), 24);
}

#[test]
fn a_geranyl_group_on_the_nitrogen_of_an_azaphilone_does_not_lend_it_a_terpenoid_sign() {
    let n_geranyl_azaphilone = Attributor::new()
        .attribute(
            "CCC(C)C=CC1=CC2=C(Cl)C(=O)C3(C)OC(=O)C(C(=O)C(C)C(C)O)=C3C2=CN1CC=C(C)CCC=C(C)C",
        )
        .expect("the N-geranyl azaphilone parses");
    assert_eq!(n_geranyl_azaphilone.carbons(Pathway::Terpenoid), 10);
    assert_eq!(n_geranyl_azaphilone.carbons(Pathway::Acetate), 23);
}

#[test]
fn a_mustard_oil_keeps_its_class_whatever_its_amino_acid_side_chain() {
    let attributor = Attributor::new();
    for (name, smiles) in [
        ("indol-3-ylmethyl isothiocyanate", "S=C=NCc1c[nH]c2ccccc12"),
        ("isopentyl isothiocyanate", "CC(C)CCN=C=S"),
        ("cyclopropyl isothiocyanate", "S=C=NC1CC1"),
        (
            "4-(rhamnosyloxy)benzyl isothiocyanate",
            "C[C@@H]1O[C@@H](Oc2ccc(CN=C=S)cc2)[C@H](O)[C@H](O)[C@H]1O",
        ),
    ] {
        let attribution = attributor.attribute(smiles).expect("structure parses");
        assert_eq!(attribution.class(), Some(Class::MustardOils), "{name}");
    }
}

#[test]
fn an_isothiocyanate_outside_a_glucosinolate_side_chain_is_no_mustard_oil() {
    let attributor = Attributor::new();
    for (name, smiles) in [
        (
            "axisothiocyanate 2",
            "C[C@H]1CC[C@@H]2[C@H]1[C@@H]1[C@H](CC[C@@]2(C)N=C=S)C1(C)C",
        ),
        (
            "farnesyl isothiocyanate",
            "CC(C)=CCC/C(C)=C/CC/C(C)=C/CN=C=S",
        ),
        (
            "hapalindole isothiocyanate",
            "C=C[C@]1(C)CC[C@@H](C(=C)C)[C@H](c2c[nH]c3ccccc23)[C@@H]1N=C=S",
        ),
        (
            "paulomycin fragment",
            "C/C=C(\\N=C=S)C(=O)O[C@H]1[C@@H](O)[C@@H](O)[C@H](C2(O)CC(=O)C(N)=C(C(=O)O)C2=O)O[C@@H]1CO",
        ),
        (
            "cylindricine isothiocyanate",
            "CCCC[C@H]1C[C@@H](OC(C)=O)[C@@H]2CCCC[C@@]23CC[C@H](CN=C=S)N13",
        ),
    ] {
        let class = attributor
            .attribute(smiles)
            .expect("structure parses")
            .class();
        assert_ne!(class, Some(Class::MustardOils), "{name}");
        assert_ne!(class, Some(Class::Glucosinolates), "{name}");
    }
}

#[test]
fn the_starter_methyl_of_orsellinic_acid_stays_with_the_chain() {
    let orsellinic_acid = Attributor::new()
        .attribute("Cc1cc(O)cc(O)c1C(=O)O")
        .expect("orsellinic acid parses");
    assert_eq!(orsellinic_acid.carbons(Pathway::OneCarbon), 0);
    assert_eq!(orsellinic_acid.carbons(Pathway::Acetate), 8);
}

#[test]
fn both_c_methyls_of_a_flavanone_are_one_carbon_units() {
    let farrerol = Attributor::new()
        .attribute("Cc1c(O)c(C)c2c(c1O)C(=O)CC(c1ccc(O)cc1)O2")
        .expect("farrerol parses");
    assert_eq!(farrerol.carbons(Pathway::OneCarbon), 2);
    assert_eq!(farrerol.carbons(Pathway::Shikimate), 9);
    assert_eq!(farrerol.carbons(Pathway::Acetate), 6);
}

#[test]
fn the_ring_methyl_of_a_rubia_anthraquinone_is_not_a_one_carbon_unit() {
    let rubiadin = Attributor::new()
        .attribute("Cc1c(O)cc2c(c1O)C(=O)c1ccccc1C2=O")
        .expect("rubiadin parses");
    assert_eq!(rubiadin.carbons(Pathway::OneCarbon), 0);
}

#[test]
fn the_ring_methyl_of_an_ansamycin_is_not_a_one_carbon_unit() {
    let rifamycin_sv = Attributor::new()
        .attribute(
            "COC1C=COC2(C)Oc3c(C)c(O)c4c(O)c(cc(O)c4c3C2=O)NC(=O)C(C)=CC=CC(C)C(O)C(C)C(O)C(C)C(OC(C)=O)C1C",
        )
        .expect("rifamycin SV parses");
    assert_eq!(rifamycin_sv.carbons(Pathway::OneCarbon), 1);
}

#[test]
fn the_ring_methyl_of_an_oxygenated_p_cymene_stays_a_terpenoid_carbon() {
    let trihydroxy_p_cymene = Attributor::new()
        .attribute("Cc1c(O)cc(C(C)C)c(O)c1O")
        .expect("the trihydroxy-p-cymene parses");
    assert_eq!(trihydroxy_p_cymene.carbons(Pathway::Terpenoid), 10);
}

#[test]
fn the_ring_methyl_of_a_pyrone_stays_with_the_chain() {
    let pyrone = Attributor::new()
        .attribute("Cc1cc(O)c(C)c(=O)o1")
        .expect("4-hydroxy-3,6-dimethyl-2-pyrone parses");
    assert_eq!(pyrone.carbons(Pathway::OneCarbon), 0);
}

#[test]
fn the_cyclopropane_methylene_of_a_triterpene_stays_a_terpenoid_carbon() {
    let cycloartenol = Attributor::new()
        .attribute("CC(C)=CCCC(C)C1CCC2(C)C3CCC4C(C)(C)C(O)CCC45CC35CCC12C")
        .expect("cycloartenol parses");
    assert_eq!(cycloartenol.carbons(Pathway::Terpenoid), 30);
}

#[test]
fn a_c_methyl_keeps_its_ring_the_larger_skeleton_beside_a_geranyl_ether() {
    let geranyl_ether = Attributor::new()
        .attribute("CC(C)=CCCC(C)=CCOc1cc(O)c(C(=O)C(C)C)c(O)c1C")
        .expect("the geranyl ether of a C-methyl acylphloroglucinol parses");
    assert_eq!(geranyl_ether.carbons(Pathway::OneCarbon), 1);
    assert_eq!(geranyl_ether.class(), Some(Class::AromaticPolyketides));
}

#[test]
fn a_plant_xanthone_with_a_methyl_between_two_oxygens_keeps_its_shikimate_ring() {
    let c_methyl_xanthone = Attributor::new()
        .attribute("CC(C)=CCCC(C)=CCc1c(O)cc(O)c2c(=O)c3ccc(O)c(C)c3oc12")
        .expect("the C-methyl geranyl xanthone parses");
    assert_eq!(c_methyl_xanthone.carbons(Pathway::Shikimate), 7);
    assert_eq!(c_methyl_xanthone.carbons(Pathway::OneCarbon), 1);
}

#[test]
fn a_xanthone_with_an_oxidised_chain_methyl_holds_no_shikimate_unit() {
    let hydroxymethyl_xanthone = Attributor::new()
        .attribute("OCc1cc(O)cc2oc3cc(O)cc(O)c3c(=O)c12")
        .expect("the hydroxymethyl xanthone parses");
    assert_eq!(hydroxymethyl_xanthone.carbons(Pathway::Shikimate), 0);
    assert_eq!(hydroxymethyl_xanthone.carbons(Pathway::Acetate), 14);
}

#[test]
fn a_xanthone_is_filed_with_the_aromatic_polyketides_of_a_shikimate_starter() {
    assert_eq!(
        Class::Xanthones.parent(),
        Some(Class::MixedAromaticPolyketides)
    );
    assert_eq!(Class::Xanthones.name(), "xanthones");
}

#[test]
fn a_benzochromene_with_a_biaryl_bond_is_no_isoflavonoid() {
    let cannabinol = Attributor::new()
        .attribute("CCCCCc1cc(O)c2c(c1)OC(C)(C)c1ccc(C)cc1-2")
        .expect("cannabinol parses");
    assert_ne!(cannabinol.class(), Some(Class::Isoflavonoids));
}

#[test]
fn a_methyl_ether_of_ellagic_acid_is_two_gallic_acid_units_and_a_benzoic_acid() {
    let dimethylellagic_acid = Attributor::new()
        .attribute("COc1c(O)cc2c(=O)oc3c(OC)c(O)cc4c(=O)oc1c2c34")
        .expect("3,3'-di-O-methylellagic acid parses");
    assert_eq!(dimethylellagic_acid.carbons(Pathway::Shikimate), 14);
    assert_eq!(dimethylellagic_acid.carbons(Pathway::OneCarbon), 2);
    assert_eq!(dimethylellagic_acid.class(), Some(Class::BenzoicAcids));
}

#[test]
fn a_tropolone_of_a_monoterpene_is_not_a_tyrosine_ring() {
    let beta_thujaplicin = Attributor::new()
        .attribute("CC(C)c1ccc(O)c(=O)cc1")
        .expect("beta-thujaplicin parses");
    assert_eq!(beta_thujaplicin.carbons(Pathway::Shikimate), 0);
}

#[test]
fn a_saturated_seven_carbon_ring_with_two_oxygens_is_not_a_tropolone() {
    let hamigeran = Attributor::new()
        .attribute("CC(=O)OC1C(=O)C2(C)CCC3C2c2cc(C)c(Br)c(O)c2C1(O)C3(C)C")
        .expect("the hamigeran parses");
    assert_eq!(hamigeran.carbons(Pathway::Shikimate), 0);
}

#[test]
fn a_pseudoindoxyl_of_a_terpenoid_indole_alkaloid_keeps_its_tryptamine_and_secologanin_units() {
    let mitragynine_pseudoindoxyl = Attributor::new()
        .attribute("CCC1CN2CCC3(Nc4cccc(OC)c4C3=O)C2CC1C(=COC)C(=O)OC")
        .expect("mitragynine pseudoindoxyl parses");
    assert_eq!(mitragynine_pseudoindoxyl.carbons(Pathway::Shikimate), 10);
    assert_eq!(mitragynine_pseudoindoxyl.carbons(Pathway::Terpenoid), 10);
    assert_eq!(
        mitragynine_pseudoindoxyl.class(),
        Some(Class::TerpenoidIndoleAlkaloids)
    );
}

#[test]
fn an_indoxyl_that_carries_two_indole_rings_has_no_tryptamine_side_chain() {
    let trisindoline_isomer = Attributor::new()
        .attribute("O=C1c2ccccc2NC1(c1c[nH]c2ccccc12)c1c[nH]c2ccccc12")
        .expect("the bis-indolyl indoxyl parses");
    assert!(
        trisindoline_isomer
            .units()
            .iter()
            .all(|unit| unit.rule() != "pseudoindoxyl-c2n")
    );
}

#[test]
fn the_carboxyl_carbon_on_c_1_of_a_tetrahydroisoquinoline_does_not_make_an_arylglycine() {
    let isoquinoline_acid = Attributor::new()
        .attribute("OC(=O)C1NCCc2cc(O)c(O)cc21")
        .expect("the tetrahydroisoquinoline-1-carboxylic acid parses");
    assert!(
        isoquinoline_acid
            .units()
            .iter()
            .all(|unit| unit.rule() != "arylglycine")
    );
}

#[test]
fn an_amino_ketone_beside_an_aromatic_ring_is_not_an_arylglycine() {
    let oxoaporphine = Attributor::new()
        .attribute("O=C1c2ccccc2-c2c3c(cc4c2C1NC=C4)OCO3")
        .expect("the 7-oxo-dehydronoraporphine parses");
    assert!(
        oxoaporphine
            .units()
            .iter()
            .all(|unit| unit.rule() != "arylglycine")
    );
}

#[test]
fn a_methylene_between_two_oxygens_outside_an_aromatic_ring_is_a_one_carbon_unit() {
    let acetal = Attributor::new()
        .attribute("CCN1CC2(C)CCC(O)C34C5CC6C(OC)CC7(OCOC7(C(O)C23)C14)C5C6O")
        .expect("the diterpenoid alkaloid parses");
    assert_eq!(acetal.carbons(Pathway::OneCarbon), 2);
    assert_eq!(acetal.unassigned_carbons().len(), 0);
}

#[test]
fn a_methylene_between_a_nitrogen_and_an_oxygen_is_a_one_carbon_unit() {
    let oxazine = Attributor::new()
        .attribute("CNC(C)C1CCC2(C)C3CCC4C(=CC3=CCC12C)CCC1NCOCC14C")
        .expect("the steroidal alkaloid parses");
    assert_eq!(oxazine.carbons(Pathway::OneCarbon), 2);
}

#[test]
fn a_methylene_between_a_sulfur_and_a_nitrogen_is_a_one_carbon_unit() {
    let thioproline = Attributor::new()
        .attribute("OC(=O)C1CSCN1")
        .expect("thiazolidine-4-carboxylic acid parses");
    assert_eq!(thioproline.carbons(Pathway::OneCarbon), 1);
}

#[test]
fn a_benzylic_methylene_on_a_nitrogen_is_no_one_carbon_bridge() {
    let haemanthamine = Attributor::new()
        .attribute("COC1C=CC23c4cc5c(cc4CN(CC2O)C3C1)OCO5")
        .expect("haemanthamine parses");
    assert_eq!(haemanthamine.carbons(Pathway::OneCarbon), 2);
}

#[test]
fn the_methylene_of_diindolylmethane_is_no_one_carbon_bridge() {
    let diindolylmethane = Attributor::new()
        .attribute("c1ccc2c(Cc3c[nH]c4ccccc34)c[nH]c2c1")
        .expect("3,3'-diindolylmethane parses");
    assert_eq!(diindolylmethane.carbons(Pathway::OneCarbon), 0);
}

#[test]
fn a_urea_carbon_between_two_alkaloid_units_stays_unassigned() {
    let geleganidine_c = Attributor::new()
        .attribute("CC=C1CN(C(=O)N2CC(=CC)C3CC4OCC3C2CC42C(=O)N(OC)c3cc(OC)ccc32)C2CC3(C(=O)N(OC)c4ccccc43)C3CC1C2CO3")
        .expect("geleganidine C parses");
    assert_eq!(geleganidine_c.carbons(Pathway::OneCarbon), 3);
    assert_eq!(geleganidine_c.unassigned_carbons().len(), 1);
}

#[test]
fn the_terpenoid_parts_of_two_aspidospermane_units_bonded_together_are_two_units() {
    let voafrine_a = Attributor::new()
        .attribute("CCC12C=C(C3C=CC4(CC)CC(C(=O)OC)=C5Nc6ccccc6C56CCN3C46)CN3CCC4(C(=C(C(=O)OC)C1)Nc1ccccc14)C32")
        .expect("voafrine A parses");
    let secologanin: Vec<usize> = voafrine_a
        .units()
        .iter()
        .filter(|unit| unit.block() == BuildingBlock::Secologanin)
        .map(Unit::carbons)
        .collect();
    assert_eq!(secologanin, [10, 10]);
}

#[test]
fn an_akuammicine_unit_keeps_its_own_c_17_when_that_carbon_bonds_the_other_unit() {
    let calebassine = Attributor::new()
        .attribute("CC=C1C[N+]2(C)CCC34c5ccccc5N5C6C(C(C1CC32)C54O)N1c2ccccc2C23CC[N+]4(C)CC(=CC)C(CC24)C6C13O")
        .expect("calebassine parses");
    let secologanin: Vec<usize> = calebassine
        .units()
        .iter()
        .filter(|unit| unit.block() == BuildingBlock::Secologanin)
        .map(Unit::carbons)
        .collect();
    assert_eq!(secologanin, [9, 9]);
    assert_eq!(calebassine.carbons(Pathway::Terpenoid), 18);
}

#[test]
fn a_single_aspidospermane_reads_as_before() {
    let tabersonine = Attributor::new()
        .attribute("CCC12C=CCN3CCC4(C(=C(C(=O)OC)C1)Nc1ccccc14)C32")
        .expect("tabersonine parses");
    assert_eq!(tabersonine.carbons(Pathway::Terpenoid), 10);
    assert_eq!(tabersonine.carbons(Pathway::Shikimate), 10);
    assert_eq!(tabersonine.unassigned_carbons().len(), 0);
}

/// The acetate units of an attribution, each as its sorted atoms.
fn acetate_units(smiles: &str) -> Vec<Vec<usize>> {
    Attributor::new()
        .attribute(smiles)
        .expect("the structure parses")
        .units()
        .iter()
        .filter(|unit| unit.block() == BuildingBlock::C2)
        .map(|unit| {
            let mut atoms = unit.atoms().to_vec();
            atoms.sort_unstable();
            atoms
        })
        .collect()
}

/// A decarboxylated alkylresorcinol and where its starter unit lies.
struct Alkylresorcinol {
    name: &'static str,
    smiles: &'static str,
    /// The pairs of the starter chain, counted from its end, the last closing on the ring.
    starter: &'static [[usize; 2]],
    /// The two ring carbons beside the substituted one, of which one bore the carboxyl.
    beside: [usize; 2],
}

#[test]
fn the_ring_carbon_bearing_the_chain_of_a_resorcinol_is_one_unit_with_its_first_chain_carbon() {
    let cases = [
        Alkylresorcinol {
            name: "tetrahydrocannabinol",
            smiles: "CCCCCc1cc(O)c2c(c1)OC(C)(C)C1CCC(C)=CC21",
            starter: &[[0, 1], [2, 3], [4, 5]],
            beside: [6, 11],
        },
        Alkylresorcinol {
            name: "cannabidiol",
            smiles: "CCCCCC1=CC(=C(C(=C1)O)C2C=C(CCC2C(=C)C)C)O",
            starter: &[[0, 1], [2, 3], [4, 5]],
            beside: [6, 10],
        },
        Alkylresorcinol {
            name: "olivetol",
            smiles: "CCCCCc1cc(O)cc(O)c1",
            starter: &[[0, 1], [2, 3], [4, 5]],
            beside: [6, 12],
        },
        Alkylresorcinol {
            name: "orcinol",
            smiles: "Cc1cc(O)cc(O)c1",
            starter: &[[0, 1]],
            beside: [2, 8],
        },
    ];
    for Alkylresorcinol {
        name,
        smiles,
        starter,
        beside,
    } in cases
    {
        let units = acetate_units(smiles);
        for pair in starter {
            assert!(
                units.contains(&pair.to_vec()),
                "{name}: atoms {pair:?} form no acetate unit, units {units:?}"
            );
        }
        let single: Vec<&Vec<usize>> = units.iter().filter(|atoms| atoms.len() == 1).collect();
        assert!(
            single.len() == 1 && beside.contains(&single[0][0]),
            "{name}: the one-carbon acetate unit is not beside the substituted ring carbon, units {units:?}"
        );
    }
}
