//! The acetate units of aromatic polyketides, read along the folded poly-beta-keto chain.

use biosynthesizer::{Attributor, BuildingBlock};

/// The acetate units of an attribution, each as its sorted atoms, in sorted order.
fn acetate_units(smiles: &str) -> Vec<Vec<usize>> {
    let mut units: Vec<Vec<usize>> = Attributor::new()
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
        .collect();
    units.sort_unstable();
    units
}

fn sorted(units: &[&[usize]]) -> Vec<Vec<usize>> {
    let mut units: Vec<Vec<usize>> = units
        .iter()
        .map(|atoms| {
            let mut atoms = atoms.to_vec();
            atoms.sort_unstable();
            atoms
        })
        .collect();
    units.sort_unstable();
    units
}

/// Dewick (2009), p. 102, fig. 3.72, marks the seven intact acetate units of alternariol.
///
/// The methyl and the biaryl bond each join two carbons of one unit, and no carbon stands alone.
#[test]
fn alternariol_has_the_seven_intact_acetate_units_of_its_c14_chain() {
    assert_eq!(
        acetate_units("CC1=CC(=CC2=C1C3=C(C(=CC(=C3)O)O)C(=O)O2)O"),
        sorted(&[
            &[0, 1],
            &[2, 3],
            &[4, 5],
            &[6, 7],
            &[11, 12],
            &[9, 10],
            &[8, 15],
        ])
    );
}

/// Dewick (2009), p. 103 to 104, fig. 3.75, folds emodin from an acetyl starter and seven malonyl
/// units, and derives it from endocrocin by losing the carboxyl beside a phenol.
///
/// The ring carbon between the methyl and the hydroxyl, atom 2, is left of the lost carboxyl unit.
#[test]
fn emodin_loses_the_carboxyl_beside_the_phenol_of_its_methyl_ring() {
    assert_eq!(
        acetate_units("Cc1cc(O)c2c(c1)C(=O)c1cc(O)cc(O)c1C2=O"),
        sorted(&[
            &[0, 1],
            &[6, 7],
            &[8, 10],
            &[11, 12],
            &[14, 15],
            &[17, 18],
            &[3, 5],
            &[2],
        ])
    );
}

/// Dewick (2009), p. 314, fig. 6.4, joins acetyl-CoA to the N-methylpyrrolinium cation by a
/// Mannich reaction, extends it with a second acetyl-CoA, and gives hygrine by losing the carboxyl.
///
/// The ring methylene stays with the carbonyl of the first acetate, and the methyl is what
/// remains of the second.
#[test]
fn hygrine_keeps_its_first_acetate_and_the_methyl_of_its_second() {
    assert_eq!(acetate_units("CN1CCCC1CC(C)=O"), sorted(&[&[6, 7], &[8]]));
}

/// Dewick (2009), p. 123, fig. 3.96, builds norsolorinic acid from a hexanoyl starter and seven
/// malonyl units, keeping all twenty carbons.
#[test]
fn norsolorinic_acid_keeps_ten_acetate_units_along_its_c20_chain() {
    assert_eq!(
        acetate_units("CCCCCC(=O)C1=C(C=C2C(=C1O)C(=O)C3=C(C2=O)C=C(C=C3O)O)O"),
        sorted(&[
            &[0, 1],
            &[2, 3],
            &[4, 5],
            &[7, 12],
            &[11, 14],
            &[16, 23],
            &[21, 22],
            &[17, 20],
            &[10, 18],
            &[8, 9],
        ])
    );
}
