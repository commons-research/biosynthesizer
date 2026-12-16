//! Molecular layout contract tests.

use std::collections::BTreeSet;

use biosynthesizer_depict::{BondOrder, DepictError, StereoStyle, depict};
use smiles_rs::prelude::Smiles;

#[test]
fn layout_keeps_the_attribution_atom_indices() {
    for entry in include_str!("samples.tsv").lines() {
        let (name, text) = entry.split_once('\t').expect("sample name and SMILES");
        let graph =
            Smiles::from_str(text).unwrap_or_else(|error| panic!("{name}: {}", error.render(text)));
        let depiction = depict(text).unwrap_or_else(|error| panic!("{name}: {error}"));

        let expected_atoms = graph.nodes().iter().map(|atom| {
            (
                atom.element().expect("concrete element").to_string(),
                atom.charge_value(),
            )
        });
        let actual_atoms = depiction
            .atoms()
            .iter()
            .map(|atom| (atom.element.to_owned(), atom.formal_charge));
        assert!(actual_atoms.eq(expected_atoms), "{name}");

        let expected_bonds: BTreeSet<_> = graph
            .nodes()
            .iter()
            .enumerate()
            .flat_map(|(index, _)| graph.edges_for_node(index))
            .map(|edge| sorted(edge.endpoints()))
            .collect();
        let actual_bonds: BTreeSet<_> = depiction
            .bonds()
            .iter()
            .map(|bond| sorted(bond.atoms))
            .collect();
        assert_eq!(actual_bonds, expected_bonds, "{name}");
        for (index, atom) in depiction.atoms().iter().enumerate() {
            assert!(
                atom.position.x.is_finite() && atom.position.y.is_finite(),
                "{name}, atom {index}"
            );
            for other in &depiction.atoms()[..index] {
                assert!(
                    (atom.position.x - other.position.x).hypot(atom.position.y - other.position.y)
                        > 1e-9,
                    "{name}, coincident atoms at {:?}",
                    atom.position
                );
            }
        }
    }
}

#[test]
fn invalid_smiles_retains_the_parse_error() {
    let Err(DepictError::InvalidSmiles(error)) = depict("C1") else {
        panic!("expected a spanned SMILES error");
    };
    assert!(error.render("C1").contains("C1"));
}

#[test]
fn tetrahedral_enantiomers_use_opposite_wedges() {
    for [anticlockwise, clockwise] in [
        ["F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I"],
        ["F[C@H](Cl)Br", "F[C@@H](Cl)Br"],
    ] {
        let stereo = |text| {
            let depiction = depict(text).expect("tetrahedral molecule");
            let drawn: Vec<_> = depiction
                .bonds()
                .iter()
                .filter_map(|bond| bond.stereo.map(|style| (bond.atoms, style)))
                .collect();
            assert_eq!(drawn.len(), 1);
            assert!(drawn[0].0.contains(&1));
            drawn[0]
        };
        let (first_bond, first_style) = stereo(anticlockwise);
        let (second_bond, second_style) = stereo(clockwise);
        assert_eq!(first_bond, second_bond);
        assert!(matches!(
            (first_style, second_style),
            (
                StereoStyle::Wedge { center: 1 },
                StereoStyle::Hash { center: 1 }
            ) | (
                StereoStyle::Hash { center: 1 },
                StereoStyle::Wedge { center: 1 }
            )
        ));
    }
}

#[test]
fn directional_alkene_markers_shape_geometry_without_wedges() {
    let same_side = |text| {
        let depiction = depict(text).expect("difluoroethene");
        assert_eq!(depiction.bonds()[1].order, BondOrder::Double);
        assert!(depiction.bonds().iter().all(|bond| bond.stereo.is_none()));
        let positions: Vec<_> = depiction.atoms().iter().map(|atom| atom.position).collect();
        let side = |index: usize| {
            let [start, end] = [positions[1], positions[2]];
            let position = positions[index];
            ((end.x - start.x) * (position.y - start.y)
                - (end.y - start.y) * (position.x - start.x))
                .is_sign_positive()
        };
        side(0) == side(3)
    };
    assert!(!same_side("F/C=C/F"));
    assert!(same_side("F/C=C\\F"));
}

#[test]
fn disconnected_counterion_sits_beside_the_first_fragment() {
    let depiction = depict("CC(=O)[O-].[Na+]").expect("sodium acetate");
    let (counterion, anion) = depiction.atoms().split_last().expect("nonempty salt");
    assert!(
        anion
            .iter()
            .all(|atom| atom.position.x < counterion.position.x)
    );
    assert_eq!(counterion.formal_charge, 1);
}

fn sorted(mut endpoints: [usize; 2]) -> [usize; 2] {
    endpoints.sort_unstable();
    endpoints
}
