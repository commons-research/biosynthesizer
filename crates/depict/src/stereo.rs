use chematic_core::{AtomIdx, Molecule};
use smiles_rs::prelude::Smiles;

use crate::{BondOrder, DepictError, Depiction, Point, StereoStyle};

const MIN_PROJECTED_AREA: f64 = 1e-6;

/// Assigns a wedge or hash only when the projected ligand order is unambiguous.
pub(super) fn assign(
    graph: &Smiles,
    molecule: &Molecule,
    depiction: &mut Depiction,
) -> Result<(), DepictError> {
    for (center, atom) in graph.nodes().iter().enumerate() {
        if atom.chirality().is_none() {
            continue;
        }
        let neighbors = molecule.neighbor_slice(AtomIdx(u32::try_from(center)?));
        if !matches!(neighbors.len(), 3 | 4) {
            continue;
        }
        let mut ligands = [None; 4];
        for (slot, (neighbor, _)) in ligands.iter_mut().zip(neighbors) {
            *slot = Some(usize::try_from(neighbor.0)?);
        }
        let Some(anticlockwise) = graph.tetrahedral_neighbors_anticlockwise(center, ligands) else {
            continue;
        };
        let positions = ligands.map(|ligand| depiction.atoms[ligand.unwrap_or(center)].position);
        let mut best = None;
        for (slot, &(neighbor, bond_index)) in neighbors.iter().enumerate() {
            let index = usize::try_from(bond_index.0)?;
            let bond = &depiction.bonds[index];
            if bond.order != BondOrder::Single || bond.stereo.is_some() {
                continue;
            }
            let [first, second, third] =
                core::array::from_fn(|offset| positions[(slot + offset + 1) % 4]);
            let area = projected_area(first, second, third);
            if area.abs() < MIN_PROJECTED_AREA {
                continue;
            }
            let terminal = graph.nodes()[usize::try_from(neighbor.0)?]
                .chirality()
                .is_none();
            let outside_ring = bond.ring_side.is_none();
            let rank = (terminal, outside_ring, area.abs());
            if best.is_none_or(|(previous, _, _)| rank > previous) {
                // An odd rotation reverses the ligand order. A negative area is anticlockwise in SVG.
                let expected = anticlockwise ^ (slot % 2 == 1);
                let stereo = if area.is_sign_negative() == expected {
                    StereoStyle::Wedge { center }
                } else {
                    StereoStyle::Hash { center }
                };
                best = Some((rank, index, stereo));
            }
        }
        if let Some((_, index, stereo)) = best {
            depiction.bonds[index].stereo = Some(stereo);
        }
    }
    Ok(())
}

/// Returns twice the signed area of a planar triangle.
fn projected_area(first: Point, second: Point, third: Point) -> f64 {
    (second.x - first.x) * (third.y - first.y) - (second.y - first.y) * (third.x - first.x)
}
