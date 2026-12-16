use chematic_core::{
    Atom as LayoutAtom, AtomIdx, BondOrder as LayoutOrder, Element, Molecule, MoleculeBuilder,
};
use chematic_depict::{BOND_LEN, compute_layout};
use chematic_perception::find_sssr_shared;
use smiles_rs::{bond::Bond as ParsedBond, prelude::Smiles};

use crate::{Atom, Bond, BondOrder, DepictError, Depiction, Point, RingSide, stereo};

pub(super) fn depict(text: &str) -> Result<Depiction, DepictError> {
    let graph = Smiles::from_str(text).map_err(DepictError::InvalidSmiles)?;
    if graph.nodes().is_empty() {
        return Err(DepictError::Empty);
    }
    let (molecule, bonds) = layout_graph(&graph)?;
    let atoms = layout_atoms(&graph, &molecule)?;
    let mut depiction = Depiction { atoms, bonds };
    place_hydrogens(&graph, &mut depiction.atoms);
    place_ring_lines(&molecule, &mut depiction)?;
    stereo::assign(&graph, &molecule, &mut depiction)?;
    Ok(depiction)
}

/// Translates the parsed graph into layout indices and preserves them in the output bonds.
fn layout_graph(graph: &Smiles) -> Result<(Molecule, Vec<Bond>), DepictError> {
    let bond_count = graph.number_of_bonds();
    u32::try_from(graph.nodes().len())?;
    u32::try_from(bond_count)?;

    let mut builder = MoleculeBuilder::with_capacity(graph.nodes().len(), bond_count);
    for (index, atom) in graph.nodes().iter().enumerate() {
        let element = atom
            .element()
            .and_then(|element| Element::from_symbol(element.as_ref()))
            .ok_or(DepictError::UnsupportedElement { index })?;
        builder.add_atom(LayoutAtom {
            aromatic: atom.aromatic(),
            charge: atom.charge_value(),
            hydrogen_count: atom.is_bracket_atom().then(|| atom.hydrogen_count()),
            isotope: atom.isotope_mass_number(),
            ..LayoutAtom::new(element)
        });
    }

    let mut bonds = Vec::with_capacity(bond_count);
    for edge in graph.nodes().iter().enumerate().flat_map(|(index, _)| {
        graph
            .edges_for_node(index)
            .filter(|edge| edge.source() < edge.target())
    }) {
        let atoms = edge.endpoints();
        let order = if edge.is_aromatic() {
            BondOrder::Aromatic
        } else {
            match edge.bond() {
                ParsedBond::Single | ParsedBond::Up | ParsedBond::Down => BondOrder::Single,
                ParsedBond::Double => BondOrder::Double,
                ParsedBond::Triple => BondOrder::Triple,
                ParsedBond::Quadruple => return Err(DepictError::UnsupportedBond { atoms }),
            }
        };
        let [source, target] = atoms;
        let source = AtomIdx(u32::try_from(source)?);
        let target = AtomIdx(u32::try_from(target)?);
        let layout_order = match order {
            BondOrder::Single => LayoutOrder::Single,
            BondOrder::Double => LayoutOrder::Double,
            BondOrder::Triple => LayoutOrder::Triple,
            BondOrder::Aromatic => LayoutOrder::Aromatic,
        };
        let index = builder.add_bond(source, target, layout_order)?;
        match edge.bond() {
            ParsedBond::Up => builder.set_bond_direction(index, LayoutOrder::Up),
            ParsedBond::Down => builder.set_bond_direction(index, LayoutOrder::Down),
            _ => (),
        }
        bonds.push(Bond {
            atoms,
            order,
            stereo: None,
            ring_side: None,
        });
    }
    Ok((builder.build(), bonds))
}

/// Computes normalized coordinates and atom display data.
fn layout_atoms(graph: &Smiles, molecule: &Molecule) -> Result<Vec<Atom>, DepictError> {
    let layout = compute_layout(molecule);
    let atoms = molecule
        .atoms()
        .zip(layout.coords)
        .zip(graph.implicit_hydrogen_counts())
        .map(|(((index, atom), point), &implicit_hydrogens)| {
            let draw_label = atom.element != Element::C
                || atom.charge != 0
                || atom.isotope.is_some()
                || molecule.degree(index) == 0;
            Atom {
                position: Point {
                    x: point.x / BOND_LEN,
                    y: point.y / BOND_LEN,
                },
                element: atom.element.symbol(),
                formal_charge: atom.charge,
                implicit_hydrogens,
                bracket_hydrogens: atom.hydrogen_count.unwrap_or(0),
                isotope: atom.isotope,
                draw_label,
                hydrogen_left: false,
            }
        })
        .collect::<Vec<_>>();
    if atoms
        .iter()
        .any(|atom| !atom.position.x.is_finite() || !atom.position.y.is_finite())
    {
        return Err(DepictError::NonFiniteLayout);
    }

    Ok(atoms)
}

/// Chooses the inside of each ring for offset bond strokes.
fn place_ring_lines(molecule: &Molecule, depiction: &mut Depiction) -> Result<(), DepictError> {
    let rings = find_sssr_shared(molecule);
    for ring in rings.rings() {
        let mut sum = Point::default();
        for atom in ring {
            let position = depiction.atoms[usize::try_from(atom.0)?].position;
            sum.x += position.x;
            sum.y += position.y;
        }
        let count = f64::from(u32::try_from(ring.len())?);
        let center = Point {
            x: sum.x / count,
            y: sum.y / count,
        };
        for (&first, &second) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            if let Some((index, _)) = molecule.bond_between(first, second) {
                let bond = &mut depiction.bonds[usize::try_from(index.0)?];
                if bond.ring_side.is_none() {
                    let [start, end] = bond.atoms.map(|index| depiction.atoms[index].position);
                    let cross = (end.x - start.x) * (center.y - start.y)
                        - (end.y - start.y) * (center.x - start.x);
                    bond.ring_side = Some(if cross.is_sign_positive() {
                        RingSide::Positive
                    } else {
                        RingSide::Negative
                    });
                }
            }
        }
    }
    Ok(())
}

/// Places hydrogens on the side with less bond traffic.
fn place_hydrogens(graph: &Smiles, atoms: &mut [Atom]) {
    for index in (0..atoms.len()).filter(|&index| {
        graph.implicit_hydrogen_count(index) > 0 || graph.nodes()[index].hydrogen_count() > 0
    }) {
        let atom = atoms[index];
        if atom.draw_label {
            let crowding: f64 = graph
                .edges_for_node(index)
                .map(|edge| {
                    let neighbor = atoms[edge.target()].position;
                    let horizontal = neighbor.x - atom.position.x;
                    let length = horizontal.hypot(neighbor.y - atom.position.y);
                    if length > 0.0 {
                        horizontal / length
                    } else {
                        0.0
                    }
                })
                .sum();
            atoms[index].hydrogen_left = crowding > 0.0;
        }
    }
}
