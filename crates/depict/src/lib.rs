#![doc = include_str!("../README.md")]

mod layout;
mod stereo;
mod svg;

pub use svg::{HighlightGroup, centroid, render_svg};

use chematic_core::molecule::MolError;
use smiles_rs::SmilesErrorWithSpan;
use thiserror::Error;

/// A position in nominal bond-length units with the vertical axis pointing down.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Point {
    /// Horizontal coordinate.
    pub x: f64,
    /// Vertical coordinate.
    pub y: f64,
}

/// Drawing data for an atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Atom {
    /// Position of the atom in the drawing.
    pub position: Point,
    /// Chemical element symbol.
    pub element: &'static str,
    /// Formal charge in elementary-charge units.
    pub formal_charge: i8,
    /// Number of hydrogens inferred from valence.
    pub implicit_hydrogens: u8,
    /// Number of hydrogens specified in brackets without separate atom indices.
    pub bracket_hydrogens: u8,
    /// Mass number for a specified isotope.
    pub isotope: Option<u16>,
    /// Whether the skeletal formula displays this atom's label.
    pub draw_label: bool,
    hydrogen_left: bool,
}

/// Chemical bond order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondOrder {
    /// Single bond.
    Single,
    /// Double bond.
    Double,
    /// Triple bond.
    Triple,
    /// Aromatic bond drawn with an inner dashed line.
    Aromatic,
}

/// A tetrahedral bond style with its narrow end at `center`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StereoStyle {
    /// Solid wedge pointing towards the viewer.
    Wedge {
        /// Atom index at the narrow end.
        center: usize,
    },
    /// Hashed wedge pointing away from the viewer.
    Hash {
        /// Atom index at the narrow end.
        center: usize,
    },
}

/// Drawing data for a bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bond {
    /// Atom indices in the depiction.
    pub atoms: [usize; 2],
    /// Chemical bond order.
    pub order: BondOrder,
    /// Tetrahedral bond style where available.
    pub stereo: Option<StereoStyle>,
    ring_side: Option<RingSide>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RingSide {
    Positive,
    Negative,
}

/// The atom and bond drawing data for a molecular structure.
#[derive(Debug, Clone, PartialEq)]
pub struct Depiction {
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
}

impl Depiction {
    /// Atoms in the node order of [`smiles_rs`].
    #[must_use]
    pub fn atoms(&self) -> &[Atom] {
        &self.atoms
    }

    /// Bonds with endpoints that index [`Self::atoms`].
    #[must_use]
    pub fn bonds(&self) -> &[Bond] {
        &self.bonds
    }
}

/// Why a molecular structure could not be depicted.
#[derive(Debug, Error)]
pub enum DepictError {
    /// The SMILES parser rejected the input.
    #[error("invalid SMILES: {0}")]
    InvalidSmiles(SmilesErrorWithSpan),
    /// The input contains no atoms.
    #[error("cannot depict an empty molecule")]
    Empty,
    /// An element is unavailable in the layout engine.
    #[error("unsupported element at atom {index}")]
    UnsupportedElement {
        /// Atom index in the input graph.
        index: usize,
    },
    /// A bond order is unavailable in the renderer.
    #[error("unsupported bond order between atoms {} and {}", .atoms[0], .atoms[1])]
    UnsupportedBond {
        /// Atom indices in the input graph.
        atoms: [usize; 2],
    },
    /// The atom or bond count exceeds the layout engine's index space.
    #[error("molecular graph exceeds the supported index space")]
    GraphTooLarge(#[from] core::num::TryFromIntError),
    /// The layout engine rejected the parsed molecular graph.
    #[error("cannot build layout graph: {0}")]
    Graph(#[from] MolError),
    /// The layout engine generated a non-finite coordinate.
    #[error("molecular layout produced non-finite coordinates")]
    NonFiniteLayout,
}

/// Computes a planar skeletal depiction of a SMILES string.
///
/// # Errors
/// Returns an error for invalid SMILES, unsupported molecular graphs or a non-finite layout.
pub fn depict(smiles: &str) -> Result<Depiction, DepictError> {
    layout::depict(&smiles.parse().map_err(DepictError::InvalidSmiles)?)
}

/// Computes a planar skeletal depiction of a parsed molecule, whose atom ids it keeps.
///
/// # Errors
/// Returns an error for unsupported molecular graphs or a non-finite layout.
pub fn depict_molecule(molecule: &smiles_rs::Smiles) -> Result<Depiction, DepictError> {
    layout::depict(molecule)
}
