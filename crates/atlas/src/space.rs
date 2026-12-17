//! Places structures by structural similarity, on a spanning forest of their nearest neighbours.
//!
//! The chain is that of TMAP (Probst and Reymond 2020, DOI 10.1186/s13321-020-0416-x). Each
//! structure gets a MAP4 sketch, the sketches closest to it are found, the minimum spanning
//! forest of that neighbour graph is kept, and the forest is laid out.

use finge_rs::{Map4Fingerprint, SmilesRdkitScratch};
use geometric_traits::{
    impls::ValuedCSR2D,
    prelude::*,
    traits::algorithms::fmme::{MixerConfig, layout_graph},
};
use hnsw_rs::prelude::{Distance, Hnsw};
use rayon::prelude::*;
use smiles_rs::smiles::Smiles;

const REGISTERS: usize = 512;
const NEIGHBOURS: usize = 20;
const LINKS: usize = 16;
const LAYERS: usize = 16;
const CONSTRUCTION_WIDTH: usize = 200;
const SEARCH_WIDTH: usize = 100;

type Sketch = [u32; REGISTERS];

/// Structures placed by structural similarity.
#[derive(Debug, Clone, PartialEq)]
pub struct Space {
    /// Position of each structure, in the order they were given, inside the square that spans
    /// -0.5 to 0.5 on both axes. A structure that could not be read has none.
    pub positions: Vec<Option<[f32; 2]>>,
    /// Branches of the spanning forest, each a pair of structures by their place in the order given.
    pub edges: Vec<[usize; 2]>,
}

/// Share of the registers on which two sketches differ, which estimates their Jaccard distance.
#[derive(Clone, Copy)]
struct RegisterDistance;

impl Distance<u32> for RegisterDistance {
    fn eval(&self, left: &[u32], right: &[u32]) -> f32 {
        let differing: u16 = left
            .iter()
            .zip(right)
            .map(|(left, right)| u16::from(left != right))
            .sum();
        let registers = u16::try_from(left.len()).expect("a sketch holds 512 registers");
        f32::from(differing) / f32::from(registers)
    }
}

/// Sketches the structures that can be read, each with its place in `structures`.
fn sketches<S: AsRef<str> + Sync>(structures: &[S]) -> Vec<(usize, Sketch)> {
    structures
        .par_iter()
        .enumerate()
        .map_init(SmilesRdkitScratch::default, |scratch, (place, text)| {
            let molecule: Smiles = text.as_ref().parse().ok()?;
            let graph = scratch.try_prepare(&molecule).ok()?;
            let sketch = Map4Fingerprint::default().minhash::<_, u32, REGISTERS>(&graph);
            Some((place, sketch.into_words()))
        })
        .flatten()
        .collect()
}

/// Lists each pair of a sketch and one of its nearest neighbours once, with their distance, in ascending order of the pair.
fn neighbour_pairs(sketches: &[(usize, Sketch)]) -> Vec<(usize, usize, f64)> {
    let index = Hnsw::<u32, RegisterDistance>::new(
        LINKS,
        sketches.len(),
        LAYERS,
        CONSTRUCTION_WIDTH,
        RegisterDistance,
    );
    // One sketch after the other, since an index filled by several threads differs from run to run.
    for (node, (_, sketch)) in sketches.iter().enumerate() {
        index.insert((sketch.as_slice(), node));
    }
    let mut pairs: Vec<(usize, usize, f64)> = sketches
        .par_iter()
        .enumerate()
        .flat_map_iter(|(node, (_, sketch))| {
            index
                .search(sketch, NEIGHBOURS + 1, SEARCH_WIDTH)
                .into_iter()
                .filter(move |neighbour| neighbour.d_id != node)
                .map(move |neighbour| {
                    (
                        node.min(neighbour.d_id),
                        node.max(neighbour.d_id),
                        f64::from(neighbour.distance),
                    )
                })
        })
        .collect();
    pairs.sort_unstable_by_key(|&(left, right, _)| (left, right));
    pairs.dedup_by_key(|&mut (left, right, _)| (left, right));
    pairs
}

/// Lays out the structures written as SMILES strings.
///
/// The same structures in the same order get the same positions on every run.
///
/// # Panics
///
/// Panics when the neighbour graph is refused as a graph, which its construction excludes:
/// the pairs are distinct, sorted and within the number of sketches, and every distance is finite.
#[must_use]
pub fn lay_out<S: AsRef<str> + Sync>(structures: &[S]) -> Space {
    let sketches = sketches(structures);
    let mut space = Space {
        positions: vec![None; structures.len()],
        edges: Vec::new(),
    };
    if sketches.is_empty() {
        return space;
    }
    let pairs = neighbour_pairs(&sketches);
    let graph: ValuedCSR2D<usize, usize, usize, f64> =
        GenericEdgesBuilder::<_, ValuedCSR2D<usize, usize, usize, f64>>::default()
            .expected_number_of_edges(pairs.len())
            .expected_shape((sketches.len(), sketches.len()))
            .edges(pairs.into_iter())
            .build()
            .expect("sorted distinct pairs within the number of sketches build a graph");
    let forest = graph
        .minimum_spanning_tree_kruskal()
        .expect("a square graph with finite distances has a spanning forest");
    let branches: Vec<(usize, usize)> = (0..sketches.len())
        .filter(|&node| !forest.is_root(node))
        .map(|node| (node, forest.parent(node)))
        .collect();
    let coordinates = layout_graph::<f32>(sketches.len(), &branches, &MixerConfig::default());
    for (&(place, _), &position) in sketches.iter().zip(coordinates.as_chunks::<2>().0) {
        space.positions[place] = Some(position);
    }
    space.edges = branches
        .into_iter()
        .map(|(node, parent)| [sketches[node].0, sketches[parent].0])
        .collect();
    space
}
