//! Data model and queries of an atlas that orders the structures of a structure-organism table
//! by class, by building blocks and by taxonomy.
//!
//! `index.json` holds an [`Index`], `pairs.bin` lists for every taxon the
//! structures found in it as little-endian `u32` indices, and `shares.bin` holds [`PATHWAY_COUNT`]
//! bytes per structure, the fraction of its carbons each pathway supplies scaled to 255.
//! `classes.bin` holds one byte per structure, the position of its class in [`Index::classes`],
//! or 255 for a structure without a class.
//! Structure details are split into `structures/<chunk>.json` files, each a list of [`Detail`].
//! The structure index of each Wikidata item is split into `wikidata/<shard>.json` files, each an
//! object from identifier to index, the shard of an item given by [`wikidata_shard`].
//! When [`Index::has_space`] is set, `space.bin` stores two little-endian `f32` coordinates per
//! structure, with two `NaN` values for an unplaced structure. `tree.bin` stores two little-endian
//! `u32` structure indices per branch.

#[cfg(feature = "build")]
pub mod assemble;
#[cfg(feature = "build")]
pub mod build;
#[cfg(feature = "build")]
pub mod space;

use core::ops::Range;
use std::sync::Arc;

use serde::{Deserialize, Serialize};

/// Number of share bytes stored for one structure, one per pathway of [`Index::pathways`].
pub const PATHWAY_COUNT: usize = 7;

pub(crate) const NO_CLASS: u8 = u8::MAX;

/// Must stay the position of the formula among the labels `build::lineage` writes for a structure.
const FORMULA_DEPTH: usize = 2;

/// Provenance of the table an atlas was built from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Source {
    /// Title of the dataset.
    pub title: String,
    /// Address of a page that describes the dataset.
    pub link: String,
    /// Licence the dataset is distributed under.
    pub licence: String,
    /// Number of distinct structure-organism pairs.
    pub pairs: usize,
    /// Number of distinct organisms.
    pub organisms: usize,
}

/// One node of the biosynthetic hierarchy.
///
/// From the top, the levels are the pathways that supply the core skeleton of a structure, the
/// building blocks of that skeleton, the number of units of each, and the partners that hang on
/// the core through esters or ethers.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Origin {
    /// Pathways such as `acetate + shikimate`, blocks such as `C6C3 + C2`, their numbers such as
    /// `C6C3 + 3 × C2`, or partners such as `partners C2, C6C1`.
    pub label: String,
    /// Position of the wider node in [`Index::origins`], absent for a top node.
    pub parent: Option<usize>,
    /// Indices of the node's structures, which include those of the nodes below it.
    pub structures: Range<usize>,
    /// Most specific Dewick class shared by more than half of the node's structures.
    #[serde(default)]
    pub class: Option<OriginClass>,
}

/// A Dewick class and its support among the structures of an origin node.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OriginClass {
    /// Full class lineage, with names separated by ` > `.
    pub lineage: String,
    /// Number of structures belonging to this class, including its descendants.
    pub structures: usize,
}

impl OriginClass {
    /// Returns the last name in the class lineage.
    #[must_use]
    pub fn name(&self) -> &str {
        self.lineage
            .rsplit_once(" > ")
            .map_or(self.lineage.as_str(), |(_, name)| name)
    }
}

/// One class of the class tree, a chapter or a section of Dewick or a class added from a later work.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClassNode {
    /// Name, such as `lignans`.
    pub name: String,
    /// Position of the wider class in [`Index::classes`], absent for a chapter.
    pub parent: Option<usize>,
}

/// One node of the taxonomic tree, from the root down to an organism.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Taxon {
    /// Scientific name.
    pub name: String,
    /// Rank, `organism` for a leaf.
    pub rank: String,
    /// Position of the parent in [`Index::taxa`], absent for the root.
    pub parent: Option<usize>,
    /// Slice of the pair file that lists the structures of this taxon and of every taxon below it.
    pub pairs: Range<usize>,
    /// Wikidata identifier of an organism.
    pub wikidata: Option<String>,
}

/// The hierarchies of an atlas.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Index {
    /// Where the data comes from.
    pub source: Source,
    /// Pathway names in the order of the share bytes.
    pub pathways: Vec<String>,
    /// Every class in the order of the book, each after the class it belongs to, whether or not
    /// a structure is filed under it.
    #[serde(default)]
    pub classes: Vec<ClassNode>,
    /// Nodes of the biosynthetic hierarchy in depth-first order, siblings largest first.
    pub origins: Vec<Origin>,
    /// Taxa in depth-first order, the root first.
    pub taxa: Vec<Taxon>,
    /// Number of structures.
    pub structure_count: usize,
    /// Number of structures per detail file.
    pub chunk_size: usize,
    /// Number of files the Wikidata lookup is split into.
    pub wikidata_shards: usize,
    /// Whether the atlas includes `space.bin` and `tree.bin`.
    #[serde(default)]
    pub has_space: bool,
}

/// Number of a Wikidata item identifier, such as 411346 for `Q411346`, or `None` for anything else.
#[must_use]
pub fn wikidata_item_number(identifier: &str) -> Option<u64> {
    let digits = identifier.strip_prefix('Q')?;
    if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
        return None;
    }
    digits.parse().ok()
}

/// Lookup file of `identifier` among `shards` files, `None` when it names no Wikidata item or `shards` is zero.
#[must_use]
pub fn wikidata_shard(identifier: &str, shards: usize) -> Option<usize> {
    let shard = wikidata_item_number(identifier)?.checked_rem(u64::try_from(shards).ok()?)?;
    usize::try_from(shard).ok()
}

/// What a detail file records about one structure.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Detail {
    /// Structure as a SMILES string.
    pub smiles: String,
    /// Common name, empty when the source gives none.
    pub name: String,
    /// Wikidata identifier.
    pub wikidata: String,
    /// Class lineage, such as `alkaloids > purine alkaloids`, empty without a class.
    pub class: String,
    /// Carbon count of each pathway, such as `shikimate:9;acetate:6`.
    pub pathways: String,
    /// Number of units of each block in the whole structure as a reader sees it, such as
    /// `C6C3 + 3 × C2 + sugar`, empty for a structure without a building block.
    pub formula: String,
}

/// Reasons the files of an atlas do not fit together.
#[derive(Debug, thiserror::Error)]
pub enum AtlasError {
    /// The pair file does not hold whole `u32` values.
    #[error("the pair file holds {0} bytes, which is not a multiple of four")]
    PairLength(usize),
    /// The share file does not hold one record per structure.
    #[error("the share file holds {found} bytes where {expected} are needed")]
    ShareLength {
        /// Bytes found.
        found: usize,
        /// Bytes the index calls for.
        expected: usize,
    },
    /// A pair names a structure the index does not know.
    #[error("a pair names structure {structure} of {count}")]
    UnknownStructure {
        /// Index read from the pair file.
        structure: u32,
        /// Number of structures in the index.
        count: usize,
    },
    /// A taxon points outside the pair file or names a parent that does not precede it.
    #[error("taxon {0} does not fit the pair file or the tree")]
    Taxon(usize),
    /// A node of the biosynthetic hierarchy reaches outside its parent or names a parent that does not precede it.
    #[error("origin {0} does not fit the structures or the hierarchy")]
    Origin(usize),
    /// The class file does not hold one byte per structure.
    #[error("the class file holds {found} bytes where {expected} are needed")]
    ClassLength {
        /// Bytes found.
        found: usize,
        /// Bytes the index calls for.
        expected: usize,
    },
    /// A structure is filed under a class the index does not know.
    #[error("structure {structure} is filed under class {class} of {count}")]
    UnknownClass {
        /// Index of the structure.
        structure: usize,
        /// Byte read from the class file.
        class: u8,
        /// Number of classes in the index.
        count: usize,
    },
    /// A class names a parent that does not precede it.
    #[error("class {0} does not fit the class tree")]
    Class(usize),
    /// The position file does not hold two coordinates per structure.
    #[error("the position file holds {bytes} bytes for {count} structures")]
    SpaceLength {
        /// Bytes found.
        bytes: usize,
        /// Number of structures in the index.
        count: usize,
    },
    /// The branch file does not hold whole pairs of `u32` indices.
    #[error("the branch file holds {0} bytes, which is not a multiple of eight")]
    TreeLength(usize),
    /// A branch names a structure outside the index.
    #[error("a branch names structure {structure} of {count}")]
    UnknownBranchStructure {
        /// Index read from the branch file.
        structure: u32,
        /// Number of structures in the index.
        count: usize,
    },
    /// A branch touches a structure without a position.
    #[error("a branch touches unplaced structure {0}")]
    UnplacedBranchStructure(usize),
}

/// Positions and branches of the chemical-space layout, indexed in atlas order.
#[derive(Debug, Clone, PartialEq)]
pub struct AtlasSpace {
    positions: Vec<Option<[f32; 2]>>,
    branches: Vec<[usize; 2]>,
}

impl AtlasSpace {
    /// Loads the chemical-space layout from `space.bin` and `tree.bin`.
    ///
    /// # Errors
    ///
    /// Returns an [`AtlasError`] for an incorrect file length or a branch endpoint
    /// that is outside the index or has no position.
    pub fn new(
        count: usize,
        position_bytes: &[u8],
        branch_bytes: &[u8],
    ) -> Result<Self, AtlasError> {
        let (position_rows, trailing) = position_bytes.as_chunks::<8>();
        if !trailing.is_empty() || position_rows.len() != count {
            return Err(AtlasError::SpaceLength {
                bytes: position_bytes.len(),
                count,
            });
        }
        let (branch_rows, trailing) = branch_bytes.as_chunks::<8>();
        if !trailing.is_empty() {
            return Err(AtlasError::TreeLength(branch_bytes.len()));
        }
        let positions: Vec<Option<[f32; 2]>> = position_rows
            .iter()
            .map(|row| {
                let (words, _) = row.as_chunks::<4>();
                let position = [f32::from_le_bytes(words[0]), f32::from_le_bytes(words[1])];
                position
                    .iter()
                    .all(|coordinate| !coordinate.is_nan())
                    .then_some(position)
            })
            .collect();
        let mut branches = Vec::with_capacity(branch_rows.len());
        let endpoint = |word: [u8; 4]| {
            let structure = u32::from_le_bytes(word);
            let index = usize::try_from(structure)
                .ok()
                .filter(|&index| index < count)
                .ok_or(AtlasError::UnknownBranchStructure { structure, count })?;
            positions[index].ok_or(AtlasError::UnplacedBranchStructure(index))?;
            Ok::<_, AtlasError>(index)
        };
        for row in branch_rows {
            let (words, _) = row.as_chunks::<4>();
            branches.push([endpoint(words[0])?, endpoint(words[1])?]);
        }
        Ok(Self {
            positions,
            branches,
        })
    }

    /// Coordinates of a structure, which the `space` subcommand places inside the square that
    /// spans -0.5 to 0.5 on both axes, or `None` when it has no position.
    #[must_use]
    pub fn position(&self, structure: usize) -> Option<[f32; 2]> {
        self.positions.get(structure).copied().flatten()
    }

    /// Branches as pairs of structure indices.
    #[must_use]
    pub fn branches(&self) -> &[[usize; 2]] {
        &self.branches
    }
}

/// Distinct structures of one taxon or of one node of the biosynthetic hierarchy, and the pathway
/// shares summed over them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Summary {
    /// Position of the taxon in [`Index::taxa`] or of the node in [`Index::origins`].
    pub node: usize,
    /// Number of distinct structures.
    pub structures: usize,
    /// Sum of the share bytes of those structures, per pathway.
    pub shares: [usize; PATHWAY_COUNT],
}

/// The structures the chemistry side of a selection keeps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Filter(FilterMembers);

#[derive(Debug, Clone, PartialEq, Eq)]
enum FilterMembers {
    Origin(Range<usize>),
    Listed(Arc<[usize]>),
}

impl Filter {
    /// Keeps the structures of one node of the biosynthetic hierarchy.
    #[must_use]
    pub const fn origin(structures: Range<usize>) -> Self {
        Self(FilterMembers::Origin(structures))
    }

    /// Keeps the distinct structures of a region, given in any order.
    #[must_use]
    pub fn region(mut structures: Vec<usize>) -> Self {
        structures.sort_unstable();
        structures.dedup();
        Self(FilterMembers::Listed(structures.into()))
    }

    /// Returns the number of kept structures.
    #[must_use]
    pub fn len(&self) -> usize {
        match &self.0 {
            FilterMembers::Origin(structures) => structures.len(),
            FilterMembers::Listed(structures) => structures.len(),
        }
    }

    /// Returns whether the filter keeps no structures.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns the position of `structure` among kept structures in ascending order.
    ///
    /// Returns `None` when the filter does not keep `structure`.
    #[must_use]
    pub fn position(&self, structure: usize) -> Option<usize> {
        match &self.0 {
            FilterMembers::Origin(structures) => structures
                .contains(&structure)
                .then(|| structure - structures.start),
            FilterMembers::Listed(structures) => structures.binary_search(&structure).ok(),
        }
    }

    /// Returns whether the filter keeps `structure`.
    #[must_use]
    pub fn contains(&self, structure: usize) -> bool {
        self.position(structure).is_some()
    }

    /// Iterates over the kept structures in ascending order.
    pub fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        self.iter_before(None)
    }

    /// Iterates over kept structures below the exclusive limit, if supplied.
    fn iter_before(&self, limit: Option<usize>) -> impl Iterator<Item = usize> + '_ {
        let (range, region) = match &self.0 {
            FilterMembers::Origin(structures) => (
                structures.start..structures.end.min(limit.unwrap_or(usize::MAX)),
                &[][..],
            ),
            FilterMembers::Listed(structures) => {
                let end = limit.map_or(structures.len(), |limit| {
                    structures.partition_point(|&structure| structure < limit)
                });
                (0..0, &structures[..end])
            }
        };
        range.chain(region.iter().copied())
    }
}

/// An atlas loaded in memory, ready to answer counts under a taxon or a biosynthetic filter.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Atlas {
    index: Index,
    pairs: Vec<usize>,
    shares: Vec<u8>,
    classes: Vec<u8>,
    children: Vec<Vec<usize>>,
    top_origins: Vec<usize>,
    origin_children: Vec<Vec<usize>>,
    top_classes: Vec<usize>,
    class_children: Vec<Vec<usize>>,
}

impl Atlas {
    /// Assembles an atlas from the parsed index and the bytes of the pair, share and class files.
    ///
    /// # Errors
    ///
    /// Returns an [`AtlasError`] when the files disagree on the number of structures or pairs,
    /// when the taxa do not form a tree rooted at the first one, or when a structure or a class
    /// names a class the index does not hold before it.
    pub fn new(
        index: Index,
        pair_bytes: &[u8],
        shares: Vec<u8>,
        classes: Vec<u8>,
    ) -> Result<Self, AtlasError> {
        let (words, trailing) = pair_bytes.as_chunks::<4>();
        if !trailing.is_empty() {
            return Err(AtlasError::PairLength(pair_bytes.len()));
        }
        let expected = index.structure_count * PATHWAY_COUNT;
        if shares.len() != expected {
            return Err(AtlasError::ShareLength {
                found: shares.len(),
                expected,
            });
        }
        let mut pairs = Vec::with_capacity(words.len());
        for &word in words {
            let structure = u32::from_le_bytes(word);
            match usize::try_from(structure) {
                Ok(position) if position < index.structure_count => pairs.push(position),
                _ => {
                    return Err(AtlasError::UnknownStructure {
                        structure,
                        count: index.structure_count,
                    });
                }
            }
        }
        let mut children = vec![Vec::new(); index.taxa.len()];
        for (position, taxon) in index.taxa.iter().enumerate() {
            if taxon.pairs.start > taxon.pairs.end || taxon.pairs.end > pairs.len() {
                return Err(AtlasError::Taxon(position));
            }
            match taxon.parent {
                Some(parent) if parent < position => children[parent].push(position),
                None if position == 0 => {}
                _ => return Err(AtlasError::Taxon(position)),
            }
        }
        let mut top_origins = Vec::new();
        let mut origin_children = vec![Vec::new(); index.origins.len()];
        for (position, origin) in index.origins.iter().enumerate() {
            let range = &origin.structures;
            if range.start > range.end || range.end > index.structure_count {
                return Err(AtlasError::Origin(position));
            }
            match origin.parent {
                None => top_origins.push(position),
                Some(parent) if parent < position => {
                    let outer = &index.origins[parent].structures;
                    if range.start < outer.start || range.end > outer.end {
                        return Err(AtlasError::Origin(position));
                    }
                    origin_children[parent].push(position);
                }
                Some(_) => return Err(AtlasError::Origin(position)),
            }
        }
        if classes.len() != index.structure_count {
            return Err(AtlasError::ClassLength {
                found: classes.len(),
                expected: index.structure_count,
            });
        }
        if let Some((structure, &class)) = classes
            .iter()
            .enumerate()
            .find(|&(_, &class)| class != NO_CLASS && usize::from(class) >= index.classes.len())
        {
            return Err(AtlasError::UnknownClass {
                structure,
                class,
                count: index.classes.len(),
            });
        }
        let mut top_classes = Vec::new();
        let mut class_children = vec![Vec::new(); index.classes.len()];
        for (position, class) in index.classes.iter().enumerate() {
            match class.parent {
                None => top_classes.push(position),
                Some(parent) if parent < position => class_children[parent].push(position),
                Some(_) => return Err(AtlasError::Class(position)),
            }
        }
        Ok(Self {
            index,
            pairs,
            shares,
            classes,
            children,
            top_origins,
            origin_children,
            top_classes,
            class_children,
        })
    }

    /// Positions of the classes directly below `class`, or of the chapters without one, in the
    /// order of the book.
    #[must_use]
    pub fn class_children(&self, class: Option<usize>) -> &[usize] {
        class.map_or(&self.top_classes, |class| &self.class_children[class])
    }

    /// Positions of the classes from a chapter down to `class`.
    #[must_use]
    pub fn class_lineage(&self, class: usize) -> Vec<usize> {
        ancestry(class, |class| self.index.classes[class].parent)
    }

    /// Position in [`Index::classes`] of the class `structure` is filed under, or `None` for a
    /// structure without a class.
    #[must_use]
    pub fn class_of(&self, structure: usize) -> Option<usize> {
        let class = self.classes[structure];
        (class != NO_CLASS).then_some(usize::from(class))
    }

    /// The classes `structure` belongs to, from the one it is filed under up to its chapter.
    fn classes_of(&self, structure: usize) -> impl Iterator<Item = usize> + '_ {
        core::iter::successors(self.class_of(structure), |&class| {
            self.index.classes[class].parent
        })
    }

    /// A summary of every class, in the order of [`Index::classes`], counting only `structures`.
    ///
    /// A class counts the structures filed under the classes below it, and a class that holds
    /// none of `structures` keeps its place with a count of zero.
    #[must_use]
    pub fn class_summaries(&self, structures: &[usize]) -> Vec<Summary> {
        let mut summaries: Vec<Summary> = (0..self.index.classes.len())
            .map(|node| Summary {
                node,
                structures: 0,
                shares: [0; PATHWAY_COUNT],
            })
            .collect();
        for &structure in structures {
            for class in self.classes_of(structure) {
                summaries[class].structures += 1;
                self.add_shares(&mut summaries[class].shares, structure);
            }
        }
        summaries
    }

    /// Keeps the structures filed under `class` or under a class below it, among those `within`
    /// keeps, or among all of them without one.
    #[must_use]
    pub fn class_filter(&self, class: usize, within: Option<&Filter>) -> Filter {
        let count = self.index.structure_count;
        let all = Filter::origin(0..count);
        let members: Vec<usize> = within
            .unwrap_or(&all)
            .iter_before(Some(count))
            .filter(|&structure| self.classes_of(structure).any(|above| above == class))
            .collect();
        Filter(FilterMembers::Listed(members.into()))
    }

    /// Positions of the nodes directly below `origin`, or of the top nodes without one.
    #[must_use]
    pub fn origin_children(&self, origin: Option<usize>) -> &[usize] {
        origin.map_or(&self.top_origins, |origin| &self.origin_children[origin])
    }

    /// Position in [`Index::pathways`] of the pathway that supplies most carbons of `structure`,
    /// the first of several that supply as many, or `None` when no carbon is attributed.
    #[must_use]
    pub fn leading_pathway(&self, structure: usize) -> Option<usize> {
        self.shares[structure * PATHWAY_COUNT..(structure + 1) * PATHWAY_COUNT]
            .iter()
            .enumerate()
            .rev()
            .max_by_key(|&(_, &share)| share)
            .filter(|&(_, &share)| share > 0)
            .map(|(pathway, _)| pathway)
    }

    /// The hierarchies of the atlas.
    #[must_use]
    pub const fn index(&self) -> &Index {
        &self.index
    }

    /// Positions of the taxa directly below `taxon`.
    #[must_use]
    pub fn children(&self, taxon: usize) -> &[usize] {
        &self.children[taxon]
    }

    /// Positions of the taxa from the root down to `taxon`.
    #[must_use]
    pub fn lineage(&self, taxon: usize) -> Vec<usize> {
        ancestry(taxon, |taxon| self.index.taxa[taxon].parent)
    }

    /// Positions of the nodes of the biosynthetic hierarchy from a top node down to `origin`.
    #[must_use]
    pub fn origin_lineage(&self, origin: usize) -> Vec<usize> {
        ancestry(origin, |origin| self.index.origins[origin].parent)
    }

    /// The part of `structures`, which are in ascending order, that belongs to `origin`, or all
    /// of them without a node.
    #[must_use]
    pub fn within<'a>(&self, origin: Option<usize>, structures: &'a [usize]) -> &'a [usize] {
        let Some(origin) = origin else {
            return structures;
        };
        let range = &self.index.origins[origin].structures;
        let before = |end: usize| structures.partition_point(|&structure| structure < end);
        &structures[before(range.start)..before(range.end)]
    }

    /// Sum of the share bytes of `structures`, per pathway.
    #[must_use]
    pub fn share_sums(&self, structures: &[usize]) -> [usize; PATHWAY_COUNT] {
        let mut sums = [0; PATHWAY_COUNT];
        for &structure in structures {
            self.add_shares(&mut sums, structure);
        }
        sums
    }

    /// Adds the share bytes of `structure` to `sums`.
    fn add_shares(&self, sums: &mut [usize; PATHWAY_COUNT], structure: usize) {
        let record = &self.shares[structure * PATHWAY_COUNT..(structure + 1) * PATHWAY_COUNT];
        for (sum, &share) in sums.iter_mut().zip(record) {
            *sum += usize::from(share);
        }
    }

    /// Summaries of the nodes directly below `parent`, or of the top nodes without one, counting
    /// only `structures`, which are in ascending order without repeats.
    ///
    /// Nodes without any counted structure are left out, and the rest come largest first.
    #[must_use]
    pub fn origin_summaries(&self, parent: Option<usize>, structures: &[usize]) -> Vec<Summary> {
        self.summarize_origins(self.origin_children(parent), structures)
    }

    /// Summaries of the formulas below `parent`, or of every formula without one, counting only
    /// `structures`, which are in ascending order without repeats.
    ///
    /// A node above the formulas that has no node below it is listed with them. At a formula
    /// or below one, the nodes directly below `parent` are listed. Nodes without any counted
    /// structure are left out, and the rest come largest first.
    #[must_use]
    pub fn formula_summaries(&self, parent: Option<usize>, structures: &[usize]) -> Vec<Summary> {
        let depth = parent.map_or(0, |parent| self.origin_lineage(parent).len());
        let mut listed = Vec::new();
        let mut pending: Vec<(usize, usize)> = self
            .origin_children(parent)
            .iter()
            .map(|&node| (node, depth))
            .collect();
        while let Some((node, depth)) = pending.pop() {
            let below = &self.origin_children[node];
            if depth >= FORMULA_DEPTH || below.is_empty() {
                listed.push(node);
            } else {
                pending.extend(below.iter().map(|&node| (node, depth + 1)));
            }
        }
        self.summarize_origins(&listed, structures)
    }

    /// Summaries of `nodes` of the biosynthetic hierarchy, counting only `structures`, without
    /// the nodes that hold none and largest first.
    fn summarize_origins(&self, nodes: &[usize], structures: &[usize]) -> Vec<Summary> {
        let mut summaries: Vec<Summary> = nodes
            .iter()
            .map(|&node| {
                let inside = self.within(Some(node), structures);
                Summary {
                    node,
                    structures: inside.len(),
                    shares: self.share_sums(inside),
                }
            })
            .filter(|summary| summary.structures > 0)
            .collect();
        sort_largest_first(&mut summaries, |node| {
            self.index.origins[node].label.as_str()
        });
        summaries
    }

    /// Positions of the organisms `structure` was reported in, in taxonomic order.
    #[must_use]
    pub fn organisms(&self, structure: usize) -> Vec<usize> {
        self.children
            .iter()
            .enumerate()
            .filter(|&(taxon, children)| {
                children.is_empty()
                    && self.pairs[self.index.taxa[taxon].pairs.clone()].contains(&structure)
            })
            .map(|(taxon, _)| taxon)
            .collect()
    }

    /// Position of the organism the Wikidata item `wikidata` names, such as `Q156037`.
    #[must_use]
    pub fn organism(&self, wikidata: &str) -> Option<usize> {
        self.index
            .taxa
            .iter()
            .position(|taxon| taxon.wikidata.as_deref() == Some(wikidata))
    }

    /// Summary of the distinct structures of one taxon, counting only structures inside `filter`.
    #[must_use]
    pub fn taxon_summary(&self, taxon: usize, filter: Option<&Filter>) -> Summary {
        self.summarize(taxon, filter, &mut self.summary_slots(filter))
    }

    /// Summaries of the taxa directly below `parent`, counting only structures inside `filter`.
    ///
    /// Taxa without any counted structure are left out, and the rest come largest first.
    #[must_use]
    pub fn child_summaries(&self, parent: usize, filter: Option<&Filter>) -> Vec<Summary> {
        self.ranked_summaries(&self.children[parent], filter)
    }

    /// Summaries of the taxa of rank `family` below `taxon`, counting only structures inside
    /// `filter`.
    ///
    /// Families without any counted structure are left out, and the rest come largest first.
    #[must_use]
    pub fn family_summaries(&self, taxon: usize, filter: Option<&Filter>) -> Vec<Summary> {
        let mut families = Vec::new();
        let mut pending = self.children[taxon].clone();
        while let Some(below) = pending.pop() {
            if self.index.taxa[below].rank == "family" {
                families.push(below);
            } else {
                pending.extend(&self.children[below]);
            }
        }
        self.ranked_summaries(&families, filter)
    }

    /// Summaries of `taxa`, counting only structures inside `filter`, without the taxa that have
    /// none and largest first.
    fn ranked_summaries(&self, taxa: &[usize], filter: Option<&Filter>) -> Vec<Summary> {
        if taxa.is_empty() {
            return Vec::new();
        }
        let mut last_seen_by = self.summary_slots(filter);
        let mut summaries: Vec<Summary> = taxa
            .iter()
            .map(|&taxon| self.summarize(taxon, filter, &mut last_seen_by))
            .filter(|summary| summary.structures > 0)
            .collect();
        sort_largest_first(&mut summaries, |taxon| self.index.taxa[taxon].name.as_str());
        summaries
    }

    /// Allocates the deduplication slots for a summary query.
    fn summary_slots(&self, filter: Option<&Filter>) -> Vec<usize> {
        let count = self.index.structure_count;
        let slots = filter.map_or(count, |filter| filter.len().min(count));
        vec![usize::MAX; slots]
    }

    /// Counts distinct structures and sums their shares using the query's deduplication slots.
    fn summarize(
        &self,
        taxon: usize,
        filter: Option<&Filter>,
        last_seen_by: &mut [usize],
    ) -> Summary {
        let mut summary = Summary {
            node: taxon,
            structures: 0,
            shares: [0; PATHWAY_COUNT],
        };
        for &structure in &self.pairs[self.index.taxa[taxon].pairs.clone()] {
            let Some(position) =
                filter.map_or(Some(structure), |filter| filter.position(structure))
            else {
                continue;
            };
            // Valid atlas indices precede every out-of-bounds member in the filter.
            let seen_by = &mut last_seen_by[position];
            if *seen_by == taxon {
                continue;
            }
            *seen_by = taxon;
            summary.structures += 1;
            self.add_shares(&mut summary.shares, structure);
        }
        summary
    }

    /// Indices of the distinct structures found in `taxon` and inside `filter`, in ascending order.
    #[must_use]
    pub fn structures(&self, taxon: Option<usize>, filter: Option<&Filter>) -> Vec<usize> {
        let count = self.index.structure_count;
        let all = Filter::origin(0..count);
        let kept = filter.unwrap_or(&all).iter_before(Some(count));
        match taxon {
            None => kept.collect(),
            Some(taxon) => {
                let found = self.found_in(taxon);
                kept.filter(|&structure| found[structure]).collect()
            }
        }
    }

    /// Marks the structures found in `taxon` or below it.
    fn found_in(&self, taxon: usize) -> Vec<bool> {
        let mut found = vec![false; self.index.structure_count];
        for &structure in &self.pairs[self.index.taxa[taxon].pairs.clone()] {
            found[structure] = true;
        }
        found
    }
}

/// Positions from the top of a hierarchy down to `node`, `parent_of` giving the node above each.
fn ancestry(node: usize, parent_of: impl Fn(usize) -> Option<usize>) -> Vec<usize> {
    let mut lineage = vec![node];
    let mut current = node;
    while let Some(parent) = parent_of(current) {
        lineage.push(parent);
        current = parent;
    }
    lineage.reverse();
    lineage
}

/// Orders summaries by falling number of structures, and those of one size by the name `name_of`
/// gives their node.
fn sort_largest_first<'a>(summaries: &mut [Summary], name_of: impl Fn(usize) -> &'a str) {
    summaries.sort_by(|left, right| {
        right
            .structures
            .cmp(&left.structures)
            .then_with(|| name_of(left.node).cmp(name_of(right.node)))
    });
}

#[cfg(test)]
mod tests {
    use super::{
        Atlas, Filter, Index, NO_CLASS, PATHWAY_COUNT, Source, Summary, Taxon, wikidata_shard,
    };

    #[test]
    fn a_wikidata_item_falls_in_the_shard_of_its_number_and_anything_else_in_none() {
        assert_eq!(wikidata_shard("Q411346", 256), Some(411_346 % 256));
        assert_eq!(wikidata_shard("Q7", 256), Some(7));
        for identifier in ["P31", "Q", "Q12a", "q7", "Q-1", "Q+7"] {
            assert_eq!(wikidata_shard(identifier, 256), None, "{identifier}");
        }
        assert_eq!(wikidata_shard("Q7", 0), None);
    }

    #[test]
    fn origin_filter_lists_only_indices_inside_the_atlas() {
        let atlas = atlas_with_repeated_pairs();

        let filter = Filter::origin(4..8);
        assert_eq!(atlas.structures(None, Some(&filter)), [4, 5]);
        assert_eq!(atlas.structures(Some(1), Some(&filter)), [4]);
        assert_eq!(
            atlas.taxon_summary(0, Some(&filter)),
            Summary {
                node: 0,
                structures: 2,
                shares: [65, 67, 69, 71, 73, 75, 77],
            }
        );
    }

    #[test]
    fn a_region_positions_each_distinct_member_in_ascending_order() {
        let filter = Filter::region(vec![5, 1, 4, 1, 5]);
        assert_eq!(filter.len(), 3);
        assert!(!filter.is_empty());
        assert!(Filter::region(Vec::new()).is_empty());
        assert_eq!(filter.iter().collect::<Vec<_>>(), [1, 4, 5]);
        assert_eq!(
            [1, 4, 5, 2].map(|structure| filter.position(structure)),
            [Some(0), Some(1), Some(2), None,]
        );
        assert_eq!(
            [1, 4, 5, 2].map(|structure| filter.contains(structure)),
            [true, true, true, false,]
        );
    }

    #[test]
    fn region_queries_include_only_distinct_members_inside_the_atlas() {
        let atlas = atlas_with_repeated_pairs();
        let filter = Filter::region(vec![5, 1, 4, 1, 6, 7, 8, usize::MAX]);

        assert_eq!(atlas.structures(None, Some(&filter)), [1, 4, 5]);
        assert_eq!(atlas.structures(Some(2), Some(&filter)), [4, 5]);
        assert_eq!(
            atlas.taxon_summary(0, Some(&filter)),
            Summary {
                node: 0,
                structures: 3,
                shares: [73, 76, 79, 82, 85, 88, 91],
            }
        );
        assert_eq!(
            atlas.child_summaries(0, Some(&filter)),
            [
                Summary {
                    node: 1,
                    structures: 2,
                    shares: [37, 39, 41, 43, 45, 47, 49],
                },
                Summary {
                    node: 2,
                    structures: 2,
                    shares: [65, 67, 69, 71, 73, 75, 77],
                },
            ]
        );

        let filter = Filter::region(vec![1, 1, 6]);
        assert_eq!(
            atlas.child_summaries(0, Some(&filter)),
            [Summary {
                node: 1,
                structures: 1,
                shares: [8, 9, 10, 11, 12, 13, 14],
            }]
        );
    }

    #[test]
    fn the_leading_pathway_supplies_most_carbons_and_the_first_wins_a_tie() {
        let mut shares = vec![0; 6 * PATHWAY_COUNT];
        shares[PATHWAY_COUNT..PATHWAY_COUNT + 3].copy_from_slice(&[5, 9, 9]);
        shares[3 * PATHWAY_COUNT - 1] = 1;
        let atlas = atlas_with_shares(shares);
        assert_eq!(
            [0, 1, 2].map(|structure| atlas.leading_pathway(structure)),
            [None, Some(1), Some(6)]
        );
    }

    /// Builds an atlas where siblings share one structure and each has repeated pairs.
    fn atlas_with_repeated_pairs() -> Atlas {
        atlas_with_shares((1_u8..=42).collect())
    }

    /// Builds an atlas of six structures in two sibling taxa with these share bytes.
    fn atlas_with_shares(shares: Vec<u8>) -> Atlas {
        let index = Index {
            source: Source {
                title: String::new(),
                link: String::new(),
                licence: String::new(),
                pairs: 8,
                organisms: 2,
            },
            pathways: Vec::new(),
            classes: Vec::new(),
            origins: Vec::new(),
            taxa: [(None, 0..8), (Some(0), 0..4), (Some(0), 4..8)]
                .into_iter()
                .enumerate()
                .map(|(position, (parent, pairs))| Taxon {
                    name: format!("Taxon {position}"),
                    rank: String::new(),
                    parent,
                    pairs,
                    wikidata: None,
                })
                .collect(),
            structure_count: 6,
            chunk_size: 6,
            wikidata_shards: 1,
            has_space: false,
        };
        let pairs: Vec<_> = [4_u32, 1, 4, 0, 5, 4, 2, 5]
            .into_iter()
            .flat_map(u32::to_le_bytes)
            .collect();
        Atlas::new(index, &pairs, shares, vec![NO_CLASS; 6]).expect("atlas fixture fits together")
    }

    #[test]
    fn taxon_summary_counts_distinct_structures_and_sums_only_the_filtered_shares() {
        let index = Index {
            source: Source {
                title: String::new(),
                link: String::new(),
                licence: String::new(),
                pairs: 4,
                organisms: 2,
            },
            pathways: Vec::new(),
            classes: Vec::new(),
            origins: Vec::new(),
            taxa: vec![Taxon {
                name: "Life".to_owned(),
                rank: "root".to_owned(),
                parent: None,
                pairs: 0..4,
                wikidata: None,
            }],
            structure_count: 3,
            chunk_size: 3,
            wikidata_shards: 1,
            has_space: false,
        };
        let pairs: Vec<_> = [0_u32, 1, 0, 2]
            .into_iter()
            .flat_map(u32::to_le_bytes)
            .collect();
        let mut shares = vec![0; 3 * PATHWAY_COUNT];
        shares[0] = 20;
        shares[PATHWAY_COUNT] = 30;
        shares[2 * PATHWAY_COUNT] = 10;
        shares[2 * PATHWAY_COUNT + 1] = 14;
        let atlas = Atlas::new(index, &pairs, shares, vec![NO_CLASS; 3])
            .expect("atlas fixture fits together");

        let total = atlas.taxon_summary(0, None);
        assert_eq!(
            (total.structures, total.shares[0], total.shares[1]),
            (3, 60, 14)
        );
        let filtered = atlas.taxon_summary(0, Some(&Filter::origin(1..3)));
        assert_eq!(
            (filtered.structures, filtered.shares[0], filtered.shares[1]),
            (2, 40, 14)
        );
        let empty = atlas.taxon_summary(0, Some(&Filter::origin(1..1)));
        assert_eq!((empty.structures, empty.shares), (0, [0; PATHWAY_COUNT]));
    }
}
