//! Data model and queries of an atlas that orders the structures of a structure-organism table
//! by biosynthetic origin and by taxonomy.
//!
//! `index.json` holds an [`Index`], `pairs.bin` lists for every taxon the
//! structures found in it as little-endian `u32` indices, and `shares.bin` holds [`PATHWAY_COUNT`]
//! bytes per structure, the fraction of its carbons each pathway supplies scaled to 255.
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

use serde::{Deserialize, Serialize};

/// Number of share bytes stored for one structure, one per pathway of [`Index::pathways`].
pub const PATHWAY_COUNT: usize = 7;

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

/// The two hierarchies of an atlas.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Index {
    /// Where the data comes from.
    pub source: Source,
    /// Pathway names in the order of the share bytes.
    pub pathways: Vec<String>,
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
    /// Class lineage after Dewick, such as `alkaloids > purine alkaloids`, empty without a class.
    pub class: String,
    /// Carbon count of each pathway, such as `shikimate:9;acetate:6`.
    pub pathways: String,
    /// Number of units of each block, such as `C6C3:1;C2:3`.
    pub blocks: String,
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

    /// Coordinates of a structure, or `None` when it has no position.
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

/// Distinct structures of one taxon and the pathway shares summed over them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TaxonSummary {
    /// Position of the taxon in [`Index::taxa`].
    pub taxon: usize,
    /// Number of distinct structures.
    pub structures: usize,
    /// Sum of the share bytes of those structures, per pathway.
    pub shares: [usize; PATHWAY_COUNT],
}

/// An atlas loaded in memory, ready to answer counts under a taxon or a biosynthetic filter.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Atlas {
    index: Index,
    pairs: Vec<usize>,
    shares: Vec<u8>,
    children: Vec<Vec<usize>>,
    top_origins: Vec<usize>,
    origin_children: Vec<Vec<usize>>,
}

impl Atlas {
    /// Assembles an atlas from the parsed index and the bytes of the pair and share files.
    ///
    /// # Errors
    ///
    /// Returns an [`AtlasError`] when the files disagree on the number of structures or pairs,
    /// or when the taxa do not form a tree rooted at the first one.
    pub fn new(index: Index, pair_bytes: &[u8], shares: Vec<u8>) -> Result<Self, AtlasError> {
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
        Ok(Self {
            index,
            pairs,
            shares,
            children,
            top_origins,
            origin_children,
        })
    }

    /// Positions of the nodes directly below `origin`, or of the top nodes without one.
    #[must_use]
    pub fn origin_children(&self, origin: Option<usize>) -> &[usize] {
        origin.map_or(&self.top_origins, |origin| &self.origin_children[origin])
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
        let mut lineage = vec![taxon];
        let mut current = taxon;
        while let Some(parent) = self.index.taxa[current].parent {
            lineage.push(parent);
            current = parent;
        }
        lineage.reverse();
        lineage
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

    /// Summary of the distinct structures of one taxon, counting only structures inside `filter`.
    #[must_use]
    pub fn taxon_summary(&self, taxon: usize, filter: Option<&Range<usize>>) -> TaxonSummary {
        let filter = self.summary_filter(filter);
        let mut last_seen_by = vec![usize::MAX; filter.len()];
        self.summarize(taxon, &filter, &mut last_seen_by)
    }

    /// Summaries of the taxa directly below `parent`, counting only structures inside `filter`.
    ///
    /// Taxa without any counted structure are left out, and the rest come largest first.
    #[must_use]
    pub fn child_summaries(
        &self,
        parent: usize,
        filter: Option<&Range<usize>>,
    ) -> Vec<TaxonSummary> {
        if self.children[parent].is_empty() {
            return Vec::new();
        }
        let filter = self.summary_filter(filter);
        let mut last_seen_by = vec![usize::MAX; filter.len()];
        let mut summaries: Vec<TaxonSummary> = self.children[parent]
            .iter()
            .map(|&taxon| self.summarize(taxon, &filter, &mut last_seen_by))
            .filter(|summary| summary.structures > 0)
            .collect();
        summaries.sort_by(|left, right| {
            right.structures.cmp(&left.structures).then_with(|| {
                self.index.taxa[left.taxon]
                    .name
                    .cmp(&self.index.taxa[right.taxon].name)
            })
        });
        summaries
    }

    fn summary_filter(&self, filter: Option<&Range<usize>>) -> Range<usize> {
        let count = self.index.structure_count;
        filter.map_or(0..count, |range| range.start..range.end.min(count))
    }

    fn summarize(
        &self,
        taxon: usize,
        filter: &Range<usize>,
        last_seen_by: &mut [usize],
    ) -> TaxonSummary {
        let mut summary = TaxonSummary {
            taxon,
            structures: 0,
            shares: [0; PATHWAY_COUNT],
        };
        for &structure in &self.pairs[self.index.taxa[taxon].pairs.clone()] {
            if !filter.contains(&structure) {
                continue;
            }
            let seen_by = &mut last_seen_by[structure - filter.start];
            if *seen_by == taxon {
                continue;
            }
            *seen_by = taxon;
            summary.structures += 1;
            let record = &self.shares[structure * PATHWAY_COUNT..(structure + 1) * PATHWAY_COUNT];
            for (sum, &share) in summary.shares.iter_mut().zip(record) {
                *sum += usize::from(share);
            }
        }
        summary
    }

    /// Number of distinct structures of each node of the biosynthetic hierarchy found in `taxon`,
    /// or in the whole atlas without one.
    #[must_use]
    pub fn origin_counts(&self, taxon: Option<usize>) -> Vec<usize> {
        let Some(taxon) = taxon else {
            return self
                .index
                .origins
                .iter()
                .map(|origin| origin.structures.len())
                .collect();
        };
        let found = self.found_in(taxon);
        let mut found_before = Vec::with_capacity(found.len() + 1);
        found_before.push(0_usize);
        let mut running = 0;
        for &is_found in &found {
            running += usize::from(is_found);
            found_before.push(running);
        }
        self.index
            .origins
            .iter()
            .map(|origin| {
                found_before[origin.structures.end] - found_before[origin.structures.start]
            })
            .collect()
    }

    /// Indices of the distinct structures found in `taxon` and inside `filter`, in ascending order.
    #[must_use]
    pub fn structures(&self, taxon: Option<usize>, filter: Option<&Range<usize>>) -> Vec<usize> {
        let range = filter.cloned().unwrap_or(0..self.index.structure_count);
        match taxon {
            None => range.collect(),
            Some(taxon) => {
                let found = self.found_in(taxon);
                range.filter(|&structure| found[structure]).collect()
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

#[cfg(test)]
mod tests {
    use super::{Atlas, Index, PATHWAY_COUNT, Source, Taxon, wikidata_shard};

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
        let atlas = Atlas::new(index, &pairs, shares).expect("atlas fixture fits together");

        let total = atlas.taxon_summary(0, None);
        assert_eq!(
            (total.structures, total.shares[0], total.shares[1]),
            (3, 60, 14)
        );
        let filtered = atlas.taxon_summary(0, Some(&(1..3)));
        assert_eq!(
            (filtered.structures, filtered.shares[0], filtered.shares[1]),
            (2, 40, 14)
        );
        let empty = atlas.taxon_summary(0, Some(&(1..1)));
        assert_eq!((empty.structures, empty.shares), (0, [0; PATHWAY_COUNT]));
    }
}
