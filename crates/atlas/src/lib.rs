//! Data model and queries of an atlas that orders the structures of a structure-organism table
//! by biosynthetic origin and by taxonomy.
//!
//! An atlas is three files. `index.json` holds an [`Index`], `pairs.bin` lists for every taxon the
//! structures found in it as little-endian `u32` indices, and `shares.bin` holds [`PATHWAY_COUNT`]
//! bytes per structure, the fraction of its carbons each pathway supplies scaled to 255.
//! Structure details are split into `structures/<chunk>.json` files, each a list of [`Detail`].

#[cfg(feature = "build")]
pub mod build;

use core::ops::Range;

use serde::{Deserialize, Serialize};

/// Number of share bytes stored for one structure, one per pathway of [`Index::pathways`].
pub const PATHWAY_COUNT: usize = 7;

/// Provenance of the table an atlas was built from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Source {
    /// Title of the dataset.
    pub title: String,
    /// Digital object identifier of the dataset.
    pub doi: String,
    /// Licence the dataset is distributed under.
    pub licence: String,
    /// Number of distinct structure-organism pairs.
    pub pairs: usize,
    /// Number of distinct organisms.
    pub organisms: usize,
}

/// Structures whose skeleton draws on the same pathways.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PathwaySet {
    /// Pathway names joined by ` + `.
    pub label: String,
    /// Positions of the set's formulas in [`Index::formulas`].
    pub formulas: Range<usize>,
    /// Indices of the set's structures.
    pub structures: Range<usize>,
}

/// Structures whose skeleton is made of the same building blocks.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Formula {
    /// Building blocks with their counts, such as `C6C3 + 3 × C2`.
    pub label: String,
    /// Position of the formula's set in [`Index::sets`].
    pub set: usize,
    /// Indices of the formula's structures.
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
    /// Pathway sets, largest first.
    pub sets: Vec<PathwaySet>,
    /// Formulas grouped by set, largest first within a set.
    pub formulas: Vec<Formula>,
    /// Taxa in depth-first order, the root first.
    pub taxa: Vec<Taxon>,
    /// Number of structures.
    pub structure_count: usize,
    /// Number of structures per detail file.
    pub chunk_size: usize,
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
    /// Carbon count of each pathway, such as `shikimate:9;acetate:6`.
    pub pathways: String,
    /// Number of units of each block, such as `C6C3:1;C2:3`.
    pub blocks: String,
}

/// Reasons the three files of an atlas do not fit together.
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
        Ok(Self {
            index,
            pairs,
            shares,
            children,
        })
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

    /// Summaries of the taxa directly below `parent`, counting only structures inside `filter`.
    ///
    /// Taxa without any counted structure are left out, and the rest come largest first.
    #[must_use]
    pub fn child_summaries(
        &self,
        parent: usize,
        filter: Option<&Range<usize>>,
    ) -> Vec<TaxonSummary> {
        let mut last_seen_by = vec![usize::MAX; self.index.structure_count];
        let mut summaries: Vec<TaxonSummary> = self.children[parent]
            .iter()
            .filter_map(|&taxon| {
                let mut summary = TaxonSummary {
                    taxon,
                    structures: 0,
                    shares: [0; PATHWAY_COUNT],
                };
                for &structure in &self.pairs[self.index.taxa[taxon].pairs.clone()] {
                    if filter.is_some_and(|range| !range.contains(&structure))
                        || last_seen_by[structure] == taxon
                    {
                        continue;
                    }
                    last_seen_by[structure] = taxon;
                    summary.structures += 1;
                    let record =
                        &self.shares[structure * PATHWAY_COUNT..(structure + 1) * PATHWAY_COUNT];
                    for (sum, &share) in summary.shares.iter_mut().zip(record) {
                        *sum += usize::from(share);
                    }
                }
                (summary.structures > 0).then_some(summary)
            })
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

    /// Number of distinct structures of each formula found in `taxon`, or in the whole atlas without one.
    #[must_use]
    pub fn formula_counts(&self, taxon: Option<usize>) -> Vec<usize> {
        let Some(taxon) = taxon else {
            return self
                .index
                .formulas
                .iter()
                .map(|formula| formula.structures.len())
                .collect();
        };
        let found = self.found_in(taxon);
        self.index
            .formulas
            .iter()
            .map(|formula| {
                found[formula.structures.clone()]
                    .iter()
                    .filter(|&&is_found| is_found)
                    .count()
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
