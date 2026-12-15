//! Building of an atlas from the rows of a structure-organism table.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    fs::{self, File},
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
};

use biosynthesizer::{Attribution, Attributor, BuildingBlock, Pathway};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;

use crate::{Detail, Formula, Index, PATHWAY_COUNT, PathwaySet, Source, Taxon};

const _: () = assert!(Pathway::ALL.len() == PATHWAY_COUNT);

/// Rank of each entry of [`Record::lineage`].
pub const RANKS: [&str; 7] = [
    "domain", "kingdom", "phylum", "class", "order", "family", "genus",
];

const LOTUS_LINEAGE_COLUMNS: [&str; 7] = [
    "organism_taxonomy_01domain",
    "organism_taxonomy_02kingdom",
    "organism_taxonomy_03phylum",
    "organism_taxonomy_04class",
    "organism_taxonomy_05order",
    "organism_taxonomy_06family",
    "organism_taxonomy_08genus",
];

/// Order in which a formula lists its blocks, nitrogen and aromatic units before the chain units.
const BLOCK_ORDER: [BuildingBlock; 16] = [
    BuildingBlock::IndoleC2N,
    BuildingBlock::C6C2N,
    BuildingBlock::Anthranilate,
    BuildingBlock::C6C3,
    BuildingBlock::C6C2,
    BuildingBlock::C6C1,
    BuildingBlock::Purine,
    BuildingBlock::NicotinicAcid,
    BuildingBlock::C4N,
    BuildingBlock::C5N,
    BuildingBlock::AminoAcid,
    BuildingBlock::Secologanin,
    BuildingBlock::C5,
    BuildingBlock::C2,
    BuildingBlock::Sugar,
    BuildingBlock::C1,
];

/// One row of a structure-organism table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    /// Identifier of the structure, a Wikidata entity address in LOTUS.
    pub structure: String,
    /// Structure as a SMILES string.
    pub smiles: String,
    /// Common name of the structure, possibly empty.
    pub name: String,
    /// Identifier of the organism, a Wikidata entity address in LOTUS.
    pub organism: String,
    /// Scientific name of the organism.
    pub organism_name: String,
    /// Names of the taxa the organism belongs to, one per entry of [`RANKS`], empty or `NA` where unknown.
    pub lineage: [String; 7],
}

/// Where the table comes from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Provenance {
    /// Title of the dataset.
    pub title: String,
    /// Digital object identifier of the dataset.
    pub doi: String,
    /// Licence the dataset is distributed under.
    pub licence: String,
}

/// The content of the files of an atlas.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Built {
    /// Content of `index.json`.
    pub index: Index,
    /// Structure index of every pair, in the order of the taxa.
    pub pairs: Vec<usize>,
    /// Content of `shares.bin`.
    pub shares: Vec<u8>,
    /// Details of every structure, in index order.
    pub details: Vec<Detail>,
}

/// Reasons an atlas cannot be read from a table or written to a directory.
#[derive(Debug, thiserror::Error)]
pub enum BuildError {
    /// A file could not be read or written.
    #[error("reading or writing `{path}`")]
    File {
        /// The file concerned.
        path: PathBuf,
        /// The underlying failure.
        #[source]
        source: io::Error,
    },
    /// The table is not well-formed.
    #[error(transparent)]
    Table(#[from] csv::Error),
    /// The table lacks a column the atlas needs.
    #[error("column `{0}` is absent from the table header")]
    MissingColumn(&'static str),
    /// A file could not be encoded.
    #[error(transparent)]
    Encoding(#[from] serde_json::Error),
    /// The pair file stores structure indices as `u32`.
    #[error("the atlas holds more structures than a pair file can index")]
    TooManyStructures,
}

struct Classified {
    set: String,
    formula: String,
    shares: [u8; PATHWAY_COUNT],
    pathways: String,
    blocks: String,
}

/// Names the pathways and the blocks of the skeleton, which leaves out methyl and sugar units
/// unless the structure holds nothing else.
fn skeleton(attribution: &Attribution) -> (String, String) {
    let mut units = [0_usize; BLOCK_ORDER.len()];
    let mut carbons = [0_usize; BLOCK_ORDER.len()];
    for unit in attribution.units() {
        if let Some(position) = BLOCK_ORDER.iter().position(|&block| block == unit.block()) {
            units[position] += 1;
            carbons[position] += unit.carbons();
        }
    }
    let counted: Vec<(BuildingBlock, usize)> = BLOCK_ORDER
        .iter()
        .zip(units.iter().zip(&carbons))
        .filter(|&(_, (&units, _))| units > 0)
        .map(|(&block, (&units, &carbons))| {
            // Chain units come out of the packing with remnants, so their number is taken from the carbons.
            let count = match block {
                BuildingBlock::C2 => carbons.div_ceil(2),
                BuildingBlock::C5 => carbons.div_ceil(5),
                _ => units,
            };
            (block, count)
        })
        .collect();
    let is_decoration =
        |block: BuildingBlock| matches!(block, BuildingBlock::C1 | BuildingBlock::Sugar);
    let core: Vec<(BuildingBlock, usize)> =
        if counted.iter().all(|&(block, _)| is_decoration(block)) {
            counted
        } else {
            counted
                .into_iter()
                .filter(|&(block, _)| !is_decoration(block))
                .collect()
        };
    if core.is_empty() {
        return ("unassigned".to_owned(), "no unit".to_owned());
    }
    let pathways: Vec<&str> = Pathway::ALL
        .into_iter()
        .filter(|&pathway| core.iter().any(|&(block, _)| block.pathway() == pathway))
        .map(Pathway::name)
        .collect();
    let blocks: Vec<String> = core
        .iter()
        .map(|&(block, count)| {
            if count == 1 {
                block.name().to_owned()
            } else {
                format!("{count} × {block}")
            }
        })
        .collect();
    (pathways.join(" + "), blocks.join(" + "))
}

fn classify(attributor: &Attributor, smiles: &str) -> Classified {
    let Ok(attribution) = attributor.attribute(smiles) else {
        return Classified {
            set: "unreadable structure".to_owned(),
            formula: "unreadable structure".to_owned(),
            shares: [0; PATHWAY_COUNT],
            pathways: String::new(),
            blocks: String::new(),
        };
    };
    let (set, formula) = skeleton(&attribution);
    let carbon_count = attribution.carbon_count().max(1);
    let mut shares = [0; PATHWAY_COUNT];
    for (share, pathway) in shares.iter_mut().zip(Pathway::ALL) {
        let scaled = (attribution.carbons(pathway) * 255 + carbon_count / 2) / carbon_count;
        *share = u8::try_from(scaled).unwrap_or(u8::MAX);
    }
    Classified {
        set,
        formula,
        shares,
        pathways: attribution.pathway_summary(),
        blocks: attribution.block_summary(),
    }
}

/// Returns the part of an entity address after its last slash.
fn identifier(address: &str) -> &str {
    address.rsplit('/').next().unwrap_or(address)
}

/// Orders the labels by falling count, then alphabetically, and returns the rank of each.
fn ranks<'a>(counts: &BTreeMap<&'a str, usize>) -> (Vec<&'a str>, HashMap<&'a str, usize>) {
    let mut ordered: Vec<&str> = counts.keys().copied().collect();
    ordered.sort_by(|left, right| {
        counts[right]
            .cmp(&counts[left])
            .then_with(|| left.cmp(right))
    });
    let rank = ordered
        .iter()
        .enumerate()
        .map(|(position, &label)| (label, position))
        .collect();
    (ordered, rank)
}

#[derive(Default)]
struct Node {
    name: String,
    rank: String,
    wikidata: Option<String>,
    children: BTreeMap<(String, String), usize>,
    structures: BTreeSet<usize>,
}

struct Tree {
    nodes: Vec<Node>,
}

impl Tree {
    fn child(&mut self, parent: usize, name: &str, rank: &str) -> usize {
        let key = (name.to_owned(), rank.to_owned());
        if let Some(&child) = self.nodes[parent].children.get(&key) {
            return child;
        }
        let child = self.nodes.len();
        self.nodes.push(Node {
            name: name.to_owned(),
            rank: rank.to_owned(),
            ..Node::default()
        });
        self.nodes[parent].children.insert(key, child);
        child
    }

    /// Writes `node` and everything below it in depth-first order.
    fn emit(
        &self,
        node: usize,
        parent: Option<usize>,
        taxa: &mut Vec<Taxon>,
        pairs: &mut Vec<usize>,
    ) {
        let position = taxa.len();
        let start = pairs.len();
        let source = &self.nodes[node];
        taxa.push(Taxon {
            name: source.name.clone(),
            rank: source.rank.clone(),
            parent,
            pairs: start..start,
            wikidata: source.wikidata.clone(),
        });
        pairs.extend(&source.structures);
        for &child in source.children.values() {
            self.emit(child, Some(position), taxa, pairs);
        }
        taxa[position].pairs.end = pairs.len();
    }
}

type ClassifiedRecord<'a> = (&'a Record, Classified);

/// Orders the structures by set, formula and name, and describes the sets and formulas they fall into.
fn arrange_by_origin<'a, 'b>(
    classified: &'b [ClassifiedRecord<'a>],
) -> (Vec<&'b ClassifiedRecord<'a>>, Vec<PathwaySet>, Vec<Formula>) {
    let mut set_counts: BTreeMap<&str, usize> = BTreeMap::new();
    let mut formula_counts: BTreeMap<&str, BTreeMap<&str, usize>> = BTreeMap::new();
    for (_, class) in classified {
        *set_counts.entry(&class.set).or_default() += 1;
        *formula_counts
            .entry(&class.set)
            .or_default()
            .entry(&class.formula)
            .or_default() += 1;
    }
    let (ordered_sets, set_rank) = ranks(&set_counts);
    let formula_ranks: HashMap<&str, (Vec<&str>, HashMap<&str, usize>)> = formula_counts
        .iter()
        .map(|(&set, counts)| (set, ranks(counts)))
        .collect();

    let mut ordered: Vec<&ClassifiedRecord> = classified.iter().collect();
    ordered.sort_by_key(|(record, class)| {
        (
            set_rank[class.set.as_str()],
            formula_ranks[class.set.as_str()].1[class.formula.as_str()],
            record.name.as_str(),
            record.smiles.as_str(),
            record.structure.as_str(),
        )
    });

    let mut sets = Vec::with_capacity(ordered_sets.len());
    let mut formulas = Vec::new();
    let mut next_structure = 0;
    for (set_position, &set) in ordered_sets.iter().enumerate() {
        let first_formula = formulas.len();
        let first_structure = next_structure;
        for &formula in &formula_ranks[set].0 {
            let count = formula_counts[set][formula];
            formulas.push(Formula {
                label: formula.to_owned(),
                set: set_position,
                structures: next_structure..next_structure + count,
            });
            next_structure += count;
        }
        sets.push(PathwaySet {
            label: set.to_owned(),
            formulas: first_formula..formulas.len(),
            structures: first_structure..next_structure,
        });
    }
    (ordered, sets, formulas)
}

/// Arranges the organisms into a taxonomic tree and lists the structures found in each.
///
/// Returns the taxa, the structure index of every pair, and the number of distinct organisms.
fn arrange_by_taxonomy(
    records: &[Record],
    position_of: &HashMap<&str, usize>,
) -> (Vec<Taxon>, Vec<usize>, usize) {
    let mut tree = Tree {
        nodes: vec![Node {
            name: "Life".to_owned(),
            rank: "root".to_owned(),
            ..Node::default()
        }],
    };
    let mut organisms = HashSet::new();
    for record in records {
        organisms.insert(record.organism.as_str());
        let mut node = 0;
        for (name, rank) in record.lineage.iter().zip(RANKS) {
            if !name.is_empty() && name != "NA" {
                node = tree.child(node, name, rank);
            }
        }
        if node == 0 {
            node = tree.child(0, "Unplaced organisms", "unplaced");
        }
        let leaf = tree.child(node, &record.organism_name, "organism");
        tree.nodes[leaf].wikidata = Some(identifier(&record.organism).to_owned());
        tree.nodes[leaf]
            .structures
            .insert(position_of[record.structure.as_str()]);
    }
    let mut taxa = Vec::with_capacity(tree.nodes.len());
    let mut pairs = Vec::new();
    tree.emit(0, None, &mut taxa, &mut pairs);
    (taxa, pairs, organisms.len())
}

/// Attributes every distinct structure of `records` and arranges structures and organisms into an atlas.
///
/// A structure or an organism is recognised by its identifier, and the first row that names a
/// structure supplies its SMILES string and name.
#[must_use]
pub fn build(records: &[Record], provenance: Provenance, chunk_size: usize) -> Built {
    let mut first_rows: BTreeMap<&str, &Record> = BTreeMap::new();
    for record in records {
        first_rows
            .entry(record.structure.as_str())
            .or_insert(record);
    }
    let attributor = Attributor::new();
    let classified: Vec<ClassifiedRecord> = first_rows
        .par_iter()
        .map(|(_, &record)| (record, classify(&attributor, &record.smiles)))
        .collect();
    let (ordered, sets, formulas) = arrange_by_origin(&classified);
    let position_of: HashMap<&str, usize> = ordered
        .iter()
        .enumerate()
        .map(|(position, (record, _))| (record.structure.as_str(), position))
        .collect();
    let (taxa, pairs, organisms) = arrange_by_taxonomy(records, &position_of);

    Built {
        index: Index {
            source: Source {
                title: provenance.title,
                doi: provenance.doi,
                licence: provenance.licence,
                pairs: pairs.len(),
                organisms,
            },
            pathways: Pathway::ALL
                .into_iter()
                .map(|pathway| pathway.name().to_owned())
                .collect(),
            sets,
            formulas,
            taxa,
            structure_count: ordered.len(),
            chunk_size,
        },
        pairs,
        shares: ordered.iter().flat_map(|(_, class)| class.shares).collect(),
        details: ordered
            .iter()
            .map(|(record, class)| Detail {
                smiles: record.smiles.clone(),
                name: record.name.clone(),
                wikidata: identifier(&record.structure).to_owned(),
                pathways: class.pathways.clone(),
                blocks: class.blocks.clone(),
            })
            .collect(),
    }
}

fn file_error(path: &Path) -> impl FnOnce(io::Error) -> BuildError {
    let path = path.to_path_buf();
    move |source| BuildError::File { path, source }
}

/// Reads the rows of a LOTUS frozen metadata table, gzip compressed when its name ends in `.gz`.
///
/// # Errors
///
/// Returns a [`BuildError`] when the file cannot be read, is not a well-formed table, or lacks a column.
pub fn read_lotus(path: &Path) -> Result<Vec<Record>, BuildError> {
    let file = BufReader::new(File::open(path).map_err(file_error(path))?);
    let is_gzip = path
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("gz"));
    let source: Box<dyn Read> = if is_gzip {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut reader = csv::Reader::from_reader(source);
    let header = reader.headers()?.clone();
    let column = |name: &'static str| {
        header
            .iter()
            .position(|field| field == name)
            .ok_or(BuildError::MissingColumn(name))
    };
    let structure = column("structure_wikidata")?;
    let smiles = column("structure_smiles")?;
    let name = column("structure_nameTraditional")?;
    let organism = column("organism_wikidata")?;
    let organism_name = column("organism_name")?;
    let mut lineage = [0; 7];
    for (position, name) in lineage.iter_mut().zip(LOTUS_LINEAGE_COLUMNS) {
        *position = column(name)?;
    }
    let mut records = Vec::new();
    for row in reader.records() {
        let row = row?;
        let field = |position: usize| row.get(position).unwrap_or_default().to_owned();
        let common_name = field(name);
        records.push(Record {
            structure: field(structure),
            smiles: field(smiles),
            name: if common_name == "NA" {
                String::new()
            } else {
                common_name
            },
            organism: field(organism),
            organism_name: field(organism_name),
            lineage: lineage.map(field),
        });
    }
    Ok(records)
}

/// Writes the files of the atlas into `directory`, creating it when needed.
///
/// # Errors
///
/// Returns a [`BuildError`] when a file cannot be written or the atlas holds more structures than `u32` can index.
pub fn write(built: &Built, directory: &Path) -> Result<(), BuildError> {
    let details = directory.join("structures");
    fs::create_dir_all(&details).map_err(file_error(&details))?;
    let create = |path: &Path| {
        File::create(path)
            .map(BufWriter::new)
            .map_err(file_error(path))
    };

    let index = directory.join("index.json");
    serde_json::to_writer(create(&index)?, &built.index)?;

    let pairs = directory.join("pairs.bin");
    let mut pair_file = create(&pairs)?;
    for &structure in &built.pairs {
        let structure = u32::try_from(structure).map_err(|_| BuildError::TooManyStructures)?;
        pair_file
            .write_all(&structure.to_le_bytes())
            .map_err(file_error(&pairs))?;
    }
    pair_file.flush().map_err(file_error(&pairs))?;

    let shares = directory.join("shares.bin");
    fs::write(&shares, &built.shares).map_err(file_error(&shares))?;

    for (chunk, structures) in built
        .details
        .chunks(built.index.chunk_size.max(1))
        .enumerate()
    {
        let path = details.join(format!("{chunk}.json"));
        serde_json::to_writer(create(&path)?, structures)?;
    }
    Ok(())
}
