//! Building of an atlas from the rows of a structure-organism table.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    fs::{self, File},
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
};

use biosynthesizer::{Attribution, Attributor, BuildingBlock, Class, Pathway};
use csv::StringRecord;
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use rayon::prelude::*;

use crate::{
    AtlasSpace, ClassNode, Detail, Index, NO_CLASS, Origin, OriginClass, PATHWAY_COUNT, Source,
    Taxon,
    space::{Space, lay_out},
    wikidata_shard,
};

const _: () = assert!(Pathway::ALL.len() == PATHWAY_COUNT);

/// Number of files the Wikidata lookup is split into, so that a page fetches one small file to find a structure.
const WIKIDATA_SHARDS: usize = 256;

/// Rank of each entry of [`Record::lineage`].
pub const RANKS: [&str; 7] = [
    "domain", "kingdom", "phylum", "class", "order", "family", "genus",
];

/// Columns of a LOTUS table that hold a structure, its SMILES and name, an organism and its name.
const LOTUS_COLUMNS: [&str; 5] = [
    "structure_wikidata",
    "structure_smiles",
    "structure_nameTraditional",
    "organism_wikidata",
    "organism_name",
];

/// Columns of a LOTUS table that hold the lineage of the organism, one per entry of [`RANKS`].
pub(crate) const LOTUS_LINEAGE_COLUMNS: [&str; 7] = [
    "organism_taxonomy_01domain",
    "organism_taxonomy_02kingdom",
    "organism_taxonomy_03phylum",
    "organism_taxonomy_04class",
    "organism_taxonomy_05order",
    "organism_taxonomy_06family",
    "organism_taxonomy_08genus",
];

/// Order in which a formula lists its blocks, nitrogen and aromatic units before the chain units.
const BLOCK_ORDER: [BuildingBlock; 17] = [
    BuildingBlock::IndoleC2N,
    BuildingBlock::C6C2N,
    BuildingBlock::Anthranilate,
    BuildingBlock::C6C3,
    BuildingBlock::C6C2,
    BuildingBlock::C6C1,
    BuildingBlock::Purine,
    BuildingBlock::NicotinicAcid,
    BuildingBlock::Histidine,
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
    /// Address of a page that describes the dataset.
    pub link: String,
    /// Licence the dataset is distributed under.
    pub licence: String,
}

/// The content of the files of an atlas.
#[derive(Debug, Clone, PartialEq)]
pub struct Built {
    /// Content of `index.json`.
    pub index: Index,
    /// Structure index of every pair, in the order of the taxa.
    pub pairs: Vec<usize>,
    /// Content of `shares.bin`.
    pub shares: Vec<u8>,
    /// Content of `classes.bin`, the position in [`Index::classes`] of the class of each
    /// structure, or 255 for a structure without a class.
    pub classes: Vec<u8>,
    /// Details of every structure, in index order.
    pub details: Vec<Detail>,
    /// Content of each `wikidata/<shard>.json`, the structure index of each Wikidata item of the shard.
    pub wikidata: Vec<BTreeMap<String, usize>>,
    /// Chemical-space layout in the order of [`Self::details`], when supplied.
    pub space: Option<AtlasSpace>,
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
    /// A coordinate in the placement is not a finite number.
    #[error("invalid coordinate `{value}` for structure `{structure}`")]
    InvalidCoordinate {
        /// Structure identifier.
        structure: String,
        /// Coordinate field.
        value: String,
    },
    /// The layout names a structure that does not occur in the table.
    #[error("placement names unknown structure `{0}`")]
    UnknownPlacementStructure(String),
    /// A branch names a structure without a position.
    #[error("placement branch touches unplaced structure `{0}`")]
    UnplacedBranchStructure(String),
}

struct Classified {
    /// Labels of the nodes of the biosynthetic hierarchy the structure belongs to, widest first.
    lineage: Vec<String>,
    class: String,
    class_byte: u8,
    shares: [u8; PATHWAY_COUNT],
    pathways: String,
    blocks: String,
}

/// Writes the number of units of each block, such as `C6C3 + 3 × C2`.
fn formula_label(formula: &[(BuildingBlock, usize)]) -> String {
    let blocks: Vec<String> = formula
        .iter()
        .map(|&(block, count)| {
            if count == 1 {
                block.name().to_owned()
            } else {
                format!("{count} × {block}")
            }
        })
        .collect();
    blocks.join(" + ")
}

/// Lists the entries of `formula` in the order of [`BLOCK_ORDER`].
fn in_block_order(formula: &[(BuildingBlock, usize)]) -> Vec<(BuildingBlock, usize)> {
    BLOCK_ORDER
        .iter()
        .filter_map(|&block| formula.iter().find(|entry| entry.0 == block).copied())
        .collect()
}

/// Labels of the nodes of the biosynthetic hierarchy a structure belongs to, widest first.
///
/// They are the pathways that supply the core skeleton, the blocks of that skeleton, the number
/// of units of each, and the partners that hang on it. A structure made of sugar and one-carbon
/// units alone has no core skeleton and is filed by those units.
fn lineage(attribution: &Attribution) -> Vec<String> {
    let formula = attribution.core().map_or_else(
        || {
            let mut units: Vec<(BuildingBlock, usize)> = Vec::new();
            for unit in attribution.units() {
                match units.iter_mut().find(|entry| entry.0 == unit.block()) {
                    Some(entry) => entry.1 += 1,
                    None => units.push((unit.block(), 1)),
                }
            }
            in_block_order(&units)
        },
        |core| in_block_order(core.formula()),
    );
    if formula.is_empty() {
        return vec!["no building block".to_owned()];
    }
    let pathways: Vec<&str> = Pathway::ALL
        .into_iter()
        .filter(|&pathway| formula.iter().any(|(block, _)| block.pathway() == pathway))
        .map(Pathway::name)
        .collect();
    let blocks: Vec<&str> = formula.iter().map(|(block, _)| block.name()).collect();
    let partners: BTreeSet<String> = attribution
        .partners()
        .iter()
        .map(|partner| {
            if partner.formula().is_empty() {
                "unassigned carbons".to_owned()
            } else {
                formula_label(&in_block_order(partner.formula()))
            }
        })
        .collect();
    vec![
        pathways.join(" + "),
        blocks.join(" + "),
        formula_label(&formula),
        if partners.is_empty() {
            "no partner".to_owned()
        } else {
            format!(
                "partners {}",
                partners.into_iter().collect::<Vec<_>>().join(", ")
            )
        },
    ]
}

/// Position of `class` in [`Class::ALL`], which is the order of [`Index::classes`].
fn class_position(class: Class) -> Option<usize> {
    Class::ALL.iter().position(|&listed| listed == class)
}

fn classify(attributor: &Attributor, smiles: &str) -> Classified {
    let Ok(attribution) = attributor.attribute(smiles) else {
        return Classified {
            lineage: vec!["unreadable structure".to_owned()],
            class: String::new(),
            class_byte: NO_CLASS,
            shares: [0; PATHWAY_COUNT],
            pathways: String::new(),
            blocks: String::new(),
        };
    };
    let carbon_count = attribution.carbon_count().max(1);
    let mut shares = [0; PATHWAY_COUNT];
    for (share, pathway) in shares.iter_mut().zip(Pathway::ALL) {
        let scaled = (attribution.carbons(pathway) * 255 + carbon_count / 2) / carbon_count;
        *share = u8::try_from(scaled).unwrap_or(u8::MAX);
    }
    Classified {
        lineage: lineage(&attribution),
        class: attribution.class_summary(),
        class_byte: attribution
            .class()
            .and_then(class_position)
            .and_then(|position| u8::try_from(position).ok())
            .unwrap_or(NO_CLASS),
        shares,
        pathways: attribution.pathway_summary(),
        blocks: attribution.block_summary(),
    }
}

/// Returns the part of an entity address after its last slash.
fn identifier(address: &str) -> &str {
    address.rsplit('/').next().unwrap_or(address)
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

/// Finds the most specific class shared by more than half of the structures.
///
/// Any two strict-majority lineages must be nested, so the longest qualifying prefix is the most specific.
fn majority_class<'a>(lineages: impl Iterator<Item = &'a str>) -> Option<OriginClass> {
    let mut counts = HashMap::<&str, usize>::new();
    let mut total = 0;
    for lineage in lineages {
        total += 1;
        if !lineage.is_empty() {
            for (separator, _) in lineage.match_indices(" > ") {
                *counts.entry(&lineage[..separator]).or_default() += 1;
            }
            *counts.entry(lineage).or_default() += 1;
        }
    }
    counts
        .into_iter()
        .filter(|&(_, structures)| structures > total / 2)
        .max_by_key(|(lineage, _)| lineage.len())
        .map(|(lineage, structures)| OriginClass {
            lineage: lineage.to_owned(),
            structures,
        })
}

/// Orders the structures along the biosynthetic hierarchy and describes its nodes.
///
/// Siblings come largest first, and the structures of one node are ordered by name.
fn arrange_by_origin<'a, 'b>(
    classified: &'b [ClassifiedRecord<'a>],
) -> (Vec<&'b ClassifiedRecord<'a>>, Vec<Origin>) {
    let mut ordered = Vec::with_capacity(classified.len());
    let mut origins = Vec::new();
    arrange_level(
        classified.iter().collect(),
        0,
        None,
        &mut ordered,
        &mut origins,
    );
    (ordered, origins)
}

/// Appends the nodes found at `depth` among `members`, each followed by the nodes below it.
fn arrange_level<'a, 'b>(
    members: Vec<&'b ClassifiedRecord<'a>>,
    depth: usize,
    parent: Option<usize>,
    ordered: &mut Vec<&'b ClassifiedRecord<'a>>,
    origins: &mut Vec<Origin>,
) {
    let mut groups: BTreeMap<&str, Vec<&ClassifiedRecord>> = BTreeMap::new();
    let mut ending_here = Vec::new();
    for member in members {
        match member.1.lineage.get(depth) {
            Some(label) => groups.entry(label.as_str()).or_default().push(member),
            None => ending_here.push(member),
        }
    }
    ending_here.sort_by_key(|(record, _)| {
        (
            record.name.as_str(),
            record.smiles.as_str(),
            record.structure.as_str(),
        )
    });
    ordered.extend(ending_here);
    let mut groups: Vec<(&str, Vec<&ClassifiedRecord>)> = groups.into_iter().collect();
    groups.sort_by(|left, right| {
        right
            .1
            .len()
            .cmp(&left.1.len())
            .then_with(|| left.0.cmp(right.0))
    });
    for (label, group) in groups {
        let position = origins.len();
        let start = ordered.len();
        origins.push(Origin {
            label: label.to_owned(),
            parent,
            structures: start..start,
            class: majority_class(
                group
                    .iter()
                    .map(|(_, classified)| classified.class.as_str()),
            ),
        });
        arrange_level(group, depth + 1, Some(position), ordered, origins);
        origins[position].structures.end = ordered.len();
    }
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
///
/// # Errors
///
/// Returns a [`BuildError`] when a placement names an unknown structure, supplies an
/// invalid coordinate or names a branch endpoint without a position.
pub fn build(
    records: &[Record],
    provenance: Provenance,
    chunk_size: usize,
    placement: Option<&Placement>,
) -> Result<Built, BuildError> {
    let attributor = Attributor::new();
    let classified: Vec<ClassifiedRecord> = first_rows(records)
        .par_iter()
        .map(|(_, &record)| (record, classify(&attributor, &record.smiles)))
        .collect();
    let (ordered, origins) = arrange_by_origin(&classified);
    let position_of: HashMap<&str, usize> = ordered
        .iter()
        .enumerate()
        .map(|(position, (record, _))| (record.structure.as_str(), position))
        .collect();
    let (taxa, pairs, organisms) = arrange_by_taxonomy(records, &position_of);
    let details: Vec<Detail> = ordered
        .iter()
        .map(|(record, class)| Detail {
            smiles: record.smiles.clone(),
            name: record.name.clone(),
            wikidata: identifier(&record.structure).to_owned(),
            class: class.class.clone(),
            pathways: class.pathways.clone(),
            blocks: class.blocks.clone(),
        })
        .collect();
    let mut wikidata = vec![BTreeMap::new(); WIKIDATA_SHARDS];
    for (position, detail) in details.iter().enumerate() {
        if let Some(shard) = wikidata_shard(&detail.wikidata, WIKIDATA_SHARDS) {
            wikidata[shard].insert(detail.wikidata.clone(), position);
        }
    }

    let space = placement
        .map(|placement| placement.align(&details))
        .transpose()?;
    Ok(Built {
        index: Index {
            source: Source {
                title: provenance.title,
                link: provenance.link,
                licence: provenance.licence,
                pairs: pairs.len(),
                organisms,
            },
            pathways: Pathway::ALL
                .into_iter()
                .map(|pathway| pathway.name().to_owned())
                .collect(),
            classes: Class::ALL
                .iter()
                .map(|class| ClassNode {
                    name: class.name().to_owned(),
                    parent: class.parent().and_then(class_position),
                })
                .collect(),
            origins,
            taxa,
            structure_count: ordered.len(),
            chunk_size,
            wikidata_shards: WIKIDATA_SHARDS,
            has_space: space.is_some(),
        },
        pairs,
        shares: ordered.iter().flat_map(|(_, class)| class.shares).collect(),
        classes: ordered.iter().map(|(_, class)| class.class_byte).collect(),
        details,
        wikidata,
        space,
    })
}

/// The first row of each distinct structure, which supplies its SMILES string and name.
fn first_rows(records: &[Record]) -> BTreeMap<&str, &Record> {
    let mut first_rows: BTreeMap<&str, &Record> = BTreeMap::new();
    for record in records {
        first_rows
            .entry(record.structure.as_str())
            .or_insert(record);
    }
    first_rows
}

/// The structures of a table placed by structural similarity.
#[derive(Debug, Clone, PartialEq)]
pub struct Placed<'a> {
    /// Identifier of each distinct structure of the table.
    pub structures: Vec<&'a str>,
    /// Positions and branches, over the structures in that order.
    pub space: Space,
}

/// Places the distinct structures of `records`, each read from its first row.
#[must_use]
pub fn place(records: &[Record]) -> Placed<'_> {
    let rows = first_rows(records);
    let smiles: Vec<&str> = rows.values().map(|record| record.smiles.as_str()).collect();
    Placed {
        structures: rows.keys().map(|structure| identifier(structure)).collect(),
        space: lay_out(&smiles),
    }
}

/// Writes `positions.tsv`, a row per placed structure, and `edges.tsv`, a row per branch, into `directory`.
///
/// # Errors
///
/// Returns a [`BuildError`] when the directory or a file cannot be written.
pub fn write_space(placed: &Placed<'_>, directory: &Path) -> Result<(), BuildError> {
    fs::create_dir_all(directory).map_err(file_error(directory))?;
    let create = |name: &str| {
        csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(directory.join(name))
    };

    let mut positions = create("positions.tsv")?;
    positions.write_record(["structure", "x", "y"])?;
    for (structure, position) in placed.structures.iter().zip(&placed.space.positions) {
        if let Some([x, y]) = position {
            positions.write_record([structure, x.to_string().as_str(), y.to_string().as_str()])?;
        }
    }
    positions
        .flush()
        .map_err(file_error(&directory.join("positions.tsv")))?;

    let mut edges = create("edges.tsv")?;
    edges.write_record(["structure", "neighbour"])?;
    for &[structure, neighbour] in &placed.space.edges {
        edges.write_record([placed.structures[structure], placed.structures[neighbour]])?;
    }
    edges
        .flush()
        .map_err(file_error(&directory.join("edges.tsv")))?;
    Ok(())
}

/// Chemical-space positions and branches keyed by structure identifier.
#[derive(Debug, Clone, PartialEq)]
pub struct Placement {
    /// Coordinates of each placed structure.
    pub positions: HashMap<String, [f32; 2]>,
    /// Branches as pairs of structure identifiers.
    pub branches: Vec<[String; 2]>,
}

impl Placement {
    fn align(&self, details: &[Detail]) -> Result<AtlasSpace, BuildError> {
        let indices: HashMap<_, _> = details
            .iter()
            .enumerate()
            .map(|(index, detail)| (detail.wikidata.as_str(), index))
            .collect();
        let index_of = |identifier: &str| {
            indices
                .get(identifier)
                .copied()
                .ok_or_else(|| BuildError::UnknownPlacementStructure(identifier.to_owned()))
        };
        let mut positions = vec![None; details.len()];
        for (identifier, &position) in &self.positions {
            let index = index_of(identifier)?;
            if let Some(value) = position.into_iter().find(|value| !value.is_finite()) {
                return Err(BuildError::InvalidCoordinate {
                    structure: identifier.clone(),
                    value: value.to_string(),
                });
            }
            positions[index] = Some(position);
        }
        let endpoint = |identifier: &str| {
            let index = index_of(identifier)?;
            positions[index]
                .ok_or_else(|| BuildError::UnplacedBranchStructure(identifier.to_owned()))?;
            Ok::<_, BuildError>(index)
        };
        let branches = self
            .branches
            .iter()
            .map(|[left, right]| Ok([endpoint(left)?, endpoint(right)?]))
            .collect::<Result<_, BuildError>>()?;
        Ok(AtlasSpace {
            positions,
            branches,
        })
    }
}

/// Reads the position and branch tables from a directory written by [`write_space`].
///
/// # Errors
///
/// Returns a [`BuildError`] if the files cannot be read, a required column is absent,
/// or a coordinate is invalid.
pub fn read_space(directory: &Path) -> Result<Placement, BuildError> {
    let open = |name: &str| {
        let path = directory.join(name);
        let file = File::open(&path).map_err(file_error(&path))?;
        Ok::<_, BuildError>(csv::ReaderBuilder::new().delimiter(b'\t').from_reader(file))
    };
    let mut position_rows = open("positions.tsv")?;
    let header = position_rows.headers()?;
    let structure = column(header, "structure")?;
    let horizontal = column(header, "x")?;
    let vertical = column(header, "y")?;
    let mut positions = HashMap::new();
    for row in position_rows.records() {
        let row = row?;
        let identifier = &row[structure];
        let coordinate = |index: usize| {
            let value = &row[index];
            value
                .parse::<f32>()
                .map_err(|_| BuildError::InvalidCoordinate {
                    structure: identifier.to_owned(),
                    value: value.to_owned(),
                })
        };
        positions.insert(
            identifier.to_owned(),
            [coordinate(horizontal)?, coordinate(vertical)?],
        );
    }

    let mut branch_rows = open("edges.tsv")?;
    let header = branch_rows.headers()?;
    let structure = column(header, "structure")?;
    let neighbour = column(header, "neighbour")?;
    let branches = branch_rows
        .records()
        .map(|row| {
            let row = row?;
            Ok([row[structure].to_owned(), row[neighbour].to_owned()])
        })
        .collect::<Result<_, csv::Error>>()?;

    Ok(Placement {
        positions,
        branches,
    })
}

pub(crate) fn file_error(path: &Path) -> impl FnOnce(io::Error) -> BuildError {
    let path = path.to_path_buf();
    move |source| BuildError::File { path, source }
}

/// Position of the column called `name` in the `header` of a table.
pub(crate) fn column(header: &StringRecord, name: &'static str) -> Result<usize, BuildError> {
    header
        .iter()
        .position(|field| field == name)
        .ok_or(BuildError::MissingColumn(name))
}

fn is_gzip(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("gz"))
}

/// Reads the rows of a LOTUS frozen metadata table, gzip compressed when its name ends in `.gz`.
///
/// # Errors
///
/// Returns a [`BuildError`] when the file cannot be read, is not a well-formed table, or lacks a column.
pub fn read_lotus(path: &Path) -> Result<Vec<Record>, BuildError> {
    let file = BufReader::new(File::open(path).map_err(file_error(path))?);
    let source: Box<dyn Read> = if is_gzip(path) {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut reader = csv::Reader::from_reader(source);
    let header = reader.headers()?.clone();
    let mut columns = [0; 5];
    for (position, name) in columns.iter_mut().zip(LOTUS_COLUMNS) {
        *position = column(&header, name)?;
    }
    let [structure, smiles, name, organism, organism_name] = columns;
    let mut lineage = [0; 7];
    for (position, name) in lineage.iter_mut().zip(LOTUS_LINEAGE_COLUMNS) {
        *position = column(&header, name)?;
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

fn write_rows(records: &[Record], sink: impl Write) -> Result<(), csv::Error> {
    let mut writer = csv::Writer::from_writer(sink);
    writer.write_record(LOTUS_COLUMNS.iter().chain(&LOTUS_LINEAGE_COLUMNS))?;
    for record in records {
        writer.write_record(
            [
                &record.structure,
                &record.smiles,
                &record.name,
                &record.organism,
                &record.organism_name,
            ]
            .into_iter()
            .chain(&record.lineage),
        )?;
    }
    writer.flush()?;
    Ok(())
}

/// Writes `records` as a table that [`read_lotus`] reads back, gzip compressed when the name of `path` ends in `.gz`.
///
/// # Errors
///
/// Returns a [`BuildError`] when the file cannot be written.
pub fn write_lotus(records: &[Record], path: &Path) -> Result<(), BuildError> {
    let mut file = BufWriter::new(File::create(path).map_err(file_error(path))?);
    if is_gzip(path) {
        let mut encoder = GzEncoder::new(&mut file, Compression::default());
        write_rows(records, &mut encoder)?;
        encoder.finish().map_err(file_error(path))?;
    } else {
        write_rows(records, &mut file)?;
    }
    file.flush().map_err(file_error(path))
}

/// Writes the files of the atlas into `directory`, creating it when needed.
///
/// # Errors
///
/// Returns a [`BuildError`] when a file cannot be written or the atlas holds more structures than `u32` can index.
pub fn write(built: &Built, directory: &Path) -> Result<(), BuildError> {
    let details = directory.join("structures");
    fs::create_dir_all(&details).map_err(file_error(&details))?;
    let lookup = directory.join("wikidata");
    fs::create_dir_all(&lookup).map_err(file_error(&lookup))?;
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

    let classes = directory.join("classes.bin");
    fs::write(&classes, &built.classes).map_err(file_error(&classes))?;

    if let Some(space) = &built.space {
        let path = directory.join("space.bin");
        let mut file = create(&path)?;
        for position in &space.positions {
            for value in position.unwrap_or([f32::NAN; 2]) {
                file.write_all(&value.to_le_bytes())
                    .map_err(file_error(&path))?;
            }
        }
        file.flush().map_err(file_error(&path))?;

        let path = directory.join("tree.bin");
        let mut file = create(&path)?;
        for &structure in space.branches().iter().flatten() {
            let structure = u32::try_from(structure).map_err(|_| BuildError::TooManyStructures)?;
            file.write_all(&structure.to_le_bytes())
                .map_err(file_error(&path))?;
        }
        file.flush().map_err(file_error(&path))?;
    }

    for (chunk, structures) in built
        .details
        .chunks(built.index.chunk_size.max(1))
        .enumerate()
    {
        let path = details.join(format!("{chunk}.json"));
        serde_json::to_writer(create(&path)?, structures)?;
    }
    for (shard, positions) in built.wikidata.iter().enumerate() {
        let path = lookup.join(format!("{shard}.json"));
        serde_json::to_writer(create(&path)?, positions)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use biosynthesizer::Class;

    use super::majority_class;
    use crate::NO_CLASS;

    #[test]
    fn every_class_has_a_byte_of_its_own_apart_from_the_one_for_no_class() {
        assert!(Class::ALL.len() <= usize::from(NO_CLASS));
    }

    #[test]
    fn a_class_must_cover_more_than_half_of_all_structures() {
        for (lineages, expected) in [
            (
                &["A > B > C", "A > B > C", "A > B > D"][..],
                Some(("A > B > C", 2)),
            ),
            (&["A > B", "A > C", "D"][..], Some(("A", 2))),
            (&["A > B > C", "A > B", "A > D", ""][..], Some(("A", 3))),
            (&["A > B > C", "A > B > D"][..], Some(("A > B", 2))),
            (&["A", "B"][..], None),
            (&["A", ""][..], None),
            (&[][..], None),
        ] {
            let class = majority_class(lineages.iter().copied());
            assert_eq!(
                class
                    .as_ref()
                    .map(|class| (class.lineage.as_str(), class.structures)),
                expected
            );
        }
    }
}
