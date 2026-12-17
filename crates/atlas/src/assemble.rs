//! Assembly of the answers of the queries in `queries/` into the rows of a structure-organism table.
//!
//! `pull.sh` fetches the answers. A structure takes its isomeric SMILES, or its canonical SMILES
//! when it has none, and its English label as name. An organism takes its lineage from the Open
//! Tree of Life table of the LOTUS exporter, matched as the exporter matches it. An organism that
//! Wikidata gives an Open Tree of Life identifier needs a row with its name and that identifier,
//! and any other organism a row with its name.

use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::BufReader,
    path::Path,
};

use crate::build::{BuildError, LOTUS_LINEAGE_COLUMNS, Record, column, file_error};

/// How the lineage table writes a rank the organism has no taxon for.
const UNCLASSIFIED: &str = "notClassified";

/// One row of the lineage table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Lineage {
    /// Scientific name of the organism.
    pub organism_name: String,
    /// Open Tree of Life identifier of the organism.
    pub identifier: String,
    /// Names of the taxa the organism belongs to, one per entry of [`RANKS`](crate::build::RANKS), empty where unknown.
    pub ranks: [String; 7],
}

/// Answers of the queries, each a list of subject and value, and the lineage table.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Answers {
    /// Structure and organism of every pair.
    pub pairs: Vec<(String, String)>,
    /// Structure and isomeric SMILES.
    pub isomeric_smiles: Vec<(String, String)>,
    /// Structure and canonical SMILES.
    pub canonical_smiles: Vec<(String, String)>,
    /// Structure and English label.
    pub labels: Vec<(String, String)>,
    /// Organism and scientific name.
    pub taxon_names: Vec<(String, String)>,
    /// Organism and Open Tree of Life identifier.
    pub taxon_identifiers: Vec<(String, String)>,
    /// Rows of the lineage table.
    pub lineages: Vec<Lineage>,
}

/// The table and what did not enter it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Assembled {
    /// Rows of the table, ordered by structure and then by organism.
    pub records: Vec<Record>,
    /// Number of pairs left out because their structure has no SMILES.
    pub pairs_without_smiles: usize,
    /// Number of pairs left out because their organism has no scientific name.
    pub pairs_without_taxon_name: usize,
    /// Number of organisms of the table that the lineage table does not place.
    pub organisms_without_lineage: usize,
}

/// Maps each subject to the smallest of its values, so the order of an answer does not matter.
fn smallest_values(rows: &[(String, String)]) -> HashMap<&str, &str> {
    let mut values: HashMap<&str, &str> = HashMap::with_capacity(rows.len());
    for (subject, value) in rows {
        values
            .entry(subject.as_str())
            .and_modify(|kept| *kept = (*kept).min(value.as_str()))
            .or_insert(value.as_str());
    }
    values
}

/// Lineages of the table by organism name and identifier, and by organism name alone.
struct Lineages<'answers> {
    identified: HashMap<(&'answers str, &'answers str), &'answers [String; 7]>,
    named: HashMap<&'answers str, &'answers Lineage>,
}

impl<'answers> Lineages<'answers> {
    fn new(rows: &'answers [Lineage]) -> Self {
        let mut identified = HashMap::with_capacity(rows.len());
        let mut named: HashMap<&str, &Lineage> = HashMap::with_capacity(rows.len());
        for row in rows {
            identified.insert(
                (row.organism_name.as_str(), row.identifier.as_str()),
                &row.ranks,
            );
            named
                .entry(row.organism_name.as_str())
                .and_modify(|kept| {
                    if row.identifier < kept.identifier {
                        *kept = row;
                    }
                })
                .or_insert(row);
        }
        Self { identified, named }
    }

    /// Lineage of the organism called `name`, which Wikidata gives the `identifiers`.
    fn of(&self, name: &str, identifiers: &[&str]) -> Option<&'answers [String; 7]> {
        if identifiers.is_empty() {
            return self.named.get(name).map(|row| &row.ranks);
        }
        identifiers
            .iter()
            .find_map(|&identifier| self.identified.get(&(name, identifier)).copied())
    }
}

/// Joins the answers into one row per pair of a structure with SMILES and a named organism.
#[must_use]
pub fn assemble(answers: &Answers) -> Assembled {
    let isomeric = smallest_values(&answers.isomeric_smiles);
    let canonical = smallest_values(&answers.canonical_smiles);
    let labels = smallest_values(&answers.labels);
    let names = smallest_values(&answers.taxon_names);
    let lineages = Lineages::new(&answers.lineages);
    let mut identifiers: HashMap<&str, Vec<&str>> = HashMap::new();
    for (taxon, identifier) in &answers.taxon_identifiers {
        identifiers
            .entry(taxon.as_str())
            .or_default()
            .push(identifier.as_str());
    }
    for of_taxon in identifiers.values_mut() {
        of_taxon.sort_unstable();
    }

    let mut pairs: Vec<(&str, &str)> = answers
        .pairs
        .iter()
        .map(|(structure, organism)| (structure.as_str(), organism.as_str()))
        .collect();
    pairs.sort_unstable();
    pairs.dedup();

    let mut records = Vec::with_capacity(pairs.len());
    let mut pairs_without_smiles = 0;
    let mut pairs_without_taxon_name = 0;
    let mut unplaced = HashSet::new();
    for (structure, organism) in pairs {
        let Some(&smiles) = isomeric.get(structure).or_else(|| canonical.get(structure)) else {
            pairs_without_smiles += 1;
            continue;
        };
        let Some(&organism_name) = names.get(organism) else {
            pairs_without_taxon_name += 1;
            continue;
        };
        let of_taxon = identifiers.get(organism).map_or(&[][..], Vec::as_slice);
        let lineage = lineages
            .of(organism_name, of_taxon)
            .cloned()
            .unwrap_or_else(|| {
                unplaced.insert(organism);
                <[String; 7]>::default()
            });
        records.push(Record {
            structure: structure.to_owned(),
            smiles: smiles.to_owned(),
            name: labels
                .get(structure)
                .copied()
                .unwrap_or_default()
                .to_owned(),
            organism: organism.to_owned(),
            organism_name: organism_name.to_owned(),
            lineage,
        });
    }
    Assembled {
        records,
        pairs_without_smiles,
        pairs_without_taxon_name,
        organisms_without_lineage: unplaced.len(),
    }
}

/// Reads the subject and value of every row of the answer `file` in `directory`.
fn read_rows(directory: &Path, file: &str) -> Result<Vec<(String, String)>, BuildError> {
    let path = directory.join(file);
    let source = BufReader::new(File::open(&path).map_err(file_error(&path))?);
    csv::Reader::from_reader(source)
        .records()
        .map(|row| {
            let row = row?;
            let field = |position: usize| row.get(position).unwrap_or_default().to_owned();
            Ok((field(0), field(1)))
        })
        .collect()
}

/// Reads the lineage table `file` in `directory`, tab separated.
fn read_lineages(directory: &Path, file: &str) -> Result<Vec<Lineage>, BuildError> {
    let path = directory.join(file);
    let source = BufReader::new(File::open(&path).map_err(file_error(&path))?);
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(source);
    let header = reader.headers()?.clone();
    let organism_name = column(&header, "organism_name")?;
    let identifier = column(&header, "organism_taxonomy_ottid")?;
    let mut ranks = [0; 7];
    for (position, name) in ranks.iter_mut().zip(LOTUS_LINEAGE_COLUMNS) {
        *position = column(&header, name)?;
    }
    reader
        .records()
        .map(|row| {
            let row = row?;
            let field = |position: usize| row.get(position).unwrap_or_default();
            Ok(Lineage {
                organism_name: field(organism_name).to_owned(),
                identifier: field(identifier).to_owned(),
                ranks: ranks.map(|position| {
                    let taxon = field(position);
                    if taxon == UNCLASSIFIED {
                        String::new()
                    } else {
                        taxon.to_owned()
                    }
                }),
            })
        })
        .collect()
}

/// Reads the files `pull.sh` writes into `directory`.
///
/// # Errors
///
/// Returns a [`BuildError`] when a file cannot be read, is not a well-formed table, or the lineage table lacks a column.
pub fn read_answers(directory: &Path) -> Result<Answers, BuildError> {
    Ok(Answers {
        pairs: read_rows(directory, "pairs.csv")?,
        isomeric_smiles: read_rows(directory, "smiles_isomeric.csv")?,
        canonical_smiles: read_rows(directory, "smiles_canonical.csv")?,
        labels: read_rows(directory, "compound_label.csv")?,
        taxon_names: read_rows(directory, "taxon_name.csv")?,
        taxon_identifiers: read_rows(directory, "taxon_ott.csv")?,
        lineages: read_lineages(directory, "ott.tsv")?,
    })
}
