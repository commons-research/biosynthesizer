//! Reading of pasted or uploaded structure lists and rendering of their results.

use biosynthesizer::{Attributor, PathwayShare, formula_text};

/// One structure to attribute, with the label the user gave it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Entry {
    pub(crate) smiles: String,
    pub(crate) name: String,
}

/// What the attribution of one entry produced.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Summary {
    pub(crate) shares: Vec<PathwayShare>,
    pub(crate) carbon_count: usize,
    /// Class lineage, empty without a class.
    pub(crate) class: String,
    pub(crate) pathways: String,
    pub(crate) blocks: String,
    /// Number of units of each block as a reader sees it, such as `C6C3 + 3 × C2`.
    pub(crate) formula: String,
    pub(crate) coverage: f64,
    /// Addresses of the works behind the class and the units, written apart by `;`.
    pub(crate) sources: String,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Row {
    pub(crate) entry: Entry,
    pub(crate) outcome: Result<Summary, String>,
}

/// Reads one structure per line, from a bare SMILES list, a `.smi` file or a delimited table.
///
/// A table is split on tabs when its first line holds one, otherwise on commas, otherwise on blanks.
/// A first line with a field naming `smiles` is taken as a header that locates the SMILES and name columns.
/// Without a header the first field is the SMILES string and the second is the name.
pub(crate) fn parse_entries(text: &str) -> Vec<Entry> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .peekable();
    let Some(&first) = lines.peek() else {
        return Vec::new();
    };
    let split: fn(&str) -> Vec<&str> = if first.contains('\t') {
        |line| line.split('\t').map(str::trim).collect()
    } else if first.contains(',') {
        |line| line.split(',').map(str::trim).collect()
    } else {
        |line| line.splitn(2, char::is_whitespace).map(str::trim).collect()
    };
    let header = split(first);
    let smiles_column = header
        .iter()
        .position(|field| field.to_ascii_lowercase().contains("smiles"));
    let (smiles_column, name_column) = match smiles_column {
        Some(smiles_column) => {
            lines.next();
            let name_column = header
                .iter()
                .position(|field| field.to_ascii_lowercase().contains("name"))
                .or_else(|| (0..header.len()).find(|&column| column != smiles_column));
            (smiles_column, name_column)
        }
        None => (0, Some(1)),
    };
    lines
        .filter_map(|line| {
            let fields = split(line);
            let smiles = fields
                .get(smiles_column)
                .filter(|smiles| !smiles.is_empty())?;
            let name = name_column
                .and_then(|column| fields.get(column))
                .copied()
                .unwrap_or_default();
            Some(Entry {
                smiles: (*smiles).to_owned(),
                name: name.to_owned(),
            })
        })
        .collect()
}

pub(crate) fn attribute_entry(attributor: &Attributor, entry: Entry) -> Row {
    let outcome = attributor
        .attribute(&entry.smiles)
        .map(|attribution| Summary {
            shares: attribution.pathways(),
            carbon_count: attribution.carbon_count(),
            class: attribution.class_summary(),
            pathways: attribution.pathway_summary(),
            blocks: attribution.block_summary(),
            formula: formula_text(&attribution.formula()),
            coverage: attribution.coverage(),
            sources: attribution.source_summary(),
        })
        .map_err(|error| error.to_string());
    Row { entry, outcome }
}

/// Renders the rows as a tab separated table with a header line.
pub(crate) fn results_table(rows: &[Row]) -> String {
    let mut table =
        String::from("smiles\tname\tclass\tpathways\tblocks\tcoverage\tsources\terror\n");
    for row in rows {
        let name = row.entry.name.replace('\t', " ");
        let line = match &row.outcome {
            Ok(summary) => format!(
                "{}\t{name}\t{}\t{}\t{}\t{:.3}\t{}\t\n",
                row.entry.smiles,
                summary.class,
                summary.pathways,
                summary.blocks,
                summary.coverage,
                summary.sources
            ),
            Err(error) => format!("{}\t{name}\t\t\t\t\t\t{error}\n", row.entry.smiles),
        };
        table.push_str(&line);
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(smiles: &str, name: &str) -> Entry {
        Entry {
            smiles: smiles.to_owned(),
            name: name.to_owned(),
        }
    }

    #[test]
    fn a_bare_list_gives_one_unnamed_entry_per_non_blank_line() {
        assert_eq!(
            parse_entries("CCO\n\n  c1ccccc1  \n"),
            vec![entry("CCO", ""), entry("c1ccccc1", "")]
        );
    }

    #[test]
    fn a_smi_line_keeps_the_text_after_the_first_blank_as_name() {
        assert_eq!(
            parse_entries("CCO ethyl alcohol\nCC(=O)O\tacetic acid"),
            vec![
                entry("CCO", "ethyl alcohol"),
                entry("CC(=O)O", "acetic acid")
            ]
        );
    }

    #[test]
    fn a_header_locates_the_smiles_and_name_columns() {
        let table = "compound_name\tmass\tstructure_smiles\nethanol\t46.07\tCCO\nbenzene\t78.11\tc1ccccc1\n";
        assert_eq!(
            parse_entries(table),
            vec![entry("CCO", "ethanol"), entry("c1ccccc1", "benzene")]
        );
    }

    #[test]
    fn a_comma_separated_table_without_header_reads_smiles_then_name() {
        assert_eq!(
            parse_entries("CCO,ethanol\nCC(=O)O,acetic acid"),
            vec![entry("CCO", "ethanol"), entry("CC(=O)O", "acetic acid")]
        );
    }

    #[test]
    fn rows_without_a_smiles_field_are_skipped() {
        assert_eq!(
            parse_entries("name\tsmiles\nwater\t\nethanol\tCCO"),
            vec![entry("CCO", "ethanol")]
        );
    }

    #[test]
    fn blank_input_gives_no_entry() {
        assert_eq!(parse_entries(" \n\n"), Vec::new());
    }

    #[test]
    fn the_results_table_reports_summaries_and_errors() {
        let attributor = Attributor::new();
        let rows = vec![
            attribute_entry(
                &attributor,
                entry("O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12", "naringenin"),
            ),
            attribute_entry(&attributor, entry("C1CC", "broken\tring")),
        ];
        let table = results_table(&rows);
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(
            lines[0],
            "smiles\tname\tclass\tpathways\tblocks\tcoverage\tsources\terror"
        );
        assert_eq!(
            lines[1],
            "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12\tnaringenin\taromatic amino acids and phenylpropanoids > aromatic polyketides with a shikimate starter > flavonoids and stilbenes\tshikimate:9;acetate:6\tC6C3:1;C2:3\t1.000\thttps://doi.org/10.1002/9780470742761.ch4\t"
        );
        assert!(
            lines[2].starts_with("C1CC\tbroken ring\t\t\t\t\t\tinvalid SMILES"),
            "{}",
            lines[2]
        );
    }
}
