//! Command line front end of the `biosynthesizer` library.

use std::{
    fs::File,
    io::{self, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
    process::ExitCode,
    time::{Duration, Instant},
};

use biosynthesizer::{Attribution, Attributor, BuildingBlock};
use clap::{Parser, Subcommand};
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use rayon::prelude::*;

const BATCH_ROWS: usize = 20_000;

#[derive(Parser)]
#[command(
    version,
    about = "Attributes natural product structures to Dewick biosynthetic building blocks"
)]
struct Arguments {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Prints the pathways and units of one structure.
    Attribute {
        /// Structure as a SMILES string.
        smiles: String,
    },
    /// Appends attribution columns to every row of a delimited table.
    Table {
        /// Input table, comma or tab separated by its extension, optionally gzip compressed.
        #[arg(long)]
        input: PathBuf,
        /// Name of the column that holds the SMILES strings.
        #[arg(long)]
        smiles_column: String,
        /// Output table, written with the delimiter and compression its extension names.
        #[arg(long)]
        output: PathBuf,
        /// Number of worker threads.
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
}

#[derive(Debug, thiserror::Error)]
enum CliError {
    #[error(transparent)]
    Attribution(#[from] biosynthesizer::Error),
    #[error("reading or writing `{path}`")]
    File {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    #[error(transparent)]
    Table(#[from] csv::Error),
    #[error("column `{0}` is absent from the table header")]
    MissingColumn(String),
    #[error(transparent)]
    ThreadPool(#[from] rayon::ThreadPoolBuildError),
    #[error(transparent)]
    Output(#[from] io::Error),
}

fn main() -> ExitCode {
    match run(Arguments::parse().command) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn run(command: Command) -> Result<(), CliError> {
    let attributor = Attributor::new();
    match command {
        Command::Attribute { smiles } => print_attribution(&attributor.attribute(&smiles)?),
        Command::Table {
            input,
            smiles_column,
            output,
            threads,
        } => attribute_table(&attributor, &input, &smiles_column, &output, threads),
    }
}

fn print_attribution(attribution: &Attribution) -> Result<(), CliError> {
    let mut out = io::stdout().lock();
    writeln!(out, "pathway\tcarbons\tfraction")?;
    for share in attribution.pathways() {
        writeln!(
            out,
            "{}\t{}\t{:.3}",
            share.pathway, share.carbons, share.fraction
        )?;
    }
    writeln!(
        out,
        "unassigned\t{}\t",
        attribution.unassigned_carbons().len()
    )?;
    writeln!(out, "\nblock\tcarbons\trule\tatoms")?;
    for unit in attribution.units() {
        let atoms: Vec<String> = unit.atoms().iter().map(ToString::to_string).collect();
        writeln!(
            out,
            "{}\t{}\t{}\t{}",
            unit.block(),
            unit.carbons(),
            unit.rule(),
            atoms.join(",")
        )?;
    }
    Ok(())
}

/// Renders the pathway carbon counts as `shikimate:9;acetate:6`.
fn pathway_field(attribution: &Attribution) -> String {
    let entries: Vec<String> = attribution
        .pathways()
        .iter()
        .map(|share| format!("{}:{}", share.pathway, share.carbons))
        .collect();
    entries.join(";")
}

/// Renders the number of units of each block as `C6C3:1;C2:3`, in order of first appearance.
fn block_field(attribution: &Attribution) -> String {
    let mut counts: Vec<(BuildingBlock, usize)> = Vec::new();
    for unit in attribution.units() {
        match counts.iter_mut().find(|entry| entry.0 == unit.block()) {
            Some(entry) => entry.1 += 1,
            None => counts.push((unit.block(), 1)),
        }
    }
    let entries: Vec<String> = counts
        .iter()
        .map(|(block, count)| format!("{block}:{count}"))
        .collect();
    entries.join(";")
}

fn delimiter(path: &Path) -> u8 {
    let uncompressed = if is_gzip(path) {
        path.with_extension("")
    } else {
        path.to_path_buf()
    };
    let is_tab_separated = uncompressed.extension().is_some_and(|extension| {
        extension.eq_ignore_ascii_case("tsv") || extension.eq_ignore_ascii_case("tab")
    });
    if is_tab_separated { b'\t' } else { b',' }
}

fn is_gzip(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("gz"))
}

struct RowResult {
    fields: [String; 4],
    failed: bool,
    elapsed: Duration,
}

fn attribute_row(attributor: &Attributor, smiles: &str) -> RowResult {
    let start = Instant::now();
    let (fields, failed) = match attributor.attribute(smiles) {
        Ok(attribution) => (
            [
                pathway_field(&attribution),
                block_field(&attribution),
                format!("{:.3}", attribution.coverage()),
                String::new(),
            ],
            false,
        ),
        Err(error) => (
            [
                String::new(),
                String::new(),
                String::new(),
                error.to_string(),
            ],
            true,
        ),
    };
    RowResult {
        fields,
        failed,
        elapsed: start.elapsed(),
    }
}

fn attribute_table(
    attributor: &Attributor,
    input: &Path,
    smiles_column: &str,
    output: &Path,
    threads: usize,
) -> Result<(), CliError> {
    let file_error = |path: &Path| {
        let path = path.to_path_buf();
        move |source| CliError::File { path, source }
    };
    let source = BufReader::new(File::open(input).map_err(file_error(input))?);
    let source: Box<dyn Read> = if is_gzip(input) {
        Box::new(MultiGzDecoder::new(source))
    } else {
        Box::new(source)
    };
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter(input))
        .flexible(true)
        .from_reader(source);

    let sink = BufWriter::new(File::create(output).map_err(file_error(output))?);
    let sink: Box<dyn Write> = if is_gzip(output) {
        Box::new(GzEncoder::new(sink, Compression::default()))
    } else {
        Box::new(sink)
    };
    let mut writer = csv::WriterBuilder::new()
        .delimiter(delimiter(output))
        .flexible(true)
        .from_writer(sink);

    let mut header = reader.headers()?.clone();
    let smiles_index = header
        .iter()
        .position(|name| name == smiles_column)
        .ok_or_else(|| CliError::MissingColumn(smiles_column.to_owned()))?;
    for name in [
        "biosynthesizer_pathways",
        "biosynthesizer_blocks",
        "biosynthesizer_coverage",
        "biosynthesizer_error",
    ] {
        header.push_field(name);
    }
    writer.write_record(&header)?;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    let start = Instant::now();
    let (mut rows, mut failures) = (0_usize, 0_usize);
    let mut slowest: (Duration, String) = (Duration::ZERO, String::new());
    let mut records = reader.records();
    loop {
        let batch: Vec<csv::StringRecord> = records
            .by_ref()
            .take(BATCH_ROWS)
            .collect::<Result<_, _>>()?;
        if batch.is_empty() {
            break;
        }
        let results: Vec<RowResult> = pool.install(|| {
            batch
                .par_iter()
                .map(|record| {
                    attribute_row(attributor, record.get(smiles_index).unwrap_or_default())
                })
                .collect()
        });
        for (mut record, result) in batch.into_iter().zip(results) {
            rows += 1;
            failures += usize::from(result.failed);
            if result.elapsed > slowest.0 {
                slowest = (
                    result.elapsed,
                    record.get(smiles_index).unwrap_or_default().to_owned(),
                );
            }
            for field in &result.fields {
                record.push_field(field);
            }
            writer.write_record(&record)?;
        }
    }
    writer.flush()?;
    eprintln!(
        "{rows} rows, {failures} without attribution, {:.1} s, slowest structure {:.3} s `{}`",
        start.elapsed().as_secs_f64(),
        slowest.0.as_secs_f64(),
        slowest.1
    );
    Ok(())
}
