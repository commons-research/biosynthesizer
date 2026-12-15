//! Builds the files of an atlas from a LOTUS frozen metadata table.

use std::{path::PathBuf, process::ExitCode};

use biosynthesizer_atlas::build::{BuildError, Provenance, build, read_lotus, write};
use clap::Parser;

const CHUNK_STRUCTURES: usize = 2_000;

#[derive(Parser)]
#[command(
    version,
    about = "Builds a structure-organism atlas ordered by biosynthetic origin"
)]
struct Arguments {
    /// LOTUS frozen metadata table, optionally gzip compressed.
    #[arg(long)]
    input: PathBuf,
    /// Directory that receives the atlas files.
    #[arg(long)]
    output: PathBuf,
    /// Title of the dataset, shown with the atlas.
    #[arg(long)]
    title: String,
    /// Digital object identifier of the dataset.
    #[arg(long)]
    doi: String,
    /// Licence of the dataset.
    #[arg(long)]
    licence: String,
    /// Number of worker threads.
    #[arg(long, default_value_t = 4)]
    threads: usize,
}

#[derive(Debug, thiserror::Error)]
enum CliError {
    #[error(transparent)]
    Build(#[from] BuildError),
    #[error(transparent)]
    ThreadPool(#[from] rayon::ThreadPoolBuildError),
}

fn main() -> ExitCode {
    match run(Arguments::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn run(arguments: Arguments) -> Result<(), CliError> {
    let records = read_lotus(&arguments.input)?;
    let provenance = Provenance {
        title: arguments.title,
        doi: arguments.doi,
        licence: arguments.licence,
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(arguments.threads)
        .build()?;
    let built = pool.install(|| build(&records, provenance, CHUNK_STRUCTURES));
    write(&built, &arguments.output)?;
    let index = &built.index;
    eprintln!(
        "{} rows, {} structures in {} pathway sets and {} formulas, {} taxa, {} pairs",
        records.len(),
        index.structure_count,
        index.sets.len(),
        index.formulas.len(),
        index.taxa.len(),
        index.source.pairs
    );
    Ok(())
}
