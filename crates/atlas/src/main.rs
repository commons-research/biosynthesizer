//! Assembles a structure-organism table from query answers and builds the files of an atlas from a table.

use std::{path::PathBuf, process::ExitCode};

use biosynthesizer_atlas::{
    assemble::{assemble, read_answers},
    build::{BuildError, Provenance, build, read_lotus, write, write_lotus},
};
use clap::{Args, Parser, Subcommand};

const CHUNK_STRUCTURES: usize = 2_000;

#[derive(Parser)]
#[command(
    version,
    about = "Builds a structure-organism atlas ordered by biosynthetic origin"
)]
struct Arguments {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Builds the files of an atlas from a structure-organism table.
    Build(BuildArguments),
    /// Assembles a structure-organism table from the files `pull.sh` fetched.
    Assemble(AssembleArguments),
}

#[derive(Args)]
struct BuildArguments {
    /// Table with the columns of a LOTUS frozen metadata file, optionally gzip compressed.
    #[arg(long)]
    input: PathBuf,
    /// Directory that receives the atlas files.
    #[arg(long)]
    output: PathBuf,
    /// Title of the dataset, shown with the atlas.
    #[arg(long)]
    title: String,
    /// Address of a page that describes the dataset.
    #[arg(long)]
    link: String,
    /// Licence of the dataset.
    #[arg(long)]
    licence: String,
    /// Number of worker threads.
    #[arg(long, default_value_t = 4)]
    threads: usize,
}

#[derive(Args)]
struct AssembleArguments {
    /// Directory `pull.sh` wrote the query answers and the lineage table into.
    #[arg(long)]
    answers: PathBuf,
    /// Table to write, gzip compressed when its name ends in `.gz`.
    #[arg(long)]
    output: PathBuf,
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
    match arguments.command {
        Command::Build(arguments) => run_build(arguments),
        Command::Assemble(arguments) => run_assemble(&arguments),
    }
}

fn run_assemble(arguments: &AssembleArguments) -> Result<(), CliError> {
    let assembled = assemble(&read_answers(&arguments.answers)?);
    write_lotus(&assembled.records, &arguments.output)?;
    eprintln!(
        "{} pairs written, {} left out for want of SMILES, {} for want of a taxon name, {} organisms without lineage",
        assembled.records.len(),
        assembled.pairs_without_smiles,
        assembled.pairs_without_taxon_name,
        assembled.organisms_without_lineage
    );
    Ok(())
}

fn run_build(arguments: BuildArguments) -> Result<(), CliError> {
    let records = read_lotus(&arguments.input)?;
    let provenance = Provenance {
        title: arguments.title,
        link: arguments.link,
        licence: arguments.licence,
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(arguments.threads)
        .build()?;
    let built = pool.install(|| build(&records, provenance, CHUNK_STRUCTURES));
    write(&built, &arguments.output)?;
    let index = &built.index;
    eprintln!(
        "{} rows, {} structures in {} nodes of the biosynthetic hierarchy, {} taxa, {} pairs",
        records.len(),
        index.structure_count,
        index.origins.len(),
        index.taxa.len(),
        index.source.pairs
    );
    Ok(())
}
