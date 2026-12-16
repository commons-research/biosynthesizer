//! Writes the reference drawings and their highlight overlays.

use std::{env, fs, path::PathBuf};

use biosynthesizer_depict::{DepictError, HighlightGroup, depict, render_svg};
use thiserror::Error;

const STYLE: &str =
    "<style>.acetate{color:#168158}.shikimate{color:#8747b5}.terpenoid{color:#ba5400}</style>";

#[derive(Debug, Error)]
enum SampleError {
    #[error(transparent)]
    Depict(#[from] DepictError),
    #[error(transparent)]
    Io(#[from] std::io::Error),
}

fn main() -> Result<(), SampleError> {
    let directory = env::args_os()
        .nth(1)
        .map_or_else(|| PathBuf::from("data/depict-samples"), PathBuf::from);
    fs::create_dir_all(&directory)?;
    for entry in include_str!("../tests/samples.tsv").lines() {
        let (name, smiles) = entry.split_once('\t').expect("sample name and SMILES");
        let depiction = depict(smiles)?;
        let mut indices = depiction.atoms().iter().enumerate().map(|(index, _)| index);
        let block_size = depiction.atoms().len().div_ceil(3).min(8);
        let atom_groups: Vec<Vec<_>> = (0..3)
            .map(|_| indices.by_ref().take(block_size).collect())
            .collect();
        let groups = std::array::from_fn::<_, 3, _>(|index| HighlightGroup {
            atoms: &atom_groups[index],
            class: ["acetate", "shikimate", "terpenoid"][index],
            label: None,
        });
        let mut svg = render_svg(&depiction, &groups);
        let start = svg.find('>').expect("SVG root tag") + 1;
        svg.insert_str(start, STYLE);
        fs::write(directory.join(format!("own-{name}.svg")), svg)?;
    }
    Ok(())
}
