use smiles_rs::SmilesErrorWithSpan;

/// Reasons an attribution or a name lookup is refused.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// The input holds no structure.
    #[error("the SMILES string is empty")]
    EmptySmiles,
    /// The input is not a valid SMILES string.
    #[error("invalid SMILES, {0}")]
    InvalidSmiles(SmilesErrorWithSpan),
    /// The text names no pathway.
    #[error("unknown pathway name `{0}`")]
    UnknownPathway(String),
    /// The text names no building block.
    #[error("unknown building block name `{0}`")]
    UnknownBuildingBlock(String),
    /// The text names no class.
    #[error("unknown class name `{0}`")]
    UnknownClass(String),
    /// The text names no cited work.
    #[error("unknown work `{0}`")]
    UnknownSource(String),
}

impl From<SmilesErrorWithSpan> for Error {
    fn from(error: SmilesErrorWithSpan) -> Self {
        Self::InvalidSmiles(error)
    }
}
