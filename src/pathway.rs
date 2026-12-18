use core::{fmt, str::FromStr};

use crate::Error;

/// Biosynthetic pathway that supplies a building block, after the chapters 2 to 8 of Dewick (2009).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Pathway {
    /// Acetate pathway of fatty acids and polyketides (chapter 3).
    Acetate,
    /// Shikimate pathway of aromatic amino acids and phenylpropanoids (chapter 4).
    Shikimate,
    /// Mevalonate and methylerythritol phosphate pathways of terpenoids and steroids (chapter 5).
    Terpenoid,
    /// Aliphatic amino acids, peptides and the alkaloid units they supply (chapters 6 and 7).
    AminoAcid,
    /// Carbohydrates (chapter 8).
    Carbohydrate,
    /// Purine nucleotides, the source of purine alkaloids (chapter 6).
    Nucleotide,
    /// One-carbon units carried by S-adenosylmethionine (chapter 2).
    OneCarbon,
}

impl Pathway {
    /// Order in which per-pathway values are stored and reported.
    pub const ALL: [Self; 7] = [
        Self::Acetate,
        Self::Shikimate,
        Self::Terpenoid,
        Self::AminoAcid,
        Self::Carbohydrate,
        Self::Nucleotide,
        Self::OneCarbon,
    ];

    /// Position of the pathway in [`Self::ALL`].
    #[must_use]
    pub const fn index(self) -> usize {
        match self {
            Self::Acetate => 0,
            Self::Shikimate => 1,
            Self::Terpenoid => 2,
            Self::AminoAcid => 3,
            Self::Carbohydrate => 4,
            Self::Nucleotide => 5,
            Self::OneCarbon => 6,
        }
    }

    /// Lowercase name, accepted back by [`FromStr`].
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Acetate => "acetate",
            Self::Shikimate => "shikimate",
            Self::Terpenoid => "terpenoid",
            Self::AminoAcid => "amino acid",
            Self::Carbohydrate => "carbohydrate",
            Self::Nucleotide => "nucleotide",
            Self::OneCarbon => "one-carbon",
        }
    }
}

impl fmt::Display for Pathway {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.name())
    }
}

impl FromStr for Pathway {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        Self::ALL
            .into_iter()
            .find(|pathway| pathway.name() == text)
            .ok_or_else(|| Error::UnknownPathway(text.to_owned()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_name_parses_back_to_its_pathway() {
        for pathway in Pathway::ALL {
            assert_eq!(pathway.to_string().parse::<Pathway>().ok(), Some(pathway));
        }
    }

    #[test]
    fn every_index_is_the_position_in_the_list() {
        for (position, pathway) in Pathway::ALL.into_iter().enumerate() {
            assert_eq!(pathway.index(), position);
        }
    }

    #[test]
    fn an_unknown_name_is_refused() {
        assert!(matches!(
            "alkaloid".parse::<Pathway>(),
            Err(Error::UnknownPathway(_))
        ));
    }
}
