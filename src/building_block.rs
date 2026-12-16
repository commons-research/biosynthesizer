use core::{fmt, str::FromStr};

use crate::{Error, Pathway};

/// Biosynthetic building block, after Dewick (2009), figure 2.2, with the further units of chapters 6 to 8.
///
/// A unit may be partial or extended. A terpenoid that lost a methyl still counts its carbons as `C5`,
/// and an amino acid residue keeps its carboxyl carbon.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BuildingBlock {
    /// Methyl or methylenedioxy carbon from S-adenosylmethionine.
    C1,
    /// Acetate unit, through malonyl-CoA or methylmalonyl-CoA.
    C2,
    /// Isoprene unit.
    C5,
    /// Secologanin fragment of nine or ten carbons found in terpenoid indole alkaloids.
    Secologanin,
    /// Phenylpropyl unit from phenylalanine or tyrosine.
    C6C3,
    /// Phenylethyl unit, a shortened phenylpropyl unit.
    C6C2,
    /// Benzyl unit, a shortened phenylpropyl unit.
    C6C1,
    /// Phenylethylamine unit from phenylalanine or tyrosine.
    C6C2N,
    /// Tryptamine unit from tryptophan.
    IndoleC2N,
    /// Anthranilic acid unit.
    Anthranilate,
    /// Pyrrolidine unit from ornithine.
    C4N,
    /// Piperidine unit from lysine.
    C5N,
    /// Pyridine unit from nicotinic acid.
    NicotinicAcid,
    /// Imidazole unit with its two side-chain carbons, from histidine.
    Histidine,
    /// Aliphatic amino acid residue.
    AminoAcid,
    /// Monosaccharide, cyclitol or glycerol unit.
    Sugar,
    /// Purine ring.
    Purine,
}

impl BuildingBlock {
    pub(crate) const ALL: [Self; 17] = [
        Self::C1,
        Self::C2,
        Self::C5,
        Self::Secologanin,
        Self::C6C3,
        Self::C6C2,
        Self::C6C1,
        Self::C6C2N,
        Self::IndoleC2N,
        Self::Anthranilate,
        Self::C4N,
        Self::C5N,
        Self::NicotinicAcid,
        Self::Histidine,
        Self::AminoAcid,
        Self::Sugar,
        Self::Purine,
    ];

    /// Name in Dewick's notation, accepted back by [`FromStr`].
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::C1 => "C1",
            Self::C2 => "C2",
            Self::C5 => "C5",
            Self::Secologanin => "secologanin",
            Self::C6C3 => "C6C3",
            Self::C6C2 => "C6C2",
            Self::C6C1 => "C6C1",
            Self::C6C2N => "C6C2N",
            Self::IndoleC2N => "indole.C2N",
            Self::Anthranilate => "anthranilate",
            Self::C4N => "C4N",
            Self::C5N => "C5N",
            Self::NicotinicAcid => "nicotinic acid",
            Self::Histidine => "imidazole.C2",
            Self::AminoAcid => "amino acid",
            Self::Sugar => "sugar",
            Self::Purine => "purine",
        }
    }

    /// Pathway that supplies this block.
    #[must_use]
    pub const fn pathway(self) -> Pathway {
        match self {
            Self::C1 => Pathway::OneCarbon,
            Self::C2 => Pathway::Acetate,
            Self::C5 | Self::Secologanin => Pathway::Terpenoid,
            Self::C6C3
            | Self::C6C2
            | Self::C6C1
            | Self::C6C2N
            | Self::IndoleC2N
            | Self::Anthranilate => Pathway::Shikimate,
            Self::C4N | Self::C5N | Self::NicotinicAcid | Self::Histidine | Self::AminoAcid => {
                Pathway::AminoAcid
            }
            Self::Sugar => Pathway::Carbohydrate,
            Self::Purine => Pathway::Nucleotide,
        }
    }
}

impl fmt::Display for BuildingBlock {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.name())
    }
}

impl FromStr for BuildingBlock {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        Self::ALL
            .into_iter()
            .find(|block| block.name() == text)
            .ok_or_else(|| Error::UnknownBuildingBlock(text.to_owned()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_name_parses_back_to_its_block() {
        for block in BuildingBlock::ALL {
            assert_eq!(block.to_string().parse::<BuildingBlock>().ok(), Some(block));
        }
    }

    #[test]
    fn an_unknown_name_is_refused() {
        assert!(matches!(
            "C7".parse::<BuildingBlock>(),
            Err(Error::UnknownBuildingBlock(_))
        ));
    }
}
