use core::{fmt, str::FromStr};

use crate::{Error, Pathway};

/// Biosynthetic building block, after Dewick (2009), figure 2.2, with the further units of chapters 6 to 8.
///
/// A unit may be partial or extended. A terpenoid that lost a methyl still counts its carbons as `C5`,
/// and an amino acid residue keeps its carboxyl carbon.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BuildingBlock {
    /// One-carbon unit, a methyl or methylenedioxy carbon from S-adenosylmethionine or a methylene bridge of formaldehyde.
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
    /// Order in which the building blocks are listed.
    pub const ALL: [Self; 17] = [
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

    /// What the block is and where it comes from, as one sentence.
    #[must_use]
    pub const fn description(self) -> &'static str {
        match self {
            Self::C1 => {
                "One-carbon unit, a methyl or methylenedioxy carbon from S-adenosylmethionine or a methylene bridge of formaldehyde."
            }
            Self::C2 => "Acetate unit, through malonyl-CoA or methylmalonyl-CoA.",
            Self::C5 => "Isoprene unit.",
            Self::Secologanin => {
                "Secologanin fragment of nine or ten carbons found in terpenoid indole alkaloids."
            }
            Self::C6C3 => "Phenylpropyl unit from phenylalanine or tyrosine.",
            Self::C6C2 => "Phenylethyl unit, a shortened phenylpropyl unit.",
            Self::C6C1 => "Benzyl unit, a shortened phenylpropyl unit.",
            Self::C6C2N => "Phenylethylamine unit from phenylalanine or tyrosine.",
            Self::IndoleC2N => "Tryptamine unit from tryptophan.",
            Self::Anthranilate => "Anthranilic acid unit.",
            Self::C4N => "Pyrrolidine unit from ornithine.",
            Self::C5N => "Piperidine unit from lysine.",
            Self::NicotinicAcid => "Pyridine unit from nicotinic acid.",
            Self::Histidine => "Imidazole unit with its two side-chain carbons, from histidine.",
            Self::AminoAcid => "Aliphatic amino acid residue.",
            Self::Sugar => "Monosaccharide, cyclitol or glycerol unit.",
            Self::Purine => "Purine ring.",
        }
    }

    /// SMILES of the unit on its own, without what a natural product adds to it.
    ///
    /// A unit found in a structure may be shorter, longer or rearranged.
    #[must_use]
    pub const fn skeleton(self) -> &'static str {
        match self {
            Self::C1 => "C",
            Self::C2 => "CC",
            Self::C5 => "CC(C)CC",
            Self::Secologanin => "CCC(C)C(CC)C(C)C",
            Self::C6C3 => "CCCc1ccccc1",
            Self::C6C2 => "CCc1ccccc1",
            Self::C6C1 => "Cc1ccccc1",
            Self::C6C2N => "NCCc1ccccc1",
            Self::IndoleC2N => "NCCc1c[nH]c2ccccc12",
            Self::Anthranilate => "Cc1ccccc1N",
            Self::C4N => "C1CCNC1",
            Self::C5N => "C1CCNCC1",
            Self::NicotinicAcid => "c1ccncc1",
            Self::Histidine => "CCc1c[nH]cn1",
            Self::AminoAcid => "NCC=O",
            Self::Sugar => "OCC1OC(O)C(O)C(O)C1O",
            Self::Purine => "c1ncc2[nH]cnc2n1",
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

const READING_ORDER: [BuildingBlock; 17] = [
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

/// Writes the number of units of each block for a reader, as in `C6C3 + 3 × C2`.
///
/// Whatever order `formula` lists them in, the units that hold nitrogen or an aromatic ring
/// come first, then the chain units, then the sugar and one-carbon units.
#[must_use]
pub fn formula_text(formula: &[(BuildingBlock, usize)]) -> String {
    let written: Vec<String> = READING_ORDER
        .iter()
        .filter_map(|&block| formula.iter().find(|entry| entry.0 == block))
        .map(|&(block, count)| {
            if count == 1 {
                block.name().to_owned()
            } else {
                format!("{count} × {block}")
            }
        })
        .collect();
    written.join(" + ")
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
