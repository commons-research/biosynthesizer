//! The ordered rule table that assigns atoms to building blocks.

use core::fmt::Write as _;

use crate::{
    BuildingBlock::{
        self, AminoAcid, Anthranilate, C1, C2, C4N, C5, C5N, C6C1, C6C2, C6C2N, C6C3, Histidine,
        IndoleC2N, NicotinicAcid, Purine, Secologanin, Sugar,
    },
    classification::{STEROID_NUCLEUS, Substructure, substructure},
    reference::{Citation, Reference, Source},
};

/// One step of the attribution, applied to the atoms earlier steps left free.
pub struct Rule {
    pub(crate) name: &'static str,
    /// What the rule recognises, in a chemist's words.
    pub(crate) description: &'static str,
    /// Chapter and section of Dewick (2009), or the paper, that states the biosynthetic origin.
    pub(crate) reference: Reference,
    /// A structure on which the rule locates a unit when the whole table is applied.
    pub(crate) example: &'static str,
    pub(crate) kind: RuleKind,
}

impl Rule {
    /// Name that a [`Unit`](crate::Unit) reports for the rule that located it.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        self.name
    }

    /// What the rule recognises, in a chemist's words.
    #[must_use]
    pub const fn description(&self) -> &'static str {
        self.description
    }

    /// Chapter and section of Dewick (2009), or the paper, that states the biosynthetic origin.
    ///
    /// Each citation leads to its chapter or paper through [`Citation::url`].
    #[must_use]
    pub const fn reference(&self) -> Reference {
        self.reference
    }

    /// SMILES of a structure on which the rule locates a unit when the whole table is applied.
    #[must_use]
    pub const fn example(&self) -> &'static str {
        self.example
    }

    /// SMARTS pattern of the rule, which a fragment rule does not have.
    #[must_use]
    pub const fn smarts(&self) -> Option<&'static str> {
        match self.kind {
            RuleKind::Template { smarts, .. } | RuleKind::Packing { smarts, .. } => Some(smarts),
            RuleKind::Fragment { .. } | RuleKind::Fold { .. } => None,
        }
    }

    /// Building blocks the rule can assign, each named once.
    #[must_use]
    pub fn blocks(&self) -> Vec<BuildingBlock> {
        match self.kind {
            RuleKind::Template { blocks, .. } => {
                let mut distinct = Vec::new();
                for &(_, block) in blocks {
                    if !distinct.contains(&block) {
                        distinct.push(block);
                    }
                }
                distinct
            }
            RuleKind::Packing { block, .. } | RuleKind::Fragment { block, .. } => vec![block],
            RuleKind::Fold { .. } => vec![C2],
        }
    }

    /// How the rule decides which atoms form a unit, as one or two sentences.
    #[must_use]
    pub fn mechanism(&self) -> String {
        match self.kind {
            RuleKind::Template { blocks, .. } => {
                let units: Vec<String> = self
                    .blocks()
                    .into_iter()
                    .map(
                        |block| match blocks.iter().filter(|entry| entry.1 == block).count() {
                            1 => format!("one {block} unit"),
                            count => format!("{count} {block} units"),
                        },
                    )
                    .collect();
                format!(
                    "Each match of the pattern gives {}, when all of its mapped atoms are still unassigned.",
                    series(&units, "and")
                )
            }
            RuleKind::Packing {
                block,
                minimum_linked_units,
                signs,
                ..
            } => packing_mechanism(block, minimum_linked_units, signs),
            RuleKind::Fragment {
                anchors,
                located_by,
                block,
                minimum_carbons,
                maximum_carbons,
                minimum_bonds,
                anchor_bonds,
                links,
            } => {
                let size = if minimum_carbons == maximum_carbons {
                    maximum_carbons.to_string()
                } else {
                    format!("{minimum_carbons} to {maximum_carbons}")
                };
                let (carbons, pronoun) = match (maximum_carbons, links) {
                    (1, _) => ("unassigned carbon forms", "it"),
                    (_, FragmentLinks::Carbon) => (
                        "unassigned carbons joined by carbon to carbon bonds form",
                        "them",
                    ),
                    (_, FragmentLinks::CarbonOrFreeNitrogen) => (
                        "unassigned carbons joined by carbon to carbon bonds or through an unassigned nitrogen, leaving out an acyl group on that nitrogen, form",
                        "them",
                    ),
                };
                let ring = if anchor_bonds == AnchorBonds::CarbonInRing {
                    "ring "
                } else {
                    ""
                };
                let bonds = if minimum_bonds == 1 {
                    "bond links"
                } else {
                    "bonds link"
                };
                let partners = if anchor_bonds == AnchorBonds::Any {
                    "atoms"
                } else {
                    "carbons"
                };
                let anchors: Vec<String> = anchors.iter().map(ToString::to_string).collect();
                let located = if located_by.is_empty() {
                    String::new()
                } else {
                    let names: Vec<String> =
                        located_by.iter().map(|name| (*name).to_owned()).collect();
                    format!(" located by {}", series(&names, "or"))
                };
                format!(
                    "{size} {carbons} one {block} unit when at least {minimum_bonds} {ring}{bonds} {pronoun} to {partners} of {} units{located}.",
                    series(&anchors, "or")
                )
            }
            RuleKind::Fold { reads } => fold_mechanism(reads),
        }
    }
}

/// How a packing rule decides, for [`Rule::mechanism`].
fn packing_mechanism(
    block: BuildingBlock,
    minimum_linked_units: usize,
    signs: &[Substructure],
) -> String {
    let mut text = format!(
        "The pattern is laid over the unassigned atoms as many times as fit without overlap, and each copy is one {block} unit."
    );
    if minimum_linked_units > 1 {
        let _ = write!(
            text,
            " Copies are kept where at least {minimum_linked_units} of them are bonded together."
        );
    }
    if !signs.is_empty() {
        let names: Vec<String> = signs
            .iter()
            .map(|sign| format!("a {}", sign.name))
            .collect();
        let _ = write!(
            text,
            " They are kept only on a carbon skeleton that shows {}.",
            series(&names, "or")
        );
    }
    text
}

/// How a fold rule decides, for [`Rule::mechanism`].
fn fold_mechanism(reads: &[&str]) -> String {
    let names: Vec<String> = reads.iter().map(|name| (*name).to_owned()).collect();
    format!(
        "The carbons of the C2 units that {} located on one carbon skeleton are read again as one chain that passes once through each of them, and each two neighbouring carbons along it form one C2 unit, a lone first carbon when their number is odd. The chain chosen puts fewest carbons bearing oxygen at even places counted from its carboxyl end, then bears oxygen at its first carbonyl place, then splits fewest of the units already located.",
        series(&names, "or")
    )
}

/// Writes `items` as a list in running text, with `conjunction` before the last one.
fn series(items: &[String], conjunction: &str) -> String {
    match items.split_last() {
        Some((last, leading)) if !leading.is_empty() => {
            format!("{} {conjunction} {last}", leading.join(", "))
        }
        _ => items.concat(),
    }
}

/// The rules in the order the attribution applies them.
///
/// An earlier rule takes its atoms first, so the position of a rule is part of its meaning.
#[must_use]
pub const fn rules() -> &'static [Rule] {
    RULES
}

pub(crate) enum RuleKind {
    /// Every match claims its mapped atoms when all of them are free. Atoms sharing a map number form one unit.
    Template {
        smarts: &'static str,
        blocks: &'static [(u32, BuildingBlock)],
    },
    /// A largest set of disjoint matches, kept where at least `minimum_linked_units` of them are bonded together.
    ///
    /// When `signs` is not empty, a group of linked matches is kept only where the carbon skeleton it
    /// lies on shows one of them.
    Packing {
        smarts: &'static str,
        block: BuildingBlock,
        minimum_linked_units: usize,
        signs: &'static [Substructure],
    },
    /// A fragment of free atoms held together as `links` says, claimed whole when it is bonded to anchor units.
    ///
    /// An anchor unit holds one of the `anchors` blocks. When `located_by` names rules, it is also
    /// a unit that one of them located.
    Fragment {
        anchors: &'static [BuildingBlock],
        located_by: &'static [&'static str],
        block: BuildingBlock,
        minimum_carbons: usize,
        maximum_carbons: usize,
        minimum_bonds: usize,
        anchor_bonds: AnchorBonds,
        links: FragmentLinks,
    },
    /// The C2 units that the `reads` rules located, read again as one folded poly-beta-keto chain per carbon skeleton.
    Fold { reads: &'static [&'static str] },
}

/// What holds the atoms of a fragment together.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum FragmentLinks {
    /// Carbon to carbon bonds, so the fragment holds carbons only.
    Carbon,
    /// Carbon to carbon bonds and nitrogens that no unit holds, which then belong to the fragment.
    ///
    /// An acyl group on such a nitrogen stays outside, unless a ring holds the bond as in a lactam.
    CarbonOrFreeNitrogen,
}

/// Which bonds from a fragment to an anchor unit count towards `minimum_bonds`.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum AnchorBonds {
    /// Bonds to a carbon of the anchor unit.
    Carbon,
    /// Ring bonds to a carbon of the anchor unit, which mark a fused ring.
    CarbonInRing,
    /// Bonds to any atom of the anchor unit.
    Any,
}

const fn template(
    name: &'static str,
    description: &'static str,
    reference: Reference,
    smarts: &'static str,
    blocks: &'static [(u32, BuildingBlock)],
    example: &'static str,
) -> Rule {
    Rule {
        name,
        description,
        reference,
        example,
        kind: RuleKind::Template { smarts, blocks },
    }
}

const BUILDING_BLOCKS: Reference = Reference(&[Citation::dewick(2, "the building blocks")]);
const ACETATE: Reference = Reference(&[Citation::dewick(3, "the acetate pathway")]);
const POLYKETIDE_FOLD: Reference = Reference(&[
    Citation::dewick(
        3,
        "p. 101, oxygen on alternate carbons of a poly-beta-keto chain",
    ),
    Citation::dewick(
        3,
        "p. 102, fig. 3.72, the intact acetate units of alternariol",
    ),
    Citation::dewick(
        3,
        "p. 103, endocrocin losing the carboxyl beside a phenol to give emodin",
    ),
    Citation::dewick(
        2,
        "p. 12, fig. 2.3, the units of tetrahydrocannabinolic acid",
    ),
]);
const SHIKIMATE: Reference = Reference(&[Citation::dewick(4, "the shikimate pathway")]);
const TERPENOID: Reference = Reference(&[Citation::dewick(
    5,
    "the mevalonate and methylerythritol phosphate pathways",
)]);
const ONE_CARBON_BRIDGE: Reference = Reference(&[
    Citation::dewick(
        2,
        "the building blocks, the methylenedioxy group as a C1 unit",
    ),
    Citation::paper(
        Source::LePogamBeniddir2024,
        "sect. 3.1.1.4 and 3.1.4.1, formaldehyde as the extraneous unit of methylene-bridged alkaloid dimers",
    ),
]);
const STEROL_SIDE_CHAIN: Reference = Reference(&[Citation::dewick(
    5,
    "steroids, side-chain alkylation of sterols",
)]);
const REVERSE_PRENYL: Reference = Reference(&[
    Citation::paper(Source::WilliamsCox2003, "brevianamides and paraherquamides"),
    Citation::paper(Source::McIntosh2013, "cyanobactins"),
]);
const ORNITHINE: Reference = Reference(&[Citation::dewick(6, "alkaloids derived from ornithine")]);
const LYSINE: Reference = Reference(&[Citation::dewick(6, "alkaloids derived from lysine")]);
const NICOTINIC_ACID: Reference =
    Reference(&[Citation::dewick(6, "alkaloids derived from nicotinic acid")]);
const TYROSINE: Reference = Reference(&[Citation::dewick(6, "alkaloids derived from tyrosine")]);
const TRYPTOPHAN: Reference =
    Reference(&[Citation::dewick(6, "alkaloids derived from tryptophan")]);
const ANTHRANILIC_ACID: Reference = Reference(&[Citation::dewick(
    6,
    "alkaloids derived from anthranilic acid",
)]);
const HISTIDINE: Reference = Reference(&[Citation::dewick(6, "alkaloids derived from histidine")]);
const AMINATION: Reference = Reference(&[Citation::dewick(
    6,
    "alkaloids formed by amination reactions",
)]);
const PURINE_ALKALOIDS: Reference = Reference(&[Citation::dewick(6, "purine alkaloids")]);
const PEPTIDES: Reference = Reference(&[Citation::dewick(
    7,
    "peptides, proteins and other amino acid derivatives",
)]);
const CARBOHYDRATES: Reference = Reference(&[Citation::dewick(8, "carbohydrates")]);
const HYBRID_SYNTHETASES: Reference = Reference(&[Citation::paper(
    Source::BoettgerHertweck2013,
    "tetramic acids of fungal PKS-NRPS hybrids",
)]);
const HYBRID_PYRIDONES: Reference = Reference(&[Citation::paper(
    Source::BoettgerHertweck2013,
    "2-pyridones of fungal PKS-NRPS hybrids",
)]);
const HYBRID_CYTOCHALASANS: Reference = Reference(&[Citation::paper(
    Source::BoettgerHertweck2013,
    "cytochalasans of fungal PKS-NRPS hybrids",
)]);
const HYBRID_CHAIN: Reference = Reference(&[Citation::paper(
    Source::Fisch2013,
    "polyketide chains of iterative hybrid PKS-NRPS",
)]);
const LYCOPODIUM: Reference = Reference(&[Citation::paper(
    Source::Nett2023,
    "Lycopodium alkaloids from two lysine and two malonate-derived units",
)]);
const LYCOFLEXINE: Reference = Reference(&[Citation::paper(
    Source::Ayer1973,
    "lycoflexine from fawcettimine and formaldehyde",
)]);
const PELLETIERINE_UNITS: Reference = Reference(&[Citation::in_chapter(
    Source::Poupon2011,
    1,
    "Lycopodium alkaloids as pelletierine-type units",
)]);
const CERNUINE: Reference = Reference(&[Citation::paper(
    Source::Ho1971,
    "cernuine from two lysine-derived units",
)]);
const SERRATEZOMINE: Reference = Reference(&[Citation::in_chapter(
    Source::Poupon2011,
    1,
    "serratezomine A from serratinine",
)]);
const AROMATIC_C_METHYL: Reference = Reference(&[
    Citation::paper(Source::Ahuja2012, "fig. 2, 3-methylorsellinic acid"),
    Citation::dewick(4, "p. 183, anthraquinones of the o-succinylbenzoate route"),
    Citation::dewick(3, "p. 88, ansamycins"),
]);
const CYCLOPROPANE_FATTY_ACIDS: Reference = Reference(&[Citation::dewick(
    3,
    "p. 54, cyclopropane and cyclopropene fatty acids",
)]);
const COLCHICINE: Reference = Reference(&[Citation::dewick(
    6,
    "p. 360, fig. 6.68, colchicine from the phenethylisoquinoline autumnaline",
)]);
const SECOLOGANIN_SKELETONS: Reference = Reference(&[
    Citation::dewick(6, "terpenoid indole alkaloids"),
    Citation::paper(
        Source::LePogamBeniddir2024,
        "supplementary listing, monomer skeletons and bridging sites of the oligomers",
    ),
]);
const TRYPTOPHAN_UNIT: Reference = Reference(&[
    Citation::dewick(6, "alkaloids derived from tryptophan"),
    Citation::paper(
        Source::WilliamsCox2003,
        "p. 137, reduction of the tryptophan carbonyl of the paraherquamides",
    ),
]);
const PSEUDOINDOXYL: Reference = Reference(&[Citation::paper(
    Source::WilliamsCox2003,
    "p. 130, the indoxyl of the brevianamides by a pinacol-type rearrangement of a hydroxyindolenine",
)]);
const ARYLGLYCINES: Reference = Reference(&[
    Citation::dewick(
        7,
        "p. 447, the two arylglycines of vancomycin, and p. 452, phenylglycine",
    ),
    Citation::paper(
        Source::Challis2008,
        "p. 1563, 3,5-dihydroxyphenylglycine from four malonyl-CoA",
    ),
]);
const ELLAGIC_ACID: Reference = Reference(&[Citation::dewick(
    4,
    "p. 138, fig. 4.3, ellagic acid from hexahydroxydiphenic acid",
)]);
const XANTHONES: Reference = Reference(&[
    Citation::dewick(4, "the shikimate pathway"),
    Citation::paper(
        Source::LePogamBoustie2016,
        "xanthones of plants, fungi and lichens",
    ),
    Citation::dewick(3, "p. 123, sterigmatocystin"),
]);

const TERPENOID_SIGNS: &[Substructure] = &[
    substructure(
        "carbon with two one-carbon ends",
        "[#6](~[#6;!$([#6](~[#6])~[#6])])~[#6;!$([#6](~[#6])~[#6])]",
    ),
    substructure(
        "methyl on a carbon with four carbon neighbours",
        "[#6;$([#6](~[#6])(~[#6])(~[#6])~[#6])]~[#6;!$([#6](~[#6])~[#6])]",
    ),
    substructure(
        "run of three methyl branches four bonds apart",
        "[#6;!$([#6](~[#6])~[#6])]~[#6](~[#6])~[#6]~[#6]~[#6]~[#6](~[#6;!$([#6](~[#6])~[#6])])~[#6]~[#6]~[#6]~[#6](~[#6])~[#6;!$([#6](~[#6])~[#6])]",
    ),
    substructure(
        "pair of methyl branches five bonds apart in an open chain",
        "[#6;!$([#6](~[#6])~[#6])]~[#6;!R](~[#6])~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R](~[#6])~[#6;!$([#6](~[#6])~[#6])]",
    ),
    STEROID_NUCLEUS,
];

pub(crate) const RULES: &[Rule] = &[
    template(
        "heteroatom-methyl",
        "A methyl group on oxygen, nitrogen or sulfur, supplied by S-adenosylmethionine.",
        BUILDING_BLOCKS,
        "[CH3:1][#7,#8,#16]",
        &[(1, C1)],
        "COc1ccccc1",
    ),
    template(
        "methylenedioxy",
        "The carbon of a methylenedioxy bridge between two aromatic oxygens, which derives from an O-methyl group.",
        BUILDING_BLOCKS,
        "[CH2:1]([OX2]c)[OX2]c",
        &[(1, C1)],
        "c1ccc2OCOc2c1",
    ),
    template(
        "sterol-24-methyl",
        "The methyl or methylene carbon on C-24 of a sterol side chain, added by S-adenosylmethionine.",
        STEROL_SIDE_CHAIN,
        "[#6;$([#6]1~[#6]~[#6]~[#6]~[#6]~1)][#6;!R]([#6;!R])~[#6]~[#6]~[#6;!$([#6]1~[#6]~[#6]~[#6]~[#6]~1);!$([#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1)](-,=[CH3,CH2;!R;!$([CH2][#6]):1])~[#6;!a](~[#6])~[#6]",
        &[(1, C1)],
        "CC(C)C(C)CCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C",
    ),
    template(
        "sterol-24-ethyl",
        "The ethyl or ethylidene group on C-24 of a sterol side chain, built by two methylations with S-adenosylmethionine.",
        STEROL_SIDE_CHAIN,
        "[#6;$([#6]1~[#6]~[#6]~[#6]~[#6]~1)][#6;!R]([#6;!R])~[#6]~[#6]~[#6;!$([#6]1~[#6]~[#6]~[#6]~[#6]~1);!$([#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1)](-,=[CH2,CH;!R:1][CH3:2])~[#6;!a](~[#6])~[#6]",
        &[(1, C1), (2, C1)],
        "CCC(CCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C)C(C)C",
    ),
    template(
        "reverse-prenyl",
        "A reverse prenyl (1,1-dimethylallyl) group, bonded through its branched carbon to an aromatic carbon, a ring carbon beside an aromatic ring, an oxygen or a nitrogen.",
        REVERSE_PRENYL,
        "[CH2:1]=[CH:1][CX4:1]([CH3:1])([CH3:1])[c,#7,#8,$([CX4;R]c)]",
        &[(1, C5)],
        "C=CC(C)(C)c1[nH]c2ccccc2c1CC1NC(=O)C2CCCN2C1=O",
    ),
    template(
        "cyclitol",
        "A cyclohexane with oxygen or nitrogen on all six carbons, as in myo-inositol.",
        CARBOHYDRATES,
        "[CX4;R:1]1([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]1[#8,#7]",
        &[(1, Sugar)],
        "OC1C(O)C(O)C(O)C(O)C1O",
    ),
    template(
        "aminocyclitol",
        "A cyclohexane with oxygen or nitrogen on five carbons and one methylene, as in 2-deoxystreptamine.",
        CARBOHYDRATES,
        "[CX4;R1:1]1([#8,#7])[CX4;R1:1]([#8,#7])[CX4;R1:1]([#8,#7])[CX4;R1:1]([#8,#7])[CX4;R1:1]([#8,#7])[CH2;R1:1]1",
        &[(1, Sugar)],
        "NC1CC(N)C(O)C(O)C1O",
    ),
    template(
        "unsaturated-aminocyclitol",
        "A cyclohexene with a hydroxymethyl group, three hydroxyls and one nitrogen, as in valienamine.",
        CARBOHYDRATES,
        "[#6;R1:1]1=[#6;R1:1]([CH2:1][#8])[CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]1[#7]",
        &[(1, Sugar)],
        "NC1C=C(CO)C(O)C(O)C1O",
    ),
    template(
        "iminosugar",
        "A polyhydroxylated piperidine with a hydroxymethyl group, a sugar whose ring oxygen is replaced by nitrogen, as in 1-deoxynojirimycin.",
        CARBOHYDRATES,
        "[N;R1]1[CX4;R1:1][CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]([#8])[CX4;R1:1]1[CH2:1][#8]",
        &[(1, Sugar)],
        "OCC1NCC(O)C(O)C1O",
    ),
    template(
        "hexopyranose",
        "A hexose in its pyranose ring, joined through the anomeric carbon to oxygen, nitrogen, sulfur or an aromatic carbon. 6-Deoxy sugars and uronic acids are included.",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R:1][CX4;R:1]([#8,#7])[CX4;R:1][CX4;R:1]([CH3,$([CH2][#8,#7,#16]),$([CX3](=O)[#8,#7]):1])[OX2;R]1",
        &[(1, Sugar)],
        "OCC1OC(O)C(O)C(O)C1O",
    ),
    template(
        "deoxyhexopyranose",
        "A pyranose that lacks oxygen on some ring carbons, as in the deoxy and amino sugars of macrolides and aminoglycosides.",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R;$(C[#8,#7]),$(C[CX4;R][CX4;R][#8,#7]):1][CX4;R:1][CX4;R:1][CX4;R:1]([CH3,$([CH2][#8,#7,#16]),$([CX3](=O)[#8,#7]),$([CX4]([CH3])[#8,#7]):1])[OX2;R]1",
        &[(1, Sugar)],
        "CC(N)C1CCC(N)C(O)O1",
    ),
    template(
        "pentopyranose",
        "A pentose in its pyranose ring, as in xylose and arabinose.",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CX4;R:1]([#8,#7])[CH2;R:1][OX2;R]1",
        &[(1, Sugar)],
        "OC1COC(O)C(O)C1O",
    ),
    template(
        "ketofuranose",
        "A ketohexose in its furanose ring, as in fructose.",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16]):1]1([CH2:1][#8])[CX4;R:1]([#8])[CX4;R:1]([#8])[CX4;R:1]([CH2:1][#8])[OX2;R]1",
        &[(1, Sugar)],
        "OCC1OC(O)(CO)C(O)C1O",
    ),
    template(
        "aldofuranose",
        "A pentose in its furanose ring, as in ribose and 2-deoxyribose.",
        CARBOHYDRATES,
        "[CX4;R;$(C([OX2;R])[#8,#7,#16,c]):1]1[CX4;R:1][CX4;R:1]([#8,#7])[CX4;R:1]([CH3,$([CH2][#8,#7,#16]),$([CX3](=O)[#8,#7]):1])[OX2;R]1",
        &[(1, Sugar)],
        "OCC1OC(O)C(O)C1O",
    ),
    template(
        "hexose-chain",
        "An open chain of six carbons with oxygen on each, as in glucitol and gluconic acid.",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[CX4;!R:1]([#8,#7])[CX4;!R:1]([#8])[CX4;!R:1]([#8])[CX4;!R:1]([#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)C(O)C(O)C(O)CO",
    ),
    template(
        "pentose-chain",
        "An open chain of five carbons with oxygen on each, as in ribitol.",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[CX4;!R:1]([#8,#7])[CX4;!R:1]([#8])[CX4;!R:1]([#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)C(O)C(O)CO",
    ),
    template(
        "alditol-chain",
        "An open chain of four carbons with oxygen on each, as in erythritol.",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[CX4;!R;!$([#6](~[#6])(~[#6])~[#6]):1]([#8])[CX4;!R;!$([#6](~[#6])(~[#6])~[#6]):1]([#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)C(O)CO",
    ),
    template(
        "triose",
        "Three carbons in a row with oxygen on each, as in glycerol.",
        CARBOHYDRATES,
        "[#6;!R;!$([#6](~[#6])~[#6]):1](~[#8])[#6;!R;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])[#6;!R;!$([#6](~[#6])~[#6]):1]~[#8]",
        &[(1, Sugar)],
        "OCC(O)CO",
    ),
    template(
        "purine",
        "The purine ring system, as in caffeine.",
        PURINE_ALKALOIDS,
        "[#6:1]1~[#7:1]~[#6:1]2~[#6:1](~[#7:1]~1)~[#7:1]~[#6:1]~[#7:1]~[#6:1]~2",
        &[(1, Purine)],
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    ),
    template(
        "benzyl-tetramic-acid",
        "A tetramic acid ring with a benzyl group, in which phenylalanine or tyrosine closes the end of a polyketide chain.",
        HYBRID_SYNTHETASES,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[CH2:1][#6;R1:1]1[#7;R1:1][#6;R1:2](=[OX1])[#6;R:2]~[#6;R:1](~[#8])1",
        &[(1, C6C3), (2, C2)],
        "CCC(C)C=C(C)C=CC(O)=C1C(=O)NC(Cc2ccc(O)cc2)C1=O",
    ),
    template(
        "aryl-2-pyridone",
        "A 2-pyridone with an aryl group on C-5 and an acyl group on C-3, the ring expansion of a tyrosine tetramic acid.",
        HYBRID_PYRIDONES,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1-[#6;R1:1]1~[#6;R1:1]~[#7;R1:1]~[#6;R1:2](~[#8])~[#6;R1:2]([#6]~[#8])~[#6;R1:1]1~[#8]",
        &[(1, C6C3), (2, C2)],
        "CCC(C)C=C(C)C=CC(=O)c1c(O)c(-c2ccc(O)cc2)cn(O)c1=O",
    ),
    template(
        "benzyl-isoindolone",
        "The isoindolone of a cytochalasan with a benzyl group, in which phenylalanine or tyrosine closes the end of a polyketide chain.",
        HYBRID_CYTOCHALASANS,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[CH2:1][CX4;H1;R:1]1[NX3;R:1][#6;R:2](=[OX1])[#6;R:2]2[CX4;R:1]1~[#6;R]~[#6;R]~[#6;R]~[#6;R]~2",
        &[(1, C6C3), (2, C2)],
        "C=C1C(C)C2C(Cc3ccccc3)NC(=O)C23C(OC(C)=O)C=CC(C)(O)C(=O)C(C)CC=CC3C1O",
    ),
    template(
        "indolylmethyl-isoindolone",
        "The isoindolone of a chaetoglobosin, in which tryptophan closes the end of a polyketide chain.",
        HYBRID_CYTOCHALASANS,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1[c:1]([c:1][n:1]2)[CH2:1][CX4;H1;R:1]1[NX3;R:1][#6;R:2](=[OX1])[#6;R:2]2[CX4;R:1]1~[#6;R]~[#6;R]~[#6;R]~[#6;R]~2",
        &[(1, IndoleC2N), (2, C2)],
        "CC1=CC(C)CC=CC2C3OC3(C)C(C)C3C(Cc4c[nH]c5ccccc45)NC(=O)C23C(=O)C=CC(=O)C1O",
    ),
    template(
        "alkyl-isoindolone",
        "The isoindolone of a cytochalasan with an alkyl group, in which an aliphatic amino acid such as leucine closes the end of a polyketide chain.",
        HYBRID_CYTOCHALASANS,
        "[CH2,CH3;!R][CX4;H1;R:1]1[NX3;R:1][#6;R:2](=[OX1])[#6;R:2]2[CX4;R:1]1~[#6;R]~[#6;R]~[#6;R]~[#6;R]~2",
        &[(1, AminoAcid), (2, C2)],
        "CC1=CC2C=C(C)C(C)C3C(CC(C)C)NC(=O)C23C(=O)C=CC(O)C(O)CC1",
    ),
    template(
        "tryptophan",
        "The indole ring with all three side-chain carbons, where tryptophan keeps its carboxyl carbon. The carboxyl carbon carries oxygen or, once its amide is reduced, is a methylene on nitrogen, as in the paraherquamides.",
        TRYPTOPHAN_UNIT,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1~[#6:1](~[#6:1]~[#6:1](~[#7:1])~[#6;$([#6]~[#8]),$([CH2][#7]):1])~[#6:1]~[#7:1]~2",
        &[(1, IndoleC2N)],
        "NC(Cc1c[nH]c2ccccc12)C(=O)O",
    ),
    template(
        "indole-c2n",
        "The indole ring with two side-chain carbons and the nitrogen they carry, as in tryptamine.",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1~[#6:1](~[#6:1]~[#6:1]~[#7:1])~[#6:1]~[#7:1]~2",
        &[(1, IndoleC2N)],
        "NCCc1c[nH]c2ccc(O)cc12",
    ),
    template(
        "pseudoindoxyl-tryptophan",
        "A spiro-indoxyl with all three side-chain carbons of tryptophan, where the side chain has moved from C-3 to C-2 of the indole, as in brevianamide A.",
        PSEUDOINDOXYL,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1[#6:1](~[OX1])[#6;X4:1]([#6;!a:1][#6;!a:1]([#7:1])[#6;$([#6]~[#8]),$([CH2][#7]):1])[#7:1]2",
        &[(1, IndoleC2N)],
        "CC1(C)C2CC34CCCN3C(=O)C2(CC12Nc1ccccc1C2=O)NC4=O",
    ),
    template(
        "pseudoindoxyl-c2n",
        "A spiro-indoxyl with two side-chain carbons and the nitrogen they carry, where the side chain has moved from C-3 to C-2 of the indole, as in mitragynine pseudoindoxyl.",
        PSEUDOINDOXYL,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1[#6:1](~[OX1])[#6;X4:1]([#6;!a:1][#6;!a:1][#7:1])[#7:1]2",
        &[(1, IndoleC2N)],
        "CCC1CN2CCC3(Nc4cccc(OC)c4C3=O)C2CC1C(=COC)C(=O)OC",
    ),
    template(
        "indole-nucleus",
        "The indole ring alone, where the side chain cannot be traced.",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1][c:1]2[c:1]1~[#6:1]~[#6:1]~[#7:1]~2",
        &[(1, IndoleC2N)],
        "c1ccc2[nH]ccc2c1",
    ),
    template(
        "cinchona-quinoline",
        "The quinoline ring of the Cinchona alkaloids with the carbon it carries, formed by rearrangement of the indole of tryptophan.",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1]2[n:1][c:1][c:1][c:1]([#6;!a:1][#6;!a][#7:1])[c:1]2[c:1]1",
        &[(1, IndoleC2N)],
        "COc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1",
    ),
    template(
        "camptothecin-quinoline",
        "The quinoline ring of camptothecin with the carbons that remain of the tryptamine side chain, formed by rearrangement of the indole.",
        TRYPTOPHAN,
        "[c:1]1[c:1][c:1][c:1]2[n:1][c:1]3[#6][#7:1][#6:1][c:1]3[c:1][c:1]2[c:1]1",
        &[(1, IndoleC2N)],
        "CCC1(O)C(=O)OCc2c1cc1-c3nc4ccccc4cc3Cn1c2=O",
    ),
    template(
        "histidine",
        "An imidazole ring with two side-chain carbons, as in histamine.",
        HISTIDINE,
        "[#7;R1:1]1~[#6;R1:1]~[#7;R1:1]~[#6;R1:1]~[#6;R1:1]~1[#6;!a:1]~[#6;!a:1]",
        &[(1, Histidine)],
        "NCCc1c[nH]cn1",
    ),
    template(
        "dihydroxyphenylglycine",
        "3,5-Dihydroxyphenylglycine, an amino acid whose eight carbons are four acetate units joined by a polyketide synthase, as in vancomycin. The alpha carbon keeps its hydrogen and is not part of a ring fused to the aromatic ring.",
        ARYLGLYCINES,
        "[c:2]1([CX4;H1;!$([CX4]1[#7]**cc1);!$([CX4]1[#7]*cc1):1]([#7])[CX3:1](=[OX1])[#7,#8])[c:2][c:3]([#8])[c:3][c:4]([#8])[c:4]1",
        &[(1, C2), (2, C2), (3, C2), (4, C2)],
        "NC(C(=O)O)c1cc(O)cc(O)c1",
    ),
    template(
        "arylglycine",
        "Phenylglycine or 4-hydroxyphenylglycine with nitrogen and carboxyl carbon kept, phenylalanine or tyrosine shortened by one carbon. The alpha carbon keeps its hydrogen, carries an acid, ester or amide carbon, and is not part of a ring fused to the aromatic ring.",
        ARYLGLYCINES,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[CX4;H1;!$([CX4]1[#7]**cc1);!$([CX4]1[#7]*cc1):1]([#7:1])[CX3:1](=[OX1])[#7,#8]",
        &[(1, C6C2)],
        "NC(C(=O)O)c1ccc(O)cc1",
    ),
    template(
        "phenylalanine",
        "Phenylalanine or tyrosine with nitrogen and carboxyl carbon kept, as in the amino acids themselves and their peptides.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[CX4:1][CX4:1]([#7:1])[CX3:1]=[OX1]",
        &[(1, C6C3)],
        "NC(Cc1ccccc1)C(=O)O",
    ),
    template(
        "thiazole-residue",
        "A cysteine residue closed into a thiazole ring.",
        PEPTIDES,
        "[#16;R1:1]1~[#6]~[#7;R1:1]~[#6;R1:1]([#6:1])~[#6;R1:1]~1",
        &[(1, AminoAcid)],
        "Cc1nc(cs1)C(O)=O",
    ),
    template(
        "oxazole-residue",
        "A serine or threonine residue closed into an oxazole ring.",
        PEPTIDES,
        "[#8;R1:1]1~[#6]~[#7;R1:1]~[#6;R1:1]([#6;$([#6]=[#8]):1])~[#6;R1:1]~1",
        &[(1, AminoAcid)],
        "Cc1nc(co1)C(O)=O",
    ),
    template(
        "tetramic-acid",
        "A tetramic acid ring, in which an amino acid closes the end of a polyketide chain.",
        HYBRID_SYNTHETASES,
        "[#7;R1:1]1[#6;R1:2](=[OX1])[#6;R:2]~[#6;R:1](~[#8])[#6;R1:1]1",
        &[(1, AminoAcid), (2, C2)],
        "CCC(C)C1NC(=O)C(C(C)=O)=C1O",
    ),
    Rule {
        name: "hybrid-polyketide-chain",
        description: "The polyketide chain of a PKS-NRPS hybrid, every carbon joined to the acetate end of a tetramic acid, 2-pyridone or isoindolone.",
        example: "CC=CC1C=CC2CC(C)CCC2C1(C)C(O)=C1C(=O)C(CO)N(C)C1=O",
        reference: HYBRID_CHAIN,
        kind: RuleKind::Fragment {
            anchors: &[C2],
            located_by: &[
                "benzyl-tetramic-acid",
                "aryl-2-pyridone",
                "benzyl-isoindolone",
                "indolylmethyl-isoindolone",
                "alkyl-isoindolone",
                "tetramic-acid",
            ],
            block: C2,
            minimum_carbons: 2,
            maximum_carbons: 40,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    template(
        "amino-acid",
        "The nitrogen, the alpha carbon and the carbonyl carbon of an amino acid.",
        PEPTIDES,
        "[#7:1][CX4:1][CX3:1]=[OX1]",
        &[(1, AminoAcid)],
        "CC(N)C(=O)O",
    ),
    Rule {
        name: "amino-acid-side-chain",
        description: "The side chain of an amino acid, up to four carbons on its alpha carbon.",
        example: "CC(C)CC(N)C(=O)O",
        reference: PEPTIDES,
        kind: RuleKind::Fragment {
            anchors: &[AminoAcid],
            located_by: &[],
            block: AminoAcid,
            minimum_carbons: 1,
            maximum_carbons: 4,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    template(
        "tropane",
        "The tropane bicycle. A pyrrolidine ring from ornithine is bridged by three carbons that remain of two acetate units.",
        ORNITHINE,
        "[N:1]1~[C:1]2~[C:1]~[C:1]~[C:1]~1~[C:2]~[C:2]~[C:2]~2",
        &[(1, C4N), (2, C2)],
        "CN1C2CCC1CC(O)C2",
    ),
    template(
        "pyrrolizidine",
        "The pyrrolizidine bicycle, two C4N units from ornithine that share one nitrogen.",
        ORNITHINE,
        "[C:1]1~[C:1]~[C:1]~[N:1]2~[C:2]~[C:2]~[C:2]~[C:1]~1~2",
        &[(1, C4N), (2, C4N)],
        "C1CC2CCCN2C1",
    ),
    template(
        "lycodane",
        "The lycodane skeleton of the Lycopodium alkaloids, two lysine-derived rings each carrying three carbons from malonate, as in lycodine and huperzine A.",
        LYCOPODIUM,
        "[#7:1]1~[#6:1]~[#6:1]~[#6:1]~[#6:1]2~[#6:1]~1~[#6:3]~[#6:3]3~[#6:3]~[#6:4](~[#6:4])~[#6:4]~[#6:2]~2(~[#7:2])~[#6:2]~3~[#6:2]~[#6:2]",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2)],
        "CC=C1C2CC3=C(C1(CC(=C2)C)N)C=CC(=O)N3",
    ),
    template(
        "lycopodane",
        "The lycopodane skeleton of the Lycopodium alkaloids, two lysine-derived rings each carrying three carbons from malonate and sharing one nitrogen, as in lycopodine.",
        LYCOPODIUM,
        "[#6:4]~[#6:4]1~[#6:3]~[#6:3]2~[#6:3]~[#6:1]~[#6:1]3~[#6:1]~[#6:1]~[#6:1]~[#7:2]4~[#6:2]~3(~[#6:4]~1)~[#6:2]~2~[#6:2]~[#6:2]~[#6:2]~4",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2)],
        "CC1CC2CC(=O)C3CCCN4C3(C1)C2CCC4",
    ),
    template(
        "lycoflexane",
        "The lycoflexane skeleton of the Lycopodium alkaloids, a fawcettimane with one more carbon that bridges the nitrogen and C4, as in lycoflexine.",
        LYCOFLEXINE,
        "[#6:4]~[#6:4]1~[#6:3]~[#6:3]2~[#6:3]~[#6:1]~[#6:1]36~[#6:2]~2(~[#6:2]~[#6:2]~[#6:2]~[#7:2](~[#6:5]~6)~[#6:1]~[#6:1]~[#6:1]~3)~[#6:2]~[#6:4]~1",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2), (5, C1)],
        "CC1CC2CC(=O)C34C2(CCCN(C3)CCC4)C(=O)C1",
    ),
    template(
        "fawcettimane",
        "The fawcettimane skeleton of the Lycopodium alkaloids, a lycopodane in which C4 is bonded to C12 in place of C13, as in fawcettimine.",
        LYCOPODIUM,
        "[#6:4]~[#6:4]1~[#6:3]~[#6:3]2~[#6:3]~[#6:1]~[#6:1]3~[#6:2]~2(~[#6:2]~[#6:2]~[#6:2]~[#7:2]~[#6:1]~[#6:1]~[#6:1]~3)~[#6:2]~[#6:4]~1",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2)],
        "CC1CC2CC(=O)C3C24CCCN(C4(C1)O)CCC3",
    ),
    template(
        "phlegmarane",
        "The phlegmarane skeleton of the Lycopodium alkaloids, two lysine-derived piperidine rings joined through their two three-carbon chains from malonate, as in phlegmarine.",
        LYCOPODIUM,
        "[#6:4]~[#6:4]1~[#6:3]~[#6:3](~[#6:3]~[#6:1]2~[#6:1]~[#6:1]~[#6:1]~[#6:1]~[#7:1]~2)~[#6:2]2~[#6:2]~[#6:2]~[#6:2]~[#7:2]~[#6:2]~2~[#6:4]~1",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2)],
        "CC1CC(C2CCCNC2C1)CC3CCCCN3",
    ),
    template(
        "seco-serratinine-skeleton",
        "The skeleton of serratezomine A, a fawcettimane in which the nitrogen is bonded to C4 and the bond from C4 to C5 is broken.",
        SERRATEZOMINE,
        "[#6:4]~[#6:4]1~[#6:3]~[#6:3](~[#6:3]~[#6:1])~[#6:2]2(~[#6:2]~[#6:2]~[#6:2]~[#7:2]3~[#6:1]~[#6:1]~[#6:1]~[#6:1]~3~2)~[#6:2]~[#6:4]~1",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2)],
        "CC1CC2C3(CCCN4C3CCC4)C(C1O)CC(=O)O2",
    ),
    template(
        "cernuane",
        "The cernuane skeleton of the Lycopodium alkaloids, two lysine-derived rings joined through an aminal carbon, each carrying three carbons from malonate, as in cernuine.",
        CERNUINE,
        "[#6:4]~[#6:4]1~[#6:4]~[#6:2]2~[#6:2]~[#6:2]~[#6:2]~[#6:2]3~[#7:2]~2~[#6:3](~[#6:3]~1)~[#6:3]~[#6:1]4~[#7:1]~3~[#6:1]~[#6:1]~[#6:1]~[#6:1]~4",
        &[(1, C5N), (2, C5N), (3, C2), (4, C2)],
        "CC1CC2CCCC3N2C(C1)CC4N3C(=O)CCC4",
    ),
    template(
        "pelletierine-decahydroquinoline",
        "A methyldecahydroquinoline with its linking carbon, the lysine-derived ring and the two three-carbon chains that a further pelletierine-type unit brings to a Lycopodium skeleton, as in lycoperine A.",
        PELLETIERINE_UNITS,
        "[#7:1]1~[#6:1]~[#6:1]~[#6:1]~[#6:1]2~[#6:1]~1~[#6;!a:2]~[#6;!a:2](~[#6;!a:2])~[#6;!a:3]~[#6;!a:3]~2~[#6;!a:3]~[#6;R]~[#7;R]",
        &[(1, C5N), (2, C2), (3, C2)],
        "CC1CC2C(=C(C1)CC3CCCC(N3)CC4=C5CCCN(C5CC(C4)C)C(=O)C)CCCN2C(=O)C",
    ),
    template(
        "pelletierine-quinolizidine",
        "A quinolizidine whose second ring is built from two three-carbon chains on one lysine-derived ring, as in cermizine C.",
        PELLETIERINE_UNITS,
        "[#6;!R:3]~[#6:3]1~[#6:3]~[#6:2](~[#6;!R:2])~[#6:2]~[#6:1]2~[#6:1]~[#6:1]~[#6:1]~[#6:1]~[#7:1]~1~2",
        &[(1, C5N), (2, C2), (3, C2)],
        "CC1CC(N2CCCCC2C1)C",
    ),
    template(
        "quinolizidine",
        "The quinolizidine bicycle, two C5N units from lysine that share one nitrogen.",
        LYSINE,
        "[C:1]1~[C:1]~[C:1]~[C:1]~[N:1]2~[C:2]~[C:2]~[C:2]~[C:2]~[C:1]~1~2",
        &[(1, C5N), (2, C5N)],
        "C1CCN2CCCCC2C1",
    ),
    template(
        "pyridone-quinolizidine",
        "A quinolizidine whose first ring is oxidised to a 2-pyridone, as in cytisine.",
        LYSINE,
        "[#6;$([#6]=[OX1]):1]1~[#6;X3:1]~[#6;X3:1]~[#6;X3:1]~[#6;X3:1]2~[#7;X3:1]~1~[CX4:2]~[CX4:2]~[CX4:2]~[CX4:2]~2",
        &[(1, C5N), (2, C5N)],
        "C1C2CNCC1C3=CC=CC(=O)N3C2",
    ),
    template(
        "propylpiperidine",
        "A 2-propylpiperidine made of four acetate units, with nitrogen added by amination, as in coniine.",
        AMINATION,
        "[CH3:1][CH2,CH:1][CH2,CH:2][C;R1:2]1~[C;R1:3]~[C;R1:3]~[C;R1:4]~[C;R1:4]~[N;R1]~1",
        &[(1, C2), (2, C2), (3, C2), (4, C2)],
        "CCCC1CCCCN1",
    ),
    template(
        "polyketide-piperidine",
        "A 2-methylpiperidine with a carbon chain at position 6, made of acetate units with nitrogen added by amination, as in pinidine.",
        AMINATION,
        "[CH3:1][C;R1:1]1~[C;R1:2]~[C;R1:2]~[C;R1:3]~[C;R1:3]([#6;!R;!$([#6]=[#8]);!$([#6]c)])~[N;R1]~1",
        &[(1, C2), (2, C2), (3, C2)],
        "CC=CC1CCCC(C)N1",
    ),
    template(
        "c6c2n",
        "An aromatic ring with a two-carbon chain that ends in nitrogen, as in dopamine and the tetrahydroisoquinolines.",
        TYROSINE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6:1][#6;!$([#6]=[#8]):1][#7;a,!$([#7]c):1]",
        &[(1, C6C2N)],
        "NCCc1ccc(O)c(O)c1",
    ),
    template(
        "colchicine-tropolone",
        "The tropolone ring of colchicine, the aromatic ring of tyrosine widened by one carbon of its side chain. It is fused to a ring that carries the aryl group of the phenylpropanoid unit.",
        COLCHICINE,
        "[#6;X3:1]1(~[#8])~[#6;X3:1](~[#8])~[#6:1]~[#6:1]~[#6;X3:1](-c)~[#6;X3:1]([CX4])~[#6:1]~1",
        &[(1, C6C1)],
        "CC(=O)NC1CCc2cc(OC)c(OC)c(OC)c2-c2ccc(OC)c(=O)cc21",
    ),
    template(
        "ipecac-monoterpenoid-unit",
        "The nine carbons that remain of secologanin in an ipecac alkaloid, between its two isoquinoline parts, as in emetine.",
        TYROSINE,
        "[#6;!a:1]1(c)[#6;!a:1][#6;!a:1]([#6;!a:1][#6:1](c)~[#7])[#6;!a:1]([#6;!a:1]~[#6;!a:1])[#6;!a:1][#7]1",
        &[(1, Secologanin)],
        "CCC1CN2CCc3ccccc3C2CC1CC1NCCc2ccccc12",
    ),
    template(
        "anthranilate",
        "An aromatic ring with nitrogen and, on the next ring carbon, one more carbon, as in anthranilic acid and the quinoline and acridine alkaloids it gives.",
        ANTHRANILIC_ACID,
        "[c:1]1[c:1][c:1][c:1][c:1]([#7:1])[c:1]1[#6:1]",
        &[(1, Anthranilate)],
        "Nc1ccccc1C(=O)O",
    ),
    template(
        "nicotinic-acid",
        "A pyridine or reduced pyridine ring with a carboxyl carbon at position 3, as in nicotinic acid and arecoline.",
        NICOTINIC_ACID,
        "[#7;R1:1]1~[#6;R1:1]~[#6;R1:1]([#6;$([#6](=O)[#8,#7]):1])~[#6;R1:1]~[#6;R1:1]~[#6;R1:1]~1",
        &[(1, NicotinicAcid)],
        "OC(=O)c1cccnc1",
    ),
    template(
        "pyridin-3-yl",
        "A pyridine ring that carries a carbon substituent at position 3, as in nicotine.",
        NICOTINIC_ACID,
        "[n;R1:1]1[c;R1:1][c;R1:1]([#6])[c;R1:1][c;R1:1][c;R1:1]1",
        &[(1, NicotinicAcid)],
        "CN1CCCC1c1cccnc1",
    ),
    template(
        "piperidine",
        "A piperidine ring that is part of no other ring, as in piperine.",
        LYSINE,
        "[N;R1:1]1~[C;R1:1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1:1]~1",
        &[(1, C5N)],
        "C1CCNCC1",
    ),
    template(
        "pyrrolidine",
        "A pyrrolidine ring that is part of no other ring, as in hygrine.",
        ORNITHINE,
        "[N;R1:1]1~[C;R1:1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1;!$(C(~[#6])(~[#6])~[#6]):1]~[C;R1:1]~1",
        &[(1, C4N)],
        "C1CCNC1",
    ),
    Rule {
        name: "lycopodium-ketide-carbons",
        description: "Three to six further carbons fused onto a Lycopodium skeleton at two places, read as the three-carbon chains of further pelletierine-type units, as in senepodine F.",
        example: "CC(=O)N1CCCC2C(CC3CCCC4CC(C)CC(C)N43)CC(C)CC21",
        reference: PELLETIERINE_UNITS,
        kind: RuleKind::Fragment {
            anchors: &[C5N],
            located_by: &[
                "lycodane",
                "lycopodane",
                "lycoflexane",
                "fawcettimane",
                "phlegmarane",
            ],
            block: C2,
            minimum_carbons: 3,
            maximum_carbons: 6,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "polycyclic-lysine-unit",
        description: "Four to six carbons fused onto a lysine-derived ring system at two places or more, read as a further lysine unit, as in aloperine.",
        example: "C1=C2CCCNC2C2CC1C1CCCCN1C2",
        reference: LYSINE,
        kind: RuleKind::Fragment {
            anchors: &[C5N],
            located_by: &[],
            block: C5N,
            minimum_carbons: 4,
            maximum_carbons: 6,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "nitrogen-linked-lysine-unit",
        description: "Four to six carbons held together by the nitrogen they bring and fused onto a lysine-derived ring system at two places or more, read as a further lysine unit, as in the outer ring of sparteine.",
        example: "C1CCN2CC3CC(C2C1)CN4C3CCCC4",
        reference: LYSINE,
        kind: RuleKind::Fragment {
            anchors: &[C5N],
            located_by: &[],
            block: C5N,
            minimum_carbons: 4,
            maximum_carbons: 6,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::CarbonOrFreeNitrogen,
        },
    },
    template(
        "n-acyl",
        "The first two carbons of an acyl group on nitrogen, as in an N-acetyl group.",
        ACETATE,
        "[#7][CX3:1](=[OX1])[CH3,CH2X4;!$(Cc):1]",
        &[(1, C2)],
        "CC(N)=O",
    ),
    Rule {
        name: "secologanin-unit",
        description: "The terpenoid part of a terpenoid indole alkaloid, eight to ten carbons that remain of secologanin, in their Corynanthe, Aspidosperma or Iboga arrangement.",
        example: "COC(=O)C1=COC(C)C2CN3CCc4c([nH]c5ccccc45)C3CC12",
        reference: TRYPTOPHAN,
        kind: RuleKind::Fragment {
            anchors: &[IndoleC2N],
            located_by: &[],
            block: Secologanin,
            minimum_carbons: 8,
            maximum_carbons: 10,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::Carbon,
        },
    },
    template(
        "aspidospermane-secologanin-ester",
        "The ten terpenoid carbons of an aspidospermane unit that keeps its C-22 and is bonded to a second alkaloid unit through them, found through the rings they close on N-4, C-2 and C-7 of their own tryptamine unit, as in voafrine A.",
        SECOLOGANIN_SKELETONS,
        "[#7]1~[#6]2~[#6:1](~[#6;!$([#6](~[#6])~[#6]):1])~[#6:1]~[#6:1]3(~[#6:1]~[#6:1])~[#6:1]~[#6:1]~[#6:1]~[#7]4~[#6]~[#6]~[#6]2(~[#6:1]34)~c5ccccc15",
        &[(1, Secologanin)],
        "CCC12C=C(C3C=CC4(CC)CC(C(=O)OC)=C5Nc6ccccc6C56CCN3C46)CN3CCC4(C(=C(C(=O)OC)C1)Nc1ccccc14)C32",
    ),
    template(
        "aspidospermane-secologanin",
        "The nine terpenoid carbons of an aspidospermane unit without C-22 that is bonded to a second alkaloid unit through them, found through the rings they close on N-4, C-2 and C-7 of their own tryptamine unit.",
        SECOLOGANIN_SKELETONS,
        "[#7]1~[#6]2~[#6:1]~[#6:1]~[#6:1]3(~[#6:1]~[#6:1])~[#6:1]~[#6:1]~[#6:1]~[#7]4~[#6]~[#6]~[#6]2(~[#6:1]34)~c5ccccc15",
        &[(1, Secologanin)],
        "CCC12CC3(CC4CC5(CC)C6OC6CN6CCC7(c8ccccc8N(C3)C47O)C65)C3=Nc4ccccc4C34CCN(CC3OC31)C42",
    ),
    template(
        "akuammicine-secologanin",
        "The nine terpenoid carbons of an akuammicine or strychnane unit that is bonded to a second alkaloid unit through them and whose C-17 is bonded to no carbon but C-16, found through the rings they close on N-4, C-2 and C-7 of their own tryptamine unit.",
        SECOLOGANIN_SKELETONS,
        "[#7]1~[#6]2~[#6:1](~[#6;!$([#6](~[#6])~[#6]):1])~[#6:1](~[#6:1](~[#6:1]~[#6:1])~[#6:1]~[#7]34)~[#6:1]~[#6:1]3~[#6]2(~[#6]~[#6]4)~c5ccccc15",
        &[(1, Secologanin)],
        "CC1OCC2C3CC4N(CCC45c4ccccc4NC25)C(C=CC2=CN4CCC56c7ccccc7NC5C(CO)C2CC46)C13",
    ),
    template(
        "akuammicine-secologanin-linked",
        "The nine terpenoid carbons of an akuammicine or strychnane unit whose C-17 is bonded to a carbon of another unit, as in longicaudatine.",
        SECOLOGANIN_SKELETONS,
        "[#7]1~[#6]2~[#6:1](~[#6:1])~[#6:1](~[#6:1](~[#6:1]~[#6:1])~[#6:1]~[#7]34)~[#6:1]~[#6:1]3~[#6]2(~[#6]~[#6]4)~c5ccccc15",
        &[(1, Secologanin)],
        "CC=C1CN2CCc3c([nH]c4ccccc34)C2CC1C1=CN2c3ccccc3C34CCN5CC6=CCOC1C(C6CC53)C24",
    ),
    Rule {
        name: "secologanin-unit-of-a-fused-pair",
        description: "The terpenoid part that stays beside its tryptamine unit once a skeleton template has set the unit bonded to it apart, eight to ten carbons that remain of secologanin.",
        example: "CC=C1CN2CCc3c([nH]c4ccccc34)C2CC1C1=CN2c3ccccc3C34CCN5CC6=CCOC1C(C6CC53)C24",
        reference: SECOLOGANIN_SKELETONS,
        kind: RuleKind::Fragment {
            anchors: &[IndoleC2N],
            located_by: &[],
            block: Secologanin,
            minimum_carbons: 8,
            maximum_carbons: 10,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "tryptamine-methylene-bridge",
        description: "A lone carbon held between carbons of tryptamine units, as in the methylene bridge of pleiokomenine A, which the ten carbons of each unit leave unexplained.",
        example: "COC(=O)C1CC23CCCN4CCC5(c6cc(Cc7ccc8c(c7)C79CCN%10CCCC%11(CCC7(C(C(=O)OC)C%11)N8C)C%109)ccc6N(C)C15CC2)C43",
        reference: ONE_CARBON_BRIDGE,
        kind: RuleKind::Fragment {
            anchors: &[IndoleC2N],
            located_by: &[
                "tryptophan",
                "indole-c2n",
                "pseudoindoxyl-tryptophan",
                "pseudoindoxyl-c2n",
            ],
            block: C1,
            minimum_carbons: 1,
            maximum_carbons: 1,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "ergoline-isoprene",
        description: "The isoprene unit of an ergot alkaloid, five carbons bonded to the tryptophan part at two places.",
        example: "CN1CC(C=C2C1Cc1c[nH]c3cccc2c13)C(=O)O",
        reference: TRYPTOPHAN,
        kind: RuleKind::Fragment {
            anchors: &[IndoleC2N],
            located_by: &[],
            block: C5,
            minimum_carbons: 5,
            maximum_carbons: 5,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "second-aromatic-unit",
        description: "The second tyrosine-derived unit of a benzyltetrahydroisoquinoline alkaloid, six to eight carbons, also where its ring is no longer aromatic, as in morphine.",
        example: "CN1CCC23c4c5ccc(O)c4OC2C(O)C=CC3C1C5",
        reference: TYROSINE,
        kind: RuleKind::Fragment {
            anchors: &[C6C2N],
            located_by: &[],
            block: C6C2,
            minimum_carbons: 6,
            maximum_carbons: 8,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Any,
            links: FragmentLinks::Carbon,
        },
    },
    template(
        "styrylpyrone",
        "A styrylpyrone, a cinnamoyl starter extended by two acetate units that close into a pyrone, as in the kavalactones.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!R:1]~[#6;!R:1][#6;R:1]1~[#6:2]~[#6:2](~[#8])~[#6:3]~[#6:3](=[OX1])[#8]1",
        &[(1, C6C3), (2, C2), (3, C2)],
        "COC1=CC(=O)OC(C=Cc2ccccc2)C1",
    ),
    template(
        "flavonoid",
        "A cinnamoyl starter extended by three acetate units that form the second aromatic ring, as in chalcones and flavonoids.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1~[#6:1]~[#6;!$([#6](~[#6])(~[#6])~[#6]):1]~[#6:1]~[c:2]1[c:3]([#8])[c:3][c:4][c:4][c:2]1",
        &[(1, C6C3), (2, C2), (3, C2), (4, C2)],
        "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12",
    ),
    template(
        "stilbene",
        "A stilbene, a cinnamoyl starter extended by three acetate units with loss of one carboxyl carbon, as in resveratrol.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1~[#6;!a:1]~[#6;!a:1]~[c:1]1[c:2][c:2]([#8])[c:3][c:3]([#8])[c:4]1",
        &[(1, C6C3), (2, C2), (3, C2), (4, C2)],
        "Oc1ccc(C=Cc2cc(O)cc(O)c2)cc1",
    ),
    template(
        "ellagic-acid",
        "The two gallic acid units of ellagic acid, joined ring to ring and closed as two lactones.",
        ELLAGIC_ACID,
        "[#6:1]1(~[OX1,OX2H1])~[#8]~[c:2]2[c:2][c:2][c:2][c:2]3[#6:2](~[OX1,OX2H1])~[#8]~[c:1]4[c:1][c:1][c:1][c:1]1[c:1]4[c:2]23",
        &[(1, C6C1), (2, C6C1)],
        "O=c1oc2c(O)c(O)cc3c(=O)oc4c(O)c(O)cc1c4c23",
    ),
    template(
        "coumarin",
        "The benzopyran-2-one of a coumarin, a cinnamic acid closed as a lactone onto an ortho oxygen.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1]2[c:1]([c:1]1)~[#6;R1:1]~[#6;R1:1]~[#6:1](~[OX1,OX2H1])~[#8]~2",
        &[(1, C6C3)],
        "O=c1ccc2ccc(O)cc2o1",
    ),
    template(
        "arylbenzofuran",
        "A 2-arylbenzofuran, a stilbene skeleton closed into a furan ring, as in the moracins.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1]2[c:1]([c:1]1)~[#6:1]~[#6:1](~[#8]~2)-[c:1]1[c:2][c:2]([#8])[c:3][c:3]([#8])[c:4]1",
        &[(1, C6C3), (2, C2), (3, C2), (4, C2)],
        "Oc1cc(O)cc(c1)-c1cc2ccc(O)cc2o1",
    ),
    template(
        "xanthone",
        "A xanthone of mixed origin, a C6C1 unit joined to a ring made of three acetate units, as in the plants. A xanthone whose C6C1 ring would carry the end methyl of a polyketide chain, oxidised or not, or whose acetate ring is fused to a bisfuran is left to the acetate rules, since fungi and lichens build it from acetate alone.",
        XANTHONES,
        "[#6:1]1(~[OX1])~[c:1]2[c;!$(c-[#6;!R;!$([#6](~[#6])~[#6])]),$(c(c[#8])c[#8]):1][c;!$(c-[#6;!R;!$([#6](~[#6])~[#6])]),$(c(c[#8])c[#8]):1][c;!$(c-[#6;!R;!$([#6](~[#6])~[#6])]),$(c(c[#8])c[#8]):1][c;!$(c-[#6;!R;!$([#6](~[#6])~[#6])]),$(c(c[#8])c[#8]):1][c:1]2~[#8]~[c:2]2[c;!$(c[CX4;R2]1~[#6]~[#6]~[#8][CX4;R2]1[#8]):3][c:3]([#8])[c;!$(c[CX4;R2]1~[#6]~[#6]~[#8][CX4;R2]1[#8]):4][c:4]([#8])[c:2]12",
        &[(1, C6C1), (2, C2), (3, C2), (4, C2)],
        "O=c1c2cc(O)ccc2oc2cc(O)cc(O)c12",
    ),
    template(
        "quinate",
        "The cyclohexane carboxylic acid skeleton of quinic and shikimic acid.",
        SHIKIMATE,
        "[#6;$([#6](=O)[#8]):1][C;R1:1]1~[C;R1:1]~[C;R1:1]([#8])~[C;R1:1]([#8])~[C;R1:1]([#8])~[C;R1:1]~1",
        &[(1, C6C1)],
        "OC(=O)C1(O)CC(O)C(O)C(O)C1",
    ),
    template(
        "iridoid",
        "The cyclopenta[c]pyran skeleton of an iridoid, read as two isoprene units.",
        TERPENOID,
        "[C;$(C([#8])[#8]):1]1~[#8]~[C:1]~[C:1]~[C:2]2~[C:2]~[C:2]~[C:2](~[#6:2])~[C:1]~1~2",
        &[(1, C5), (2, C5)],
        "OCC1=CC(O)C2C=COC(O)C12",
    ),
    template(
        "secoiridoid",
        "The skeleton of a secoiridoid, an iridoid with its cyclopentane ring cleaved, as in secologanin.",
        TERPENOID,
        "[C;$(C([#8])[#8]):1]1~[#8]~[C:1]~[C:1](~[#6:1])~[C:1](~[C:1]~[#6:1])~[C:1]~1~[#6:1]~[#6:1]",
        &[(1, Secologanin)],
        "C=CC1C(O)OC=C(C(=O)OC)C1CC=O",
    ),
    template(
        "aryl-migrated-c6c3",
        "A phenylpropyl unit with the aromatic ring on its middle carbon after a 1,2-aryl shift, as in tropic acid.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6:1](~[#6;$([#6]~[#8]):1])~[#6;$([#6]~[#8]):1]",
        &[(1, C6C3)],
        "OCC(C(=O)O)c1ccccc1",
    ),
    template(
        "propionate-diad",
        "Two neighbouring propionate units of a reduced polyketide, each an oxygenated carbon and a methyl-bearing carbon, as in the macrolides.",
        ACETATE,
        "[#6;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])~[C;!$(C(~[#6])(~[#6])(~[#6])~[#6]):1](-[CH3:1])~[#6;!$([#6](~[#6])(~[#6])~[#6]):2](~[#8])~[C;!$(C(~[#6])(~[#6])(~[#6])~[#6]):2]-[CH3:2]",
        &[(1, C2), (2, C2)],
        "CC(C)C(O)C(C)C(=O)O",
    ),
    template(
        "triketide",
        "Three acetate units in a row with oxygen on every second carbon, as in phloroglucinol.",
        ACETATE,
        "[#6;!$([#6](~[#6])(~[#6])~[#6]):1](~[#8])~[#6;!$([#6]~[#8]):1]~[#6;!$([#6](~[#6])(~[#6])~[#6]):2](~[#8])~[#6;!$([#6]~[#8]):2]~[#6;!$([#6](~[#6])(~[#6])~[#6]):3](~[#8])~[#6;!$([#6]~[#8]):3]",
        &[(1, C2), (2, C2), (3, C2)],
        "Oc1cc(O)cc(O)c1",
    ),
    Rule {
        name: "polypropionate-chain",
        description: "A chain of three or more propionate units, each with two chain carbons and a methyl branch.",
        example: "CCC(C)CC(C)CC(C)C(=O)O",
        reference: ACETATE,
        kind: RuleKind::Packing {
            smarts: "[#6;!a;!r3;!r4;!r5;!r6;!r7:1]~[#6;!a;!r3;!r4;!r5;!r6;!r7:1]-[CH3:1]",
            block: C2,
            minimum_linked_units: 3,
            signs: &[],
        },
    },
    Rule {
        name: "isoprene-chain",
        description: "Branched five-carbon isoprene units, kept where two or more are linked on a carbon skeleton that shows a sign of a terpenoid, which a methyl-branched polyketide lacks.",
        example: "CC(C)=CCCC(C)=CCO",
        reference: TERPENOID,
        kind: RuleKind::Packing {
            smarts: "[C,$([c;r5;!$(c1ccccc1)]):1]~[C,$([c;r5;!$(c1ccccc1)]):1](~[C,$([c;r5;!$(c1ccccc1)]):1])~[C,$([c;r5;!$(c1ccccc1)]):1]~[C,$([c;r5;!$(c1ccccc1)]):1]",
            block: C5,
            minimum_linked_units: 2,
            signs: TERPENOID_SIGNS,
        },
    },
    Rule {
        name: "terpenoid-remnant",
        description: "One to four carbons left on a terpenoid skeleton after whole isoprene units are placed, as in the steroids.",
        example: "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C",
        reference: TERPENOID,
        kind: RuleKind::Fragment {
            anchors: &[C5],
            located_by: &[],
            block: C5,
            minimum_carbons: 1,
            maximum_carbons: 4,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "terpenoid-fused-ring",
        description: "Five to ten carbons that form a ring fused onto isoprene units, as in the aromatic ring of ferruginol.",
        example: "CC(C)c1cc2CCC3C(C)(C)CCCC3(C)c2cc1O",
        reference: TERPENOID,
        kind: RuleKind::Fragment {
            anchors: &[C5],
            located_by: &[],
            block: C5,
            minimum_carbons: 5,
            maximum_carbons: 10,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::CarbonInRing,
            links: FragmentLinks::Carbon,
        },
    },
    template(
        "p-cymene",
        "The aromatic monoterpene skeleton of p-cymene, as in thymol.",
        TERPENOID,
        "[C;!$(C(~[#6])~[#6]):1][c:1]1[c:1][c:1][c:2]([C:2](~[#6:2])~[#6:2])[c:2][c:1]1",
        &[(1, C5), (2, C5)],
        "Cc1ccc(C(C)C)c(O)c1",
    ),
    template(
        "dimethylallyl",
        "A dimethylallyl (prenyl) group on an aromatic carbon, an oxygen or a nitrogen.",
        TERPENOID,
        "[CH3:1][C:1](~[CH3,CH2;!R:1])~[C:1]~[C;!$(C=[OX1]);$(C~[c,#8,#7]):1]",
        &[(1, C5)],
        "CC(C)=CCOc1ccccc1",
    ),
    template(
        "benzofuran-of-prenyl-origin",
        "The two furan carbons of a benzofuran or furocoumarin, which remain of a dimethylallyl group.",
        SHIKIMATE,
        "[#6;H1;R1:1]1~[#6;H1;R1:1]~[#8]~c~c~1",
        &[(1, C5)],
        "c1ccc2occc2c1",
    ),
    template(
        "meta-oxygenated-ring",
        "An aromatic ring with oxygen on alternate carbons, made of three acetate units, as in resorcinol.",
        ACETATE,
        "[c:1]1([#8])[c;!$(c[#8]):1][c:2]([#8])[c;!$(c[#8]):2][c:3][c;!$(c[#8]):3]1",
        &[(1, C2), (2, C2), (3, C2)],
        "Oc1cccc(O)c1",
    ),
    template(
        "c6c3",
        "An aromatic ring with a three-carbon side chain, as in cinnamic acid.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!a:1]~[#6;!a:1]~[#6;!a;$([#6]~[#8,#7]),$([CH3]),$([CH2]=[#6]):1]",
        &[(1, C6C3)],
        "OC(=O)C=Cc1ccccc1",
    ),
    template(
        "styryl-chain",
        "A styryl group continued by a carbon chain, a cinnamoyl starter extended by acetate, as in piperine.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!R:1]=[#6;!R:1]-[#6;!R:1]",
        &[(1, C6C3)],
        "C=CC=Cc1ccccc1",
    ),
    template(
        "c6c2",
        "An aromatic ring with a two-carbon side chain, as in tyrosol.",
        SHIKIMATE,
        "[c:1]1[c:1][c:1][c:1][c:1][c:1]1[#6;!a;!$([#6](~[#6])(~[#6])~[#6]):1]~[#6;!a;$([#6]~[#8,#7]),$([CH3]),$([CH2]=[#6]):1]",
        &[(1, C6C2)],
        "OCCc1ccc(O)cc1",
    ),
    template(
        "c6c1",
        "An aromatic ring with one carbon that bears oxygen or nitrogen, as in gallic acid. The ring may carry a C-glycosidic sugar, as in salmochelin S4 and bergenin.",
        SHIKIMATE,
        "[c;!$(c(:c)(:c)-[C;!$([CX4;R](-[O;R;$(O([CX4])[CX4])])-[CX4;R](-[OX2])-[CX4;R]-[OX2])]);!$(c(:c)(:c):c):1]1[c;!$(c(:c)(:c)-[C;!$([CX4;R](-[O;R;$(O([CX4])[CX4])])-[CX4;R](-[OX2])-[CX4;R]-[OX2])]);!$(c(:c)(:c):c):1][c;!$(c(:c)(:c)-[C;!$([CX4;R](-[O;R;$(O([CX4])[CX4])])-[CX4;R](-[OX2])-[CX4;R]-[OX2])]);!$(c(:c)(:c):c):1][c;!$(c(:c)(:c)-[C;!$([CX4;R](-[O;R;$(O([CX4])[CX4])])-[CX4;R](-[OX2])-[CX4;R]-[OX2])]);!$(c(:c)(:c):c):1][c;!$(c(:c)(:c)-[C;!$([CX4;R](-[O;R;$(O([CX4])[CX4])])-[CX4;R](-[OX2])-[CX4;R]-[OX2])]);!$(c(:c)(:c):c):1][c:1]1[#6;!a;$([#6]~[#8,#7]):1]",
        &[(1, C6C1)],
        "OC(=O)c1cc(O)c(O)c(O)c1",
    ),
    template(
        "aromatic-c-methyl",
        "A methyl on a benzene ring carbon whose two ring neighbours both carry oxygen, added by S-adenosylmethionine, as in 3-methylorsellinic acid. Anthraquinones are left out, where this methyl belongs to an isoprene unit, and so are ring systems with an acylated nitrogen, where the ansamycins take it from propionate.",
        AROMATIC_C_METHYL,
        "[CH3:1][c;$(c1ccccc1);!$([#6]1~[#6]~[#6]~[#6]2~[#6](~[#8])~[#6]3~[#6]~[#6]~[#6]~[#6]~[#6]~3~[#6](~[#8])~[#6]~2~[#6]~1);!$([#6]@[#6]@[#6]@[#6;!X4][#7][CX3]=[OX1]);!$([#6]@[#6]@[#6]@[#6]@[#6;!X4][#7][CX3]=[OX1]);!$([#6]@[#6]@[#6]@[#6]@[#6]@[#6;!X4][#7][CX3]=[OX1])](c[#8])c[#8]",
        &[(1, C1)],
        "Cc1cc(O)c(C)c(O)c1C(=O)O",
    ),
    template(
        "cyclopropane-fatty-acid-methylene",
        "The ring methylene of a cyclopropane or cyclopropene fatty acid, added across a double bond of the chain by S-adenosylmethionine, as in dihydrosterculic and sterculic acids.",
        CYCLOPROPANE_FATTY_ACIDS,
        "[CH2;r3:1]1[CX4H1,CX3H0;r3]([CH2][CH2])-,=[CX4H1,CX3H0;r3]1[CH2][CH2]",
        &[(1, C1)],
        "CCCCCCCCC1CC1CCCCCCCC(=O)O",
    ),
    Rule {
        name: "diarylheptanoid-carbon",
        description: "The single carbon that joins two phenylpropyl units, supplied by malonate, as in curcumin.",
        example: "COc1cc(C=CC(=O)CC(=O)C=Cc2ccc(O)c(OC)c2)ccc1O",
        reference: SHIKIMATE,
        kind: RuleKind::Fragment {
            anchors: &[C6C3],
            located_by: &[],
            block: C2,
            minimum_carbons: 1,
            maximum_carbons: 1,
            minimum_bonds: 2,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "acetate-chain",
        description: "Any two bonded carbons that no earlier rule took, read as one acetate unit. This is the fallback for fatty acids and polyketides.",
        example: "CCCC(=O)O",
        reference: ACETATE,
        kind: RuleKind::Packing {
            smarts: "[#6:1]~[#6:1]",
            block: C2,
            minimum_linked_units: 1,
            signs: &[],
        },
    },
    Rule {
        name: "acetate-remnant",
        description: "One or two carbons left on a chain of acetate units, as where a polyketide lost a carboxyl carbon.",
        example: "CN1CCCC1CC(C)=O",
        reference: ACETATE,
        kind: RuleKind::Fragment {
            anchors: &[C2],
            located_by: &[],
            block: C2,
            minimum_carbons: 1,
            maximum_carbons: 2,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "polyketide-fold",
        description: "The acetate carbons of one carbon skeleton read as a single folded poly-beta-keto chain, as in alternariol. Along the chain each acetate unit is two neighbouring carbons, a carbon bearing oxygen is the carbonyl carbon of its unit, and a carbon left alone at the carboxyl end remains of a carboxyl the polyketide lost.",
        example: "CC1=CC(=CC2=C1C3=C(C(=CC(=C3)O)O)C(=O)O2)O",
        reference: POLYKETIDE_FOLD,
        kind: RuleKind::Fold {
            reads: &[
                "triketide",
                "meta-oxygenated-ring",
                "acetate-chain",
                "acetate-remnant",
            ],
        },
    },
    Rule {
        name: "late-terpenoid-remnant",
        description: "One or two carbons still unassigned beside terpenoid units once the acetate rules have run.",
        example: "CC1CCC2C(C(=O)OC3C24C1CCC(O3)(OO4)C)C",
        reference: TERPENOID,
        kind: RuleKind::Fragment {
            anchors: &[C5, Secologanin],
            located_by: &[],
            block: C5,
            minimum_carbons: 1,
            maximum_carbons: 2,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    Rule {
        name: "amino-acid-remnant",
        description: "One or two carbons still unassigned on a unit of amino acid origin, as in the hydroxymethyl carbon of lupinine.",
        example: "OCC1CCCN2CCCCC12",
        reference: PEPTIDES,
        kind: RuleKind::Fragment {
            anchors: &[AminoAcid, C4N, C5N, NicotinicAcid, Histidine],
            located_by: &[],
            block: AminoAcid,
            minimum_carbons: 1,
            maximum_carbons: 2,
            minimum_bonds: 1,
            anchor_bonds: AnchorBonds::Carbon,
            links: FragmentLinks::Carbon,
        },
    },
    template(
        "heteroatom-methylene",
        "A methylene carbon still unassigned between two heteroatoms and bonded to no carbon, as in an aminal or an acetal of formaldehyde, which no building block of several carbons can supply.",
        ONE_CARBON_BRIDGE,
        "[CH2X4:1]([#7,#8,#16])[#7,#8,#16]",
        &[(1, C1)],
        "OC(=O)C1CSCN1",
    ),
];

#[cfg(test)]
mod tests {
    use super::{RULES, RuleKind};

    #[test]
    fn a_rule_names_only_rules_placed_before_it() {
        for (position, rule) in RULES.iter().enumerate() {
            let names = match rule.kind {
                RuleKind::Fragment { located_by, .. } => located_by,
                RuleKind::Fold { reads } => reads,
                RuleKind::Template { .. } | RuleKind::Packing { .. } => continue,
            };
            for name in names {
                assert!(
                    RULES[..position]
                        .iter()
                        .any(|earlier| earlier.name == *name),
                    "rule `{}` names `{name}`, which no earlier rule carries",
                    rule.name
                );
            }
        }
    }

    #[test]
    fn rule_names_are_unique() {
        let mut names: Vec<&str> = RULES.iter().map(|rule| rule.name).collect();
        names.sort_unstable();
        let count = names.len();
        names.dedup();
        assert_eq!(names.len(), count);
    }
}
