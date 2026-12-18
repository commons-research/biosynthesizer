//! The ordered table that reads the class of a structure from its units and a few marker patterns.

use core::str::FromStr;

use smarts_rs::{CompiledQuery, PreparedTarget, QueryMol};

use crate::{
    BuildingBlock::{
        self, Anthranilate, C4N, C5, C5N, C6C1, C6C2, C6C2N, C6C3, Histidine, IndoleC2N,
        NicotinicAcid, Purine, Secologanin, Sugar,
    },
    Class, Pathway, Unit,
};

/// A substructure the class table asks for or excludes, or a packing rule of the unit table takes as a sign.
#[derive(Clone, Copy)]
pub(crate) struct Substructure {
    /// What a chemist calls it, written without an article so that it fits after "the marker".
    pub(crate) name: &'static str,
    pub(crate) smarts: &'static str,
}

pub(crate) const fn substructure(name: &'static str, smarts: &'static str) -> Substructure {
    Substructure { name, smarts }
}

/// One requirement a structure meets or fails.
#[derive(Clone, Copy)]
pub(crate) enum Condition {
    /// At least this many units of the block were located.
    Units(BuildingBlock, usize),
    /// No unit of the block was located.
    NoUnit(BuildingBlock),
    /// A unit was located by the named rule of the unit table.
    Rule(&'static str),
    /// The substructure is found in the structure.
    Marker(Substructure),
    /// The substructure is not found in the structure.
    NoMarker(Substructure),
    /// The pathway supplies a number of carbons within the inclusive bounds.
    Carbons(Pathway, usize, usize),
    /// The pathway supplies more skeleton carbons than any other.
    Leading(Pathway),
    /// The terpenoid skeleton holds a number of carbons within the inclusive bounds.
    ///
    /// The whole core counts when terpenoid units make up at least three quarters of it, so that
    /// a few carbons the unit rules assigned elsewhere do not shift a terpene to a smaller size.
    TerpenoidSize(usize, usize),
}

impl Condition {
    /// States the requirement as a sentence, with the rule or the pattern it rests on.
    fn requirement(self) -> Requirement {
        let plain = |text: String| Requirement {
            text,
            rule: None,
            smarts: None,
        };
        match self {
            Self::Units(block, 1) => plain(format!("At least one {block} unit is found.")),
            Self::Units(block, minimum) => {
                plain(format!("At least {minimum} {block} units are found."))
            }
            Self::NoUnit(block) => plain(format!("No {block} unit is found.")),
            Self::Rule(name) => Requirement {
                text: format!("A unit is located by the rule {name}."),
                rule: Some(name),
                smarts: None,
            },
            Self::Marker(marker) => Requirement {
                text: format!("The structure has the marker {}.", marker.name),
                rule: None,
                smarts: Some(marker.smarts),
            },
            Self::NoMarker(marker) => Requirement {
                text: format!("The structure lacks the marker {}.", marker.name),
                rule: None,
                smarts: Some(marker.smarts),
            },
            Self::Carbons(pathway, minimum, usize::MAX) => plain(format!(
                "The {pathway} pathway supplies at least {minimum} carbons of the skeleton."
            )),
            Self::Carbons(pathway, minimum, maximum) => plain(format!(
                "The {pathway} pathway supplies {minimum} to {maximum} carbons of the skeleton."
            )),
            Self::Leading(pathway) => plain(format!(
                "The {pathway} pathway supplies more carbons of the skeleton than any other."
            )),
            Self::TerpenoidSize(minimum, maximum) => plain(format!(
                "The terpenoid skeleton holds {minimum} to {maximum} carbons."
            )),
        }
    }
}

/// One requirement of a row of the class table.
pub struct Requirement {
    text: String,
    rule: Option<&'static str>,
    smarts: Option<&'static str>,
}

impl Requirement {
    /// The requirement as a sentence.
    #[must_use]
    pub fn text(&self) -> &str {
        &self.text
    }

    /// Name of the unit rule the requirement asks for, when it asks for one.
    #[must_use]
    pub const fn rule(&self) -> Option<&'static str> {
        self.rule
    }

    /// SMARTS pattern of the marker the requirement asks for or excludes, when it names one.
    #[must_use]
    pub const fn smarts(&self) -> Option<&'static str> {
        self.smarts
    }
}

/// One row of the class table, a class and the requirements that assign it.
pub struct ClassRule {
    pub(crate) class: Class,
    pub(crate) conditions: &'static [Condition],
}

impl ClassRule {
    /// Class a structure is filed under when it meets every requirement of the row.
    #[must_use]
    pub const fn class(&self) -> Class {
        self.class
    }

    /// The requirements of the row, which a structure must all meet.
    #[must_use]
    pub fn requirements(&self) -> Vec<Requirement> {
        self.conditions
            .iter()
            .copied()
            .map(Condition::requirement)
            .collect()
    }
}

/// The rows of the class table in the order they are tried.
///
/// The first row whose requirements a structure all meets names its class. The skeleton a
/// requirement speaks of is the largest set of carbons joined by carbon to carbon bonds once
/// sugar units and one-carbon units on a heteroatom are set aside.
#[must_use]
pub const fn class_rules() -> &'static [ClassRule] {
    CLASS_RULES
}

const fn rule(class: Class, conditions: &'static [Condition]) -> ClassRule {
    ClassRule { class, conditions }
}

use Condition::{Carbons, Leading, Marker, NoMarker, NoUnit, Rule, TerpenoidSize, Units};
use Pathway::{Acetate, Carbohydrate, Shikimate, Terpenoid};

const BETA_LACTAM: Substructure =
    substructure("beta-lactam ring", "[#7;R]1~[#6;R](=[OX1])~[#6;R]~[#6;R]~1");
const GLUCOSINOLATE: Substructure = substructure(
    "glucosinolate group",
    "[#6][#6](=[#7][#8][#16](~[#8])(~[#8])~[#8])[#16][#6]",
);
const DESULFOGLUCOSINOLATE: Substructure = substructure(
    "desulfoglucosinolate group",
    "[#6][#6](=[#7][OX2H,OX1-])[#16][CX4;R][OX2;R]",
);
const CYANOHYDRIN_GLYCOSIDE: Substructure =
    substructure("cyanohydrin glycoside", "[#7]#[#6][CX4][OX2][CX4;R][OX2;R]");
const CYSTEINE_SULFOXIDE: Substructure = substructure(
    "cysteine sulfoxide",
    "[#6][#16X3](~[OX1])[CH2][CX4]([#7])[CX3](=[OX1])[#8]",
);
const THIOSULFINATE: Substructure = substructure("thiosulfinate", "[#6][#16X3](~[OX1])[#16X2][#6]");
const ALLYL_SULFIDE: Substructure = substructure(
    "allyl sulfide",
    "[CH2]=[CH][CH2][#16][#16,$([CH2][CH]=[CH2])]",
);
const RING: Substructure = substructure("ring", "[R]");
const AROMATIC: Substructure = substructure("aromatic atom", "a");
const DIAMINE: Substructure = substructure(
    "diamine with a chain of four or five carbons",
    "[NX3;!$(N~[#6]=[#8])][CH2][CH2][CH2][CH2,$([CH2][CH2])][NX3;!$(N~[#6]=[#8])]",
);
const BASIC_NITROGEN: Substructure = substructure(
    "basic nitrogen",
    "[#7;!$([#7]~[#6]=[#8]);!$([#7]~[#16]);!$([#7]~[#8]);!$([#7]#[#6]);!$([#7]=[#7]);!$([#7]~[#7])]",
);
const NITROGEN: Substructure = substructure("nitrogen", "[#7]");
const RING_NITROGEN: Substructure = substructure("ring nitrogen", "[#7;R;!$([#7]~[#8])]");
const AROMATIC_LACTAM_NITROGEN: Substructure =
    substructure("pyridone nitrogen", "[n;$(n~c=[OX1])]");
pub(crate) const STEROID_NUCLEUS: Substructure = substructure(
    "steroid nucleus",
    "[#6]1~[#6]~[#6]~[#6]2~[#6](~[#6]~1)~[#6]~[#6]~[#6]1~[#6]~2~[#6]~[#6]~[#6]2~[#6]~[#6]~[#6]~[#6]~1~2",
);
const C_NOR_D_HOMO_STEROID: Substructure = substructure(
    "C-nor-D-homo steroid nucleus",
    "[#6]1~[#6]~[#6]~[#6]2~[#6](~[#6]~1)~[#6]~[#6]~[#6]1~[#6]~2~[#6]~[#6]2~[#6]~1~[#6]~[#6]~[#6]~[#6]~2",
);
const SECOSTEROID: Substructure = substructure(
    "secosteroid triene",
    "[#6]=[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]~1=[#6][#6]=[#6]1~[#6]~[#6]~[#6]~[#6]2~[#6]~1~[#6]~[#6]~[#6]~2",
);
const RING_GEM_DIMETHYL: Substructure = substructure(
    "geminal dimethyl group on a ring",
    "[CH3][CX4;R]([CH3])([#6;R])[#6;R]",
);
const BETA_CARBOLINE: Substructure =
    substructure("beta-carboline", "[#6]1~[#6]~[#7]~[#6]~c2[n]c3ccccc3c12");
const ERGOLINE_TRICYCLE: Substructure =
    substructure("ergoline tricycle", "c1ccc2[#6]~[#6]~[#6]~c3c[nX3]c1c23");
const PYRROLOINDOLE: Substructure = substructure(
    "pyrroloindole",
    "c1ccc2c(c1)[CX4]1[#6][#6][#7,#8][CX4]1[#7]2",
);
const QUINAZOLINE: Substructure = substructure("quinazoline", "c1ccc2c(c1)~[#6]~[#7]~[#6]~[#7]~2");
const INDOLIZIDINE: Substructure =
    substructure("indolizidine", "[C]1~[C]~[C]~[N]2~[C]~[C]~[C]~[C]~[C]~1~2");
const EPHEDRINE: Substructure = substructure(
    "ephedrine skeleton",
    "c1ccccc1[#6;!R](~[#8])[CX4;!R]([CH3])[NX3]",
);
const CAPSAICINOID: Substructure = substructure(
    "capsaicinoid amide",
    "c[CH2][NX3;H1][CX3](=[OX1])[CH2][CH2]",
);
const PEPTIDE_BOND: Substructure = substructure(
    "peptide bond between two amino acid residues",
    "[#7][CX4][CX3](=[OX1])[#7][CX4][CX3]=[OX1]",
);
const AMINO_SUGAR: Substructure = substructure("amino sugar", "[CX4;R]([NX3,NX4+])[CX4;R][#8]");
const ISOFLAVONOID: Substructure = substructure(
    "isoflavonoid skeleton",
    "a~[#6;R;!$(c1ccccc1)]1~[#6;R]~[#8;R]~c2ccccc2~[#6;R]~1",
);
const LIGNAN: Substructure = substructure(
    "lignan linkage between two side chains",
    "c~[#6;!a]~[#6;!a](~[#6;!a])~[#6;!a](~[#6;!a])~[#6;!a]~c",
);
const BENZODIOXANE_LIGNAN: Substructure = substructure(
    "benzodioxane of a flavonolignan",
    "[#6;R]1(c)[#6;R]([CH2][#8])[#8]c2ccccc2[#8]1",
);
const BENZOFURAN_LIGNAN: Substructure = substructure(
    "dihydrobenzofuran of a flavonolignan",
    "[#6;R]1(c)[#6;R]([CH2][#8])c2ccccc2[#8]1",
);
const ALLYLBENZENE: Substructure = substructure("allylbenzene", "c[CH2][CH]=[CH2]");
const PROPENYLBENZENE: Substructure = substructure("propenylbenzene", "c[CH]=[CH][CH3]");
const CINNAMALDEHYDE: Substructure = substructure("cinnamaldehyde", "c[CH]=[CH][CH1]=[OX1]");
const CHROMANOL: Substructure = substructure(
    "chromanol of the tocopherols",
    "[#8]c1cc2[CH2][CH2][CX4]([CH3])([CH2])[OX2]c2cc1",
);
const PRENYL_QUINONE: Substructure = substructure(
    "prenylated quinone",
    "[#6]1(=[OX1])[#6]~[#6][#6](=[OX1])[#6]([CH2][CH]=[#6]([CH3])[CH2,CH3])~[#6]1",
);
const MACROCYCLE: Substructure = substructure(
    "lactone or lactam in a ring of twelve atoms or more",
    "[#6;R](=[OX1])[#8,#7;R;!r3;!r4;!r5;!r6;!r7;!r8;!r9;!r10;!r11]",
);
const POLYETHER: Substructure = substructure(
    "two neighbouring ring carbons with ring oxygen",
    "[CX4;R]([OX2;R])[CX4;R][OX2;R]",
);
const SPIROKETAL: Substructure =
    substructure("spiroketal", "[CX4;R]([OX2;R])([OX2;R])([#6;R])[#6;R]");
const PROSTANOID: Substructure = substructure(
    "prostanoid skeleton",
    "[#6;R]1(~[#6]~[#6]~[#6])~[#6;R](~[#6;!R]~[#6;!R]~[#6;!R](~[#8])~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R])~[#6;R]~[#6;R]~[#6;R]~1",
);
const THROMBOXANE: Substructure = substructure(
    "thromboxane skeleton",
    "[#6;R]1(~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R]~[#6;!R])~[#6;R](~[#6;!R]~[#6;!R]~[#6;!R](~[#8])~[#6;!R]~[#6;!R])~[#8;R]~[#6;R]~[#6;R]~[#6;R]~1",
);
const LEUKOTRIENE: Substructure = substructure(
    "leukotriene chain",
    "[#8][#6](=[OX1])[CH2][CH2][CH2][CX4]([#8])[#6;$([#6]=[#6][#6]=[#6][#6]=[#6]),$([CX4]([#8,#16])[#6]=[#6][#6]=[#6][#6]=[#6])]",
);
const UNBRANCHED_CHAIN: Substructure = substructure(
    "unbranched chain of six carbons",
    "[CH2,CH,CH3;!R]~[CH2,CH;!R]~[CH2,CH;!R]~[CH2,CH;!R]~[CH2,CH;!R]~[CH2,CH;!R]",
);
const CHRYSANTHEMATE: Substructure = substructure(
    "chrysanthemic acid skeleton",
    "[#6]1([CH3])([CH3])[#6]([#6]=[#6]([CH3])[#6])[#6]1[#6](=[OX1])[#8]",
);
const MUSTARD_OIL: Substructure = substructure(
    "isothiocyanate on a saturated carbon that carries hydrogen",
    "[CX4;!H0][NX2]=[CX2]=[SX1]",
);
const NITROGEN_OUTSIDE_ISOTHIOCYANATE: Substructure = substructure(
    "aliphatic nitrogen outside an isothiocyanate",
    "[N;!$(N=C=S)]",
);
const AMARYLLIDACEAE: Substructure = substructure(
    "Amaryllidaceae alkaloid skeleton",
    "c[CH2][NX3][CH2][CH2][#6;R;!a]1~[#6;!a]~[#6;!a]~[#6;!a]~[#6;!a]~[#6;!a]~1",
);
const NORBELLADINE: Substructure = substructure(
    "norbelladine skeleton",
    "c[CH2][NX3;!R][CH2][CH2]c1ccc([OX2])cc1",
);
const TROPOLONE: Substructure = substructure(
    "tropolone ring",
    "[#6;r7]1(=[OX1])~[#6;r7](~[#8,#16,#7])~[#6;r7]~[#6;r7]~[#6;r7]~[#6;r7]~[#6;r7]~1",
);
const IRIDANE: Substructure = substructure(
    "iridane skeleton",
    "[CH3,CH2][#6;r5]1~[#6;r5]~[#6;r5]~[#6;r5]([#6]([#6])~[#6]~[#8])~[#6;r5]~1[#6]~[#8]",
);
const POLYENE_HEAD_TO_TAIL: Substructure = substructure(
    "carotenoid polyene joined head to tail",
    "[CH3][CX3;!R](~[CX3;!R]~[CX3;!R]~[CX3;!R]~[CX3;!R]([CH3])~[CX3;!R])~[CX3]",
);
const POLYENE_TAIL_TO_TAIL: Substructure = substructure(
    "carotenoid polyene joined tail to tail",
    "[CH3][CX3;!R](~[CX3;!R]~[CX3;!R]~[CX3;!R]~[CX3;!R]~[CX3;!R]([CH3])~[CX3])~[CX3]",
);
const FREE_AMINO_ACID: Substructure = substructure(
    "free amino acid group",
    "[NX3;H2,H1;!$(N[#6]=[#8])][CX4][CX3](=[OX1])[OX2H,OX1-]",
);

/// The class table. The first rule whose conditions all hold names the class.
pub(crate) const CLASS_RULES: &[ClassRule] = &[
    rule(Class::BetaLactams, &[Marker(BETA_LACTAM)]),
    rule(Class::Glucosinolates, &[Marker(GLUCOSINOLATE)]),
    rule(Class::Glucosinolates, &[Marker(DESULFOGLUCOSINOLATE)]),
    // A mustard oil keeps the side chain of the amino acid its glucosinolate came from.
    rule(
        Class::MustardOils,
        &[
            Marker(MUSTARD_OIL),
            NoMarker(NITROGEN_OUTSIDE_ISOTHIOCYANATE),
            Carbons(Terpenoid, 0, 5),
        ],
    ),
    rule(
        Class::CyanogenicGlycosides,
        &[Marker(CYANOHYDRIN_GLYCOSIDE)],
    ),
    rule(Class::CysteineSulfoxides, &[Marker(CYSTEINE_SULFOXIDE)]),
    rule(Class::CysteineSulfoxides, &[Marker(THIOSULFINATE)]),
    rule(Class::CysteineSulfoxides, &[Marker(ALLYL_SULFIDE)]),
    rule(Class::Eicosanoids, &[Marker(LEUKOTRIENE)]),
    rule(Class::Eicosanoids, &[Leading(Acetate), Marker(PROSTANOID)]),
    rule(Class::Eicosanoids, &[Leading(Acetate), Marker(THROMBOXANE)]),
    rule(
        Class::ErgotAlkaloids,
        &[
            Units(IndoleC2N, 1),
            Rule("ergoline-isoprene"),
            Marker(ERGOLINE_TRICYCLE),
        ],
    ),
    rule(
        Class::PolyketideAminoAcidHybrids,
        &[Rule("hybrid-polyketide-chain")],
    ),
    rule(Class::PeptideChains, &[Marker(PEPTIDE_BOND)]),
    rule(Class::PurineAlkaloids, &[Units(Purine, 1), NoUnit(Sugar)]),
    rule(
        Class::AromaticAminoAcids,
        &[Rule("tryptophan"), Marker(FREE_AMINO_ACID), NoUnit(C5)],
    ),
    rule(Class::QuinolineAlkaloids, &[Rule("cinchona-quinoline")]),
    rule(Class::QuinolineAlkaloids, &[Rule("camptothecin-quinoline")]),
    rule(
        Class::TerpenoidIndoleAlkaloids,
        &[Units(IndoleC2N, 1), Units(Secologanin, 1)],
    ),
    rule(
        Class::PyrroloindoleAlkaloids,
        &[Units(IndoleC2N, 1), Marker(PYRROLOINDOLE)],
    ),
    rule(
        Class::SimpleBetaCarbolineAlkaloids,
        &[Units(IndoleC2N, 1), Marker(BETA_CARBOLINE)],
    ),
    rule(Class::SimpleIndoleAlkaloids, &[Units(IndoleC2N, 1)]),
    rule(Class::AmaryllidaceaeAlkaloids, &[Marker(AMARYLLIDACEAE)]),
    rule(Class::AmaryllidaceaeAlkaloids, &[Marker(NORBELLADINE)]),
    rule(Class::PhenylalanineDerivedAlkaloids, &[Marker(EPHEDRINE)]),
    rule(
        Class::PhenylalanineDerivedAlkaloids,
        &[Marker(CAPSAICINOID)],
    ),
    rule(
        Class::PhenethylisoquinolineAlkaloids,
        &[Units(C6C3, 1), Marker(TROPOLONE), Marker(NITROGEN)],
    ),
    rule(
        Class::TerpenoidTetrahydroisoquinolineAlkaloids,
        &[Units(C6C2N, 1), Units(Secologanin, 1)],
    ),
    rule(
        Class::PhenethylisoquinolineAlkaloids,
        &[Units(C6C2N, 1), Units(C6C3, 1)],
    ),
    rule(
        Class::BenzyltetrahydroisoquinolineAlkaloids,
        &[Units(C6C2N, 1), Units(C6C2, 1)],
    ),
    rule(
        Class::BenzyltetrahydroisoquinolineAlkaloids,
        &[Units(C6C2N, 2)],
    ),
    rule(Class::PhenylethylamineAlkaloids, &[Units(C6C2N, 1)]),
    rule(
        Class::SteroidalAlkaloids,
        &[Marker(STEROID_NUCLEUS), Marker(BASIC_NITROGEN)],
    ),
    rule(
        Class::SteroidalAlkaloids,
        &[
            Marker(C_NOR_D_HOMO_STEROID),
            Marker(BASIC_NITROGEN),
            Leading(Terpenoid),
        ],
    ),
    rule(
        Class::QuinazolineAlkaloids,
        &[Units(Anthranilate, 1), Marker(QUINAZOLINE)],
    ),
    rule(Class::PyridineAlkaloids, &[Units(NicotinicAcid, 1)]),
    rule(Class::AcetateDerivedAlkaloids, &[Rule("propylpiperidine")]),
    rule(
        Class::AcetateDerivedAlkaloids,
        &[Rule("polyketide-piperidine")],
    ),
    rule(Class::PyrrolizidineAlkaloids, &[Rule("pyrrolizidine")]),
    rule(Class::PyrrolidineAndTropaneAlkaloids, &[Units(C4N, 1)]),
    rule(Class::LycopodiumAlkaloids, &[Rule("lycodane")]),
    rule(Class::LycopodiumAlkaloids, &[Rule("lycopodane")]),
    rule(Class::LycopodiumAlkaloids, &[Rule("lycoflexane")]),
    rule(Class::LycopodiumAlkaloids, &[Rule("fawcettimane")]),
    rule(Class::LycopodiumAlkaloids, &[Rule("phlegmarane")]),
    rule(
        Class::LycopodiumAlkaloids,
        &[Rule("pelletierine-decahydroquinoline")],
    ),
    rule(
        Class::LycopodiumAlkaloids,
        &[Rule("seco-serratinine-skeleton")],
    ),
    rule(Class::LycopodiumAlkaloids, &[Rule("cernuane")]),
    rule(
        Class::LycopodiumAlkaloids,
        &[Rule("pelletierine-quinolizidine")],
    ),
    rule(Class::QuinolizidineAlkaloids, &[Rule("quinolizidine")]),
    rule(
        Class::QuinolizidineAlkaloids,
        &[Rule("pyridone-quinolizidine")],
    ),
    rule(
        Class::IndolizidineAlkaloids,
        &[Marker(INDOLIZIDINE), NoMarker(AROMATIC)],
    ),
    rule(Class::PiperidineAlkaloids, &[Units(C5N, 1)]),
    rule(Class::ImidazoleAlkaloids, &[Units(Histidine, 1)]),
    rule(
        Class::QuinolineAndAcridineAlkaloids,
        &[Units(Anthranilate, 1), Marker(RING_NITROGEN)],
    ),
    rule(Class::BenzoicAcids, &[Units(Anthranilate, 1)]),
    rule(Class::Polyamines, &[Marker(DIAMINE), NoMarker(RING)]),
    rule(
        Class::Macrolides,
        &[Marker(MACROCYCLE), Carbons(Acetate, 8, usize::MAX)],
    ),
    rule(
        Class::TerpenoidAlkaloids,
        &[Leading(Terpenoid), Marker(BASIC_NITROGEN)],
    ),
    rule(
        Class::Alkaloids,
        &[
            Leading(Acetate),
            Marker(RING_NITROGEN),
            Marker(BASIC_NITROGEN),
        ],
    ),
    // The nitrogen of a pyridone is not basic, but the hydroxypyridine it is a tautomer of is.
    rule(
        Class::Alkaloids,
        &[Leading(Acetate), Marker(AROMATIC_LACTAM_NITROGEN)],
    ),
    rule(
        Class::AromaticAminoAcids,
        &[Rule("phenylalanine"), Marker(FREE_AMINO_ACID)],
    ),
    rule(Class::Peptides, &[Leading(Pathway::AminoAcid)]),
    rule(
        Class::Aminoglycosides,
        &[Leading(Carbohydrate), Marker(AMINO_SUGAR)],
    ),
    rule(
        Class::Polysaccharides,
        &[Leading(Carbohydrate), Units(Sugar, 7)],
    ),
    rule(
        Class::Oligosaccharides,
        &[Leading(Carbohydrate), Units(Sugar, 2)],
    ),
    rule(Class::Monosaccharides, &[Leading(Carbohydrate)]),
    rule(
        Class::TerpenoidQuinones,
        &[Marker(PRENYL_QUINONE), Carbons(Terpenoid, 10, usize::MAX)],
    ),
    rule(
        Class::TerpenoidQuinones,
        &[Marker(CHROMANOL), Carbons(Terpenoid, 10, usize::MAX)],
    ),
    rule(
        Class::Flavonolignans,
        &[Rule("flavonoid"), Marker(BENZODIOXANE_LIGNAN)],
    ),
    rule(
        Class::Flavonolignans,
        &[Rule("flavonoid"), Marker(BENZOFURAN_LIGNAN)],
    ),
    rule(
        Class::Isoflavonoids,
        &[Leading(Shikimate), Marker(ISOFLAVONOID)],
    ),
    rule(Class::FlavonoidsAndStilbenes, &[Rule("flavonoid")]),
    rule(Class::FlavonoidsAndStilbenes, &[Rule("stilbene")]),
    rule(Class::FlavonoidsAndStilbenes, &[Rule("arylbenzofuran")]),
    rule(Class::Xanthones, &[Rule("xanthone")]),
    rule(Class::Coumarins, &[Rule("coumarin")]),
    rule(
        Class::StyrylpyronesAndDiarylheptanoids,
        &[Rule("styrylpyrone")],
    ),
    rule(
        Class::StyrylpyronesAndDiarylheptanoids,
        &[Rule("diarylheptanoid-carbon")],
    ),
    rule(Class::Lignans, &[Units(C6C3, 2), Marker(LIGNAN)]),
    rule(
        Class::Lignans,
        &[
            Units(C6C3, 2),
            Leading(Shikimate),
            Carbons(Shikimate, 16, usize::MAX),
        ],
    ),
    rule(Class::IrregularMonoterpenes, &[Marker(CHRYSANTHEMATE)]),
    rule(Class::Steroids, &[Marker(SECOSTEROID), Leading(Terpenoid)]),
    rule(
        Class::Steroids,
        &[
            Marker(STEROID_NUCLEUS),
            NoMarker(RING_GEM_DIMETHYL),
            Leading(Terpenoid),
        ],
    ),
    rule(
        Class::Iridoids,
        &[Rule("iridoid"), Leading(Terpenoid), TerpenoidSize(1, 10)],
    ),
    rule(
        Class::Iridoids,
        &[
            Rule("secoiridoid"),
            Leading(Terpenoid),
            TerpenoidSize(1, 10),
        ],
    ),
    rule(
        Class::Iridoids,
        &[Marker(IRIDANE), Leading(Terpenoid), TerpenoidSize(1, 10)],
    ),
    rule(
        Class::Tetraterpenes,
        &[Leading(Terpenoid), Marker(POLYENE_HEAD_TO_TAIL)],
    ),
    rule(
        Class::Tetraterpenes,
        &[Leading(Terpenoid), Marker(POLYENE_TAIL_TO_TAIL)],
    ),
    rule(
        Class::Hemiterpenes,
        &[Leading(Terpenoid), TerpenoidSize(1, 5)],
    ),
    rule(
        Class::Monoterpenes,
        &[Leading(Terpenoid), TerpenoidSize(6, 10)],
    ),
    rule(
        Class::Sesquiterpenes,
        &[Leading(Terpenoid), TerpenoidSize(11, 15)],
    ),
    rule(
        Class::Diterpenes,
        &[Leading(Terpenoid), TerpenoidSize(16, 20)],
    ),
    rule(
        Class::Sesterterpenes,
        &[Leading(Terpenoid), TerpenoidSize(21, 25)],
    ),
    rule(
        Class::Triterpenes,
        &[Leading(Terpenoid), TerpenoidSize(26, 34)],
    ),
    rule(
        Class::Tetraterpenes,
        &[Leading(Terpenoid), TerpenoidSize(35, 40)],
    ),
    rule(Class::HigherTerpenoids, &[Leading(Terpenoid)]),
    rule(
        Class::Phenylpropenes,
        &[Leading(Shikimate), Units(C6C3, 1), Marker(ALLYLBENZENE)],
    ),
    rule(
        Class::Phenylpropenes,
        &[Leading(Shikimate), Units(C6C3, 1), Marker(PROPENYLBENZENE)],
    ),
    rule(
        Class::Phenylpropenes,
        &[Leading(Shikimate), Units(C6C3, 1), Marker(CINNAMALDEHYDE)],
    ),
    rule(Class::CinnamicAcids, &[Leading(Shikimate), Units(C6C3, 1)]),
    rule(Class::BenzoicAcids, &[Leading(Shikimate), Units(C6C1, 1)]),
    rule(Class::Shikimates, &[Leading(Shikimate)]),
    rule(
        Class::LinearPolyketidesAndPolyethers,
        &[Leading(Acetate), Marker(POLYETHER), NoMarker(AROMATIC)],
    ),
    rule(
        Class::LinearPolyketidesAndPolyethers,
        &[Leading(Acetate), Marker(SPIROKETAL), NoMarker(AROMATIC)],
    ),
    rule(
        Class::AromaticPolyketides,
        &[Leading(Acetate), Marker(AROMATIC)],
    ),
    rule(
        Class::FattyAcids,
        &[
            Leading(Acetate),
            Marker(UNBRANCHED_CHAIN),
            NoMarker(NITROGEN),
        ],
    ),
    rule(Class::FattyAcidsAndPolyketides, &[Leading(Acetate)]),
];

/// Fewest skeleton carbons that outweigh a larger sugar part when the class is chosen.
const SMALLEST_AGLYCONE: usize = 5;

/// Pathways whose carbons form a skeleton, in the order that settles a tie.
const SKELETON_PATHWAYS: [Pathway; 5] = [
    Shikimate,
    Terpenoid,
    Acetate,
    Pathway::AminoAcid,
    Pathway::Nucleotide,
];

enum Check {
    Units(BuildingBlock, usize),
    NoUnit(BuildingBlock),
    Rule(&'static str),
    Marker { marker: usize, present: bool },
    Carbons(Pathway, usize, usize),
    Leading(Pathway),
    TerpenoidSize(usize, usize),
}

/// The compiled class table.
pub(crate) struct Classifier {
    markers: Vec<CompiledQuery>,
    rules: Vec<(Class, Vec<Check>)>,
}

impl Classifier {
    /// Compiles the built-in class table.
    ///
    /// # Panics
    ///
    /// Panics when a marker of the table is an invalid SMARTS pattern, which the crate's tests exclude.
    pub(crate) fn new() -> Self {
        let mut patterns: Vec<&'static str> = Vec::new();
        let mut marker_index = |pattern: &'static str| {
            patterns
                .iter()
                .position(|&known| known == pattern)
                .unwrap_or_else(|| {
                    patterns.push(pattern);
                    patterns.len() - 1
                })
        };
        let rules = CLASS_RULES
            .iter()
            .map(|rule| {
                let checks = rule
                    .conditions
                    .iter()
                    .map(|condition| match *condition {
                        Condition::Units(block, minimum) => Check::Units(block, minimum),
                        Condition::NoUnit(block) => Check::NoUnit(block),
                        Condition::Rule(name) => Check::Rule(name),
                        Condition::Marker(marker) => Check::Marker {
                            marker: marker_index(marker.smarts),
                            present: true,
                        },
                        Condition::NoMarker(marker) => Check::Marker {
                            marker: marker_index(marker.smarts),
                            present: false,
                        },
                        Condition::Carbons(pathway, minimum, maximum) => {
                            Check::Carbons(pathway, minimum, maximum)
                        }
                        Condition::Leading(pathway) => Check::Leading(pathway),
                        Condition::TerpenoidSize(minimum, maximum) => {
                            Check::TerpenoidSize(minimum, maximum)
                        }
                    })
                    .collect();
                (rule.class, checks)
            })
            .collect();
        let markers = patterns
            .into_iter()
            .map(|pattern| {
                let query = QueryMol::from_str(pattern)
                    .unwrap_or_else(|error| panic!("marker `{pattern}` is invalid, {error}"));
                CompiledQuery::new(query)
                    .unwrap_or_else(|error| panic!("marker `{pattern}` is invalid, {error}"))
            })
            .collect();
        Self { markers, rules }
    }

    /// Names the class of a structure from the units located in it.
    ///
    /// `core` counts, per pathway, the carbons of the largest carbon skeleton left once sugar
    /// units and one-carbon units on a heteroatom are set aside. Esters, amides and glycosides therefore do not weigh
    /// on the class of the skeleton they decorate.
    pub(crate) fn classify(
        &self,
        target: &PreparedTarget,
        units: &[Unit],
        core: &[usize; Pathway::ALL.len()],
    ) -> Option<Class> {
        let carbons = |pathway: Pathway| core[pathway.index()];
        let sugar_carbons: usize = units
            .iter()
            .filter(|unit| unit.block().pathway() == Carbohydrate)
            .map(Unit::carbons)
            .sum();
        let core_carbons: usize = core.iter().sum();
        let leading = if sugar_carbons > core_carbons && core_carbons < SMALLEST_AGLYCONE {
            Some(Carbohydrate)
        } else {
            SKELETON_PATHWAYS
                .into_iter()
                .map(|pathway| (pathway, carbons(pathway)))
                .filter(|&(_, count)| count > 0)
                .reduce(|best, next| if next.1 > best.1 { next } else { best })
                .map(|(pathway, _)| pathway)
        };
        let terpenoid_size = if carbons(Terpenoid) * 4 >= core_carbons * 3 {
            core_carbons
        } else {
            carbons(Terpenoid)
        };
        let mut matched: Vec<Option<bool>> = vec![None; self.markers.len()];
        self.rules
            .iter()
            .find(|(_, checks)| {
                checks.iter().all(|check| match *check {
                    Check::Units(block, minimum) => {
                        units.iter().filter(|unit| unit.block() == block).count() >= minimum
                    }
                    Check::NoUnit(block) => units.iter().all(|unit| unit.block() != block),
                    Check::Rule(name) => units.iter().any(|unit| unit.rule() == name),
                    Check::Marker { marker, present } => {
                        *matched[marker].get_or_insert_with(|| self.markers[marker].matches(target))
                            == present
                    }
                    Check::Carbons(pathway, minimum, maximum) => {
                        (minimum..=maximum).contains(&carbons(pathway))
                    }
                    Check::Leading(pathway) => leading == Some(pathway),
                    Check::TerpenoidSize(minimum, maximum) => {
                        (minimum..=maximum).contains(&terpenoid_size)
                    }
                })
            })
            .map(|&(class, _)| class)
    }
}

#[cfg(test)]
mod tests {
    use super::{CLASS_RULES, Classifier, Condition};
    use crate::rules::RULES;

    #[test]
    fn every_marker_compiles() {
        let classifier = Classifier::new();
        assert!(!classifier.markers.is_empty());
    }

    #[test]
    fn every_named_rule_exists_in_the_unit_table() {
        for rule in CLASS_RULES {
            for condition in rule.conditions {
                if let Condition::Rule(name) = condition {
                    assert!(
                        RULES.iter().any(|unit_rule| unit_rule.name == *name),
                        "class `{}` names the unknown rule `{name}`",
                        rule.class
                    );
                }
            }
        }
    }
}
