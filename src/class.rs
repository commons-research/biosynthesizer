//! Compound classes after the chapters and sections of Dewick (2009), with the classes the book lacks.

use core::{fmt, str::FromStr};

use crate::{
    Error,
    reference::{Citation, Reference, Source},
};

macro_rules! classes {
    ($($variant:ident: $name:literal, $parent:expr, $reference:expr;)*) => {
        /// Class of natural products, named after a chapter or a section of Dewick (2009).
        ///
        /// A class says where Dewick files a compound. The carbon origin of the compound is told by
        /// [`Pathway`](crate::Pathway), and one class may draw on several pathways. A family the
        /// book has no section for is a class of its own under the chapter of its skeleton.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub enum Class {
            $(
                #[doc = concat!("The class of ", $name, ".")]
                $variant,
            )*
        }

        impl Class {
            /// Every class, each parent before its children.
            pub const ALL: &'static [Self] = &[$(Self::$variant,)*];

            /// Lowercase name, accepted back by [`FromStr`].
            #[must_use]
            pub const fn name(self) -> &'static str {
                match self {
                    $(Self::$variant => $name,)*
                }
            }

            /// The wider class this one belongs to, absent for a chapter of Dewick.
            #[must_use]
            pub const fn parent(self) -> Option<Self> {
                match self {
                    $(Self::$variant => $parent,)*
                }
            }

            /// Chapter and pages of Dewick (2009) that treat the class, or the reviews that define a class the book lacks.
            ///
            /// Each citation leads to its chapter or paper through [`Citation::url`].
            #[must_use]
            pub const fn reference(self) -> Reference {
                match self {
                    $(Self::$variant => Reference(const { &$reference }),)*
                }
            }
        }
    };
}

classes! {
    FattyAcidsAndPolyketides: "fatty acids and polyketides", None, [Citation::dewick(3, "p. 39-131")];
    FattyAcids: "fatty acids", Some(Self::FattyAcidsAndPolyketides), [Citation::dewick(3, "p. 39-58")];
    Eicosanoids: "prostaglandins, thromboxanes and leukotrienes", Some(Self::FattyAcidsAndPolyketides), [Citation::dewick(3, "p. 58-66")];
    Macrolides: "macrolides", Some(Self::FattyAcidsAndPolyketides), [Citation::dewick(3, "p. 68-90")];
    LinearPolyketidesAndPolyethers: "linear polyketides and polyethers", Some(Self::FattyAcidsAndPolyketides), [Citation::dewick(3, "p. 90-96")];
    AromaticPolyketides: "aromatic polyketides", Some(Self::FattyAcidsAndPolyketides), [Citation::dewick(3, "p. 96-131")];
    PolyketideAminoAcidHybrids: "polyketide-amino acid hybrids", Some(Self::FattyAcidsAndPolyketides), [Citation::paper(Source::BoettgerHertweck2013, ""), Citation::paper(Source::Fisch2013, "")];

    Shikimates: "aromatic amino acids and phenylpropanoids", None, [Citation::dewick(4, "p. 137-184")];
    AromaticAminoAcids: "aromatic amino acids", Some(Self::Shikimates), [Citation::dewick(4, "p. 137-148")];
    BenzoicAcids: "benzoic acids", Some(Self::Shikimates), [Citation::dewick(4, "p. 137-148 and 157-161")];
    Phenylpropanoids: "phenylpropanoids", Some(Self::Shikimates), [Citation::dewick(4, "p. 148-166")];
    CinnamicAcids: "cinnamic acids and esters", Some(Self::Phenylpropanoids), [Citation::dewick(4, "p. 148-152")];
    Lignans: "lignans", Some(Self::Phenylpropanoids), [Citation::dewick(4, "p. 152-156")];
    Phenylpropenes: "phenylpropenes", Some(Self::Phenylpropanoids), [Citation::dewick(4, "p. 156-157")];
    Coumarins: "coumarins", Some(Self::Phenylpropanoids), [Citation::dewick(4, "p. 161-166")];
    MixedAromaticPolyketides: "aromatic polyketides with a shikimate starter", Some(Self::Shikimates), [Citation::dewick(4, "p. 166-178")];
    StyrylpyronesAndDiarylheptanoids: "styrylpyrones and diarylheptanoids", Some(Self::MixedAromaticPolyketides), [Citation::dewick(4, "p. 166-167")];
    FlavonoidsAndStilbenes: "flavonoids and stilbenes", Some(Self::MixedAromaticPolyketides), [Citation::dewick(4, "p. 167-173")];
    Flavonolignans: "flavonolignans", Some(Self::MixedAromaticPolyketides), [Citation::dewick(4, "p. 173-174")];
    Isoflavonoids: "isoflavonoids", Some(Self::MixedAromaticPolyketides), [Citation::dewick(4, "p. 174-178")];
    Xanthones: "xanthones", Some(Self::MixedAromaticPolyketides), [Citation::paper(Source::LePogamBoustie2016, "")];
    TerpenoidQuinones: "terpenoid quinones", Some(Self::Shikimates), [Citation::dewick(4, "p. 178-184")];

    Terpenoids: "terpenoids and steroids", None, [Citation::dewick(5, "p. 187-306")];
    Hemiterpenes: "hemiterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 192-193")];
    Monoterpenes: "monoterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 193-204")];
    IrregularMonoterpenes: "irregular monoterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 204-206")];
    Iridoids: "iridoids", Some(Self::Terpenoids), [Citation::dewick(5, "p. 206-210")];
    Sesquiterpenes: "sesquiterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 210-223")];
    Diterpenes: "diterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 223-234")];
    Sesterterpenes: "sesterterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 234")];
    Triterpenes: "triterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 234-247")];
    Steroids: "steroids", Some(Self::Terpenoids), [Citation::dewick(5, "p. 247-298")];
    Tetraterpenes: "tetraterpenes", Some(Self::Terpenoids), [Citation::dewick(5, "p. 298-306")];
    HigherTerpenoids: "higher terpenoids", Some(Self::Terpenoids), [Citation::dewick(5, "p. 306")];

    Alkaloids: "alkaloids", None, [Citation::dewick(6, "p. 311-417")];
    OrnithineAlkaloids: "alkaloids derived from ornithine", Some(Self::Alkaloids), [Citation::dewick(6, "p. 311-326")];
    Polyamines: "polyamines", Some(Self::OrnithineAlkaloids), [Citation::dewick(6, "p. 311-312")];
    PyrrolidineAndTropaneAlkaloids: "pyrrolidine and tropane alkaloids", Some(Self::OrnithineAlkaloids), [Citation::dewick(6, "p. 312-324")];
    PyrrolizidineAlkaloids: "pyrrolizidine alkaloids", Some(Self::OrnithineAlkaloids), [Citation::dewick(6, "p. 324-326")];
    LysineAlkaloids: "alkaloids derived from lysine", Some(Self::Alkaloids), [Citation::dewick(6, "p. 326-331")];
    PiperidineAlkaloids: "piperidine alkaloids", Some(Self::LysineAlkaloids), [Citation::dewick(6, "p. 326-328")];
    QuinolizidineAlkaloids: "quinolizidine alkaloids", Some(Self::LysineAlkaloids), [Citation::dewick(6, "p. 328-330")];
    IndolizidineAlkaloids: "indolizidine alkaloids", Some(Self::LysineAlkaloids), [Citation::dewick(6, "p. 330-331")];
    LycopodiumAlkaloids: "Lycopodium alkaloids", Some(Self::LysineAlkaloids), [Citation::paper(Source::MaGang2004, ""), Citation::paper(Source::Nett2023, "")];
    NicotinicAcidAlkaloids: "alkaloids derived from nicotinic acid", Some(Self::Alkaloids), [Citation::dewick(6, "p. 331-336")];
    PyridineAlkaloids: "pyridine alkaloids", Some(Self::NicotinicAcidAlkaloids), [Citation::dewick(6, "p. 331-336")];
    TyrosineAlkaloids: "alkaloids derived from tyrosine", Some(Self::Alkaloids), [Citation::dewick(6, "p. 336-366")];
    PhenylethylamineAlkaloids: "phenylethylamines and simple tetrahydroisoquinoline alkaloids", Some(Self::TyrosineAlkaloids), [Citation::dewick(6, "p. 336-346")];
    BenzyltetrahydroisoquinolineAlkaloids: "modified benzyltetrahydroisoquinoline alkaloids", Some(Self::TyrosineAlkaloids), [Citation::dewick(6, "p. 346-359")];
    PhenethylisoquinolineAlkaloids: "phenethylisoquinoline alkaloids", Some(Self::TyrosineAlkaloids), [Citation::dewick(6, "p. 359-363")];
    TerpenoidTetrahydroisoquinolineAlkaloids: "terpenoid tetrahydroisoquinoline alkaloids", Some(Self::TyrosineAlkaloids), [Citation::dewick(6, "p. 363-365")];
    AmaryllidaceaeAlkaloids: "Amaryllidaceae alkaloids", Some(Self::TyrosineAlkaloids), [Citation::dewick(6, "p. 365-366")];
    TryptophanAlkaloids: "alkaloids derived from tryptophan", Some(Self::Alkaloids), [Citation::dewick(6, "p. 366-395")];
    SimpleIndoleAlkaloids: "simple indole alkaloids", Some(Self::TryptophanAlkaloids), [Citation::dewick(6, "p. 366-369")];
    SimpleBetaCarbolineAlkaloids: "simple beta-carboline alkaloids", Some(Self::TryptophanAlkaloids), [Citation::dewick(6, "p. 369")];
    TerpenoidIndoleAlkaloids: "terpenoid indole alkaloids", Some(Self::TryptophanAlkaloids), [Citation::dewick(6, "p. 369-380")];
    QuinolineAlkaloids: "quinoline alkaloids", Some(Self::TryptophanAlkaloids), [Citation::dewick(6, "p. 380-385")];
    PyrroloindoleAlkaloids: "pyrroloindole alkaloids", Some(Self::TryptophanAlkaloids), [Citation::dewick(6, "p. 385-387")];
    ErgotAlkaloids: "ergot alkaloids", Some(Self::TryptophanAlkaloids), [Citation::dewick(6, "p. 387-395")];
    AnthranilicAcidAlkaloids: "alkaloids derived from anthranilic acid", Some(Self::Alkaloids), [Citation::dewick(6, "p. 395-398")];
    QuinazolineAlkaloids: "quinazoline alkaloids", Some(Self::AnthranilicAcidAlkaloids), [Citation::dewick(6, "p. 395-396")];
    QuinolineAndAcridineAlkaloids: "quinoline and acridine alkaloids", Some(Self::AnthranilicAcidAlkaloids), [Citation::dewick(6, "p. 396-398")];
    HistidineAlkaloids: "alkaloids derived from histidine", Some(Self::Alkaloids), [Citation::dewick(6, "p. 398-400")];
    ImidazoleAlkaloids: "imidazole alkaloids", Some(Self::HistidineAlkaloids), [Citation::dewick(6, "p. 398-400")];
    AminationAlkaloids: "alkaloids derived by amination reactions", Some(Self::Alkaloids), [Citation::dewick(6, "p. 400-413")];
    AcetateDerivedAlkaloids: "acetate-derived alkaloids", Some(Self::AminationAlkaloids), [Citation::dewick(6, "p. 401")];
    PhenylalanineDerivedAlkaloids: "phenylalanine-derived alkaloids", Some(Self::AminationAlkaloids), [Citation::dewick(6, "p. 401-406")];
    TerpenoidAlkaloids: "terpenoid alkaloids", Some(Self::AminationAlkaloids), [Citation::dewick(6, "p. 406")];
    SteroidalAlkaloids: "steroidal alkaloids", Some(Self::AminationAlkaloids), [Citation::dewick(6, "p. 406-413")];
    PurineAlkaloids: "purine alkaloids", Some(Self::Alkaloids), [Citation::dewick(6, "p. 413-417")];

    Peptides: "peptides, proteins and other amino acid derivatives", None, [Citation::dewick(7, "p. 421-481")];
    PeptideChains: "peptides", Some(Self::Peptides), [Citation::dewick(7, "p. 421-458")];
    BetaLactams: "penicillins, cephalosporins and other beta-lactams", Some(Self::Peptides), [Citation::dewick(7, "p. 458-476")];
    CyanogenicGlycosides: "cyanogenic glycosides", Some(Self::Peptides), [Citation::dewick(7, "p. 476-477")];
    Glucosinolates: "glucosinolates", Some(Self::Peptides), [Citation::dewick(7, "p. 477-480")];
    MustardOils: "mustard oils", Some(Self::Peptides), [Citation::dewick(7, "p. 477-480")];
    CysteineSulfoxides: "cysteine sulfoxides", Some(Self::Peptides), [Citation::dewick(7, "p. 480-481")];

    Carbohydrates: "carbohydrates", None, [Citation::dewick(8, "p. 485-507")];
    Monosaccharides: "monosaccharides", Some(Self::Carbohydrates), [Citation::dewick(8, "p. 485-490")];
    Oligosaccharides: "oligosaccharides", Some(Self::Carbohydrates), [Citation::dewick(8, "p. 490-493")];
    Polysaccharides: "polysaccharides", Some(Self::Carbohydrates), [Citation::dewick(8, "p. 493-498")];
    Aminoglycosides: "aminosugars and aminoglycosides", Some(Self::Carbohydrates), [Citation::dewick(8, "p. 498-507")];
}

impl Class {
    /// This class preceded by the wider classes it belongs to, from the chapter down.
    #[must_use]
    pub fn lineage(self) -> Vec<Self> {
        let mut lineage: Vec<Self> =
            core::iter::successors(Some(self), |class| class.parent()).collect();
        lineage.reverse();
        lineage
    }

    /// The chapter of Dewick this class belongs to.
    #[must_use]
    pub fn chapter(self) -> Self {
        core::iter::successors(Some(self), |class| class.parent())
            .last()
            .unwrap_or(self)
    }

    /// Whether this class is `other` or lies below it.
    #[must_use]
    pub fn is_within(self, other: Self) -> bool {
        core::iter::successors(Some(self), |class| class.parent()).any(|class| class == other)
    }
}

impl fmt::Display for Class {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.name())
    }
}

impl FromStr for Class {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        Self::ALL
            .iter()
            .copied()
            .find(|class| class.name() == text)
            .ok_or_else(|| Error::UnknownClass(text.to_owned()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_name_parses_back_to_its_class() {
        for &class in Class::ALL {
            assert_eq!(class.to_string().parse::<Class>().ok(), Some(class));
        }
    }

    #[test]
    fn an_unknown_name_is_refused() {
        assert!(matches!(
            "vitamins".parse::<Class>(),
            Err(Error::UnknownClass(_))
        ));
    }

    #[test]
    fn every_parent_is_listed_before_its_children() {
        for (position, class) in Class::ALL.iter().enumerate() {
            if let Some(parent) = class.parent() {
                assert!(Class::ALL[..position].contains(&parent), "{class}");
            }
        }
    }

    #[test]
    fn a_lineage_runs_from_the_chapter_down() {
        assert_eq!(
            Class::TerpenoidIndoleAlkaloids.lineage(),
            [
                Class::Alkaloids,
                Class::TryptophanAlkaloids,
                Class::TerpenoidIndoleAlkaloids
            ]
        );
        assert_eq!(Class::Steroids.chapter(), Class::Terpenoids);
        assert!(Class::ErgotAlkaloids.is_within(Class::Alkaloids));
        assert!(!Class::ErgotAlkaloids.is_within(Class::Terpenoids));
    }
}
