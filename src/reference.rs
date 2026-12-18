//! The published works behind the rules and the classes, and how a reader opens them.

use core::{fmt, str::FromStr};

use crate::Error;

macro_rules! sources {
    ($($variant:ident: $name:literal, $place:literal, $doi:literal, $citation:literal;)*) => {
        /// A published work that a rule or a class cites.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub enum Source {
            $(
                #[doc = $citation]
                $variant,
            )*
        }

        impl Source {
            /// Every work cited by a rule, a class or a reference structure.
            pub const ALL: &'static [Self] = &[$(Self::$variant,)*];

            /// Authors and year, accepted back by [`FromStr`].
            #[must_use]
            pub const fn name(self) -> &'static str {
                match self {
                    $(Self::$variant => $name,)*
                }
            }

            /// Abbreviated journal, volume and first page, or the title of the book that holds a chapter, empty for a book of one author.
            #[must_use]
            pub const fn place(self) -> &'static str {
                match self {
                    $(Self::$variant => $place,)*
                }
            }

            /// DOI of the whole work.
            #[must_use]
            pub const fn doi(self) -> &'static str {
                match self {
                    $(Self::$variant => $doi,)*
                }
            }

            /// Authors, title, journal or publisher, and year.
            #[must_use]
            pub const fn citation(self) -> &'static str {
                match self {
                    $(Self::$variant => $citation,)*
                }
            }
        }
    };
}

sources! {
    Dewick2009: "Dewick 2009", "", "10.1002/9780470742761",
        "Paul M. Dewick, Medicinal Natural Products. A Biosynthetic Approach, 3rd edition, Wiley, 2009";
    WilliamsCox2003: "Williams and Cox 2003", "Acc. Chem. Res. 36, 127", "10.1021/ar020229e",
        "Robert M. Williams and Rhona J. Cox, Paraherquamides, brevianamides, and asperparalines. Laboratory synthesis and biosynthesis. An interim report, Accounts of Chemical Research 36, 127-139, 2003";
    McIntosh2013: "McIntosh et al. 2013", "ACS Chem. Biol. 8, 877", "10.1021/cb300614c",
        "John A. McIntosh, Zhenjian Lin, Ma. Diarey B. Tianero and Eric W. Schmidt, Aestuaramides, a natural library of cyanobactin cyclic peptides resulting from isoprene-derived Claisen rearrangements, ACS Chemical Biology 8, 877-883, 2013";
    BoettgerHertweck2013: "Boettger and Hertweck 2013", "ChemBioChem 14, 28", "10.1002/cbic.201200624",
        "Daniela Boettger and Christian Hertweck, Molecular diversity sculpted by fungal PKS-NRPS hybrids, ChemBioChem 14, 28-42, 2013";
    Fisch2013: "Fisch 2013", "RSC Adv. 3, 18228", "10.1039/c3ra42661k",
        "Katja Maria Fisch, Biosynthesis of natural products by microbial iterative hybrid PKS-NRPS, RSC Advances 3, 18228, 2013";
    Fischbach2005: "Fischbach et al. 2005", "PNAS 102, 571", "10.1073/pnas.0408463102",
        "Michael A. Fischbach, Hening Lin, David R. Liu and Christopher T. Walsh, In vitro characterization of IroB, a pathogen-associated C-glycosyltransferase, PNAS 102, 571-576, 2005";
    SandyButler2011: "Sandy and Butler 2011", "J. Nat. Prod. 74, 1207", "10.1021/np200126z",
        "Moriah Sandy and Alison Butler, Chrysobactin siderophores produced by Dickeya chrysanthemi EC16, Journal of Natural Products 74, 1207-1212, 2011";
    ReitzSandyButler2017: "Reitz, Sandy and Butler 2017", "Metallomics 9, 824", "10.1039/c7mt00111h",
        "Zachary L. Reitz, Moriah Sandy and Alison Butler, Biosynthetic considerations of triscatechol siderophores framed on serine and threonine macrolactone scaffolds, Metallomics 9, 824-839, 2017";
    Yan2024: "Yan et al. 2024", "Nat. Commun. 15, 3539", "10.1038/s41467-024-47502-2",
        "Ruiqi Yan, Binghan Xie, Kebo Xie, Qi Liu, Songyang Sui, Shuqi Wang, Dawei Chen, Jimei Liu, Ridao Chen, Jungui Dai and Lin Yang, Unravelling and reconstructing the biosynthetic pathway of bergenin, Nature Communications 15, 3539, 2024";
    Nett2023: "Nett et al. 2023", "Nature 624, 182", "10.1038/s41586-023-06716-y",
        "Ryan S. Nett, Yaereen Dho, Chun Tsai, Daria Passow, Jaime Martinez Grundman, Yun-Yee Low and Elizabeth S. Sattely, Plant carbonic anhydrase-like enzymes in neuroactive alkaloid biosynthesis, Nature 624, 182-191, 2023";
    MaGang2004: "Ma and Gang 2004", "Nat. Prod. Rep. 21, 752", "10.1039/b409720n",
        "Xiaoqiang Ma and David R. Gang, The Lycopodium alkaloids, Natural Product Reports 21, 752, 2004";
    Poupon2011: "Poupon et al. 2011", "Biomimetic Organic Synthesis", "10.1002/9783527634606",
        "Erwan Poupon, Rim Salame and Lok-Hang Yan, Biomimetic synthesis of ornithine/arginine and lysine-derived alkaloids. Selected examples, in Erwan Poupon and Bastien Nay (eds.), Biomimetic Organic Synthesis, Wiley-VCH, 2011";
    Ho1971: "Ho et al. 1971", "Can. J. Chem. 49, 3352", "10.1139/v71-558",
        "Y. K. Ho, R. N. Gupta, D. B. MacLean and Ian D. Spenser, Biosynthesis of cernuine, Canadian Journal of Chemistry 49, 3352-3361, 1971";
    Ayer1973: "Ayer et al. 1973", "Tetrahedron Lett. 14, 5045", "10.1016/s0040-4039(01)87644-9",
        "William A. Ayer, Yoshimasa Fukazawa, Peter P. Singer and Brian Altenkirk, Lycoflexine, a new type of Lycopodium alkaloid, Tetrahedron Letters 14, 5045-5048, 1973";
    Hirasawa2004: "Hirasawa et al. 2004", "Heterocycles 64, 515", "10.3987/com-04-s(p)44",
        "Yusuke Hirasawa, Hiroshi Morita and Jun'ichi Kobayashi, Senepodine F, a new C22N2 alkaloid from Lycopodium chinense, Heterocycles 64, 515, 2004";
    Payer2025: "Payer et al. 2025", "J. Am. Chem. Soc. 147, 20265", "10.1021/jacs.4c10410",
        "Stefan E. Payer, Mario Prejanò, Philipp Kögl, Tamara Reiter, Eva-Maria Pferschy-Wenzig, Fahmi Himo and Wolfgang Kroutil, C-C bond cleavage in the late-stage biosynthesis of huperzine alkaloids occurs via enzymatic retro-aza-Prins reaction, Journal of the American Chemical Society 147, 20265-20272, 2025";
    LePogamBoustie2016: "Le Pogam and Boustie 2016", "Molecules 21, 294", "10.3390/molecules21030294",
        "Pierre Le Pogam and Joël Boustie, Xanthones of lichen source. A 2016 update, Molecules 21, 294, 2016";
    Ahuja2012: "Ahuja et al. 2012", "J. Am. Chem. Soc. 134, 8212", "10.1021/ja3016395",
        "Manmeet Ahuja, Yi-Ming Chiang, Shu-Lin Chang, Mike B. Praseuth, Ruth Entwistle, James F. Sanchez, Hsien-Chun Lo, Hsu-Hua Yeh, Berl R. Oakley and Clay C. C. Wang, Illuminating the diversity of aromatic polyketide synthases in Aspergillus nidulans, Journal of the American Chemical Society 134, 8212-8221, 2012";
    Challis2008: "Challis 2008", "Microbiology 154, 1555", "10.1099/mic.0.2008/018523-0",
        "Gregory L. Challis, Mining microbial genomes for new natural products and biosynthetic pathways, Microbiology 154, 1555-1569, 2008";
    Cox2014: "Cox 2014", "Nat. Prod. Rep. 31, 1405", "10.1039/c4np00059e",
        "Russell J. Cox, Oxidative rearrangements during fungal biosynthesis, Natural Product Reports 31, 1405-1424, 2014";
    LePogamBeniddir2024: "Le Pogam and Beniddir 2024", "Nat. Prod. Rep. 41, 1723", "10.1039/d4np00011k",
        "Pierre Le Pogam and Mehdi A. Beniddir, Structural diversity and chemical logic underlying the assembly of monoterpene indole alkaloids oligomers, Natural Product Reports 41, 1723-1765, 2024";
}

impl Source {
    /// Address that opens the work, or its chapter when one is given.
    ///
    /// Each chapter of a Wiley book, Dewick (2009) among them, has a DOI of its own, the DOI of the book followed by `.ch` and the chapter number.
    #[must_use]
    pub fn url(self, chapter: Option<u8>) -> String {
        match chapter {
            Some(chapter) => format!("https://doi.org/{}.ch{chapter}", self.doi()),
            None => format!("https://doi.org/{}", self.doi()),
        }
    }

    /// Each citation of a written reference, with the work and chapter it names when the work is known.
    ///
    /// Citations are written apart by `; `, as a [`Reference`] is displayed.
    pub fn each_cited_in(
        text: &str,
    ) -> impl Iterator<Item = (&str, Option<(Self, Option<u8>)>)> + '_ {
        text.split("; ")
            .map(|citation| (citation, Self::cited_in(citation)))
    }

    /// The work a written citation names, with the chapter when one follows the work.
    ///
    /// The text has the form a [`Citation`] is displayed in, such as `Dewick 2009, ch. 3, fatty acids`.
    /// The answer is absent when the text starts with no known work.
    #[must_use]
    pub fn cited_in(text: &str) -> Option<(Self, Option<u8>)> {
        Self::ALL.iter().copied().find_map(|source| {
            let rest = text.strip_prefix(source.name())?;
            let rest = match rest.strip_prefix(", ") {
                Some(rest) => rest,
                None if rest.is_empty() => rest,
                None => return None,
            };
            let rest = rest
                .strip_prefix(source.place())
                .map_or(rest, |after| after.strip_prefix(", ").unwrap_or(after));
            let chapter = rest
                .split(", ")
                .next()
                .and_then(|part| part.strip_prefix("ch. "))
                .and_then(|number| number.parse().ok());
            Some((source, chapter))
        })
    }
}

impl fmt::Display for Source {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.name())
    }
}

impl FromStr for Source {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        Self::ALL
            .iter()
            .copied()
            .find(|source| source.name() == text)
            .ok_or_else(|| Error::UnknownSource(text.to_owned()))
    }
}

/// One place in a work, written `Dewick 2009, ch. 3, the acetate pathway`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Citation {
    source: Source,
    chapter: Option<u8>,
    detail: &'static str,
}

impl Citation {
    /// A chapter of Dewick (2009), with the section or pages in `detail`.
    pub(crate) const fn dewick(chapter: u8, detail: &'static str) -> Self {
        Self::in_chapter(Source::Dewick2009, chapter, detail)
    }

    /// A chapter of a book, with the section or pages in `detail`.
    pub(crate) const fn in_chapter(source: Source, chapter: u8, detail: &'static str) -> Self {
        Self {
            source,
            chapter: Some(chapter),
            detail,
        }
    }

    /// A paper, with the figure, scheme or topic in `detail`, which may be empty.
    pub(crate) const fn paper(source: Source, detail: &'static str) -> Self {
        Self {
            source,
            chapter: None,
            detail,
        }
    }

    /// The cited work.
    #[must_use]
    pub const fn source(&self) -> Source {
        self.source
    }

    /// Chapter of a book, absent for a paper.
    #[must_use]
    pub const fn chapter(&self) -> Option<u8> {
        self.chapter
    }

    /// Address that opens the cited chapter, or the work.
    #[must_use]
    pub fn url(&self) -> String {
        self.source.url(self.chapter)
    }
}

impl fmt::Display for Citation {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.source.name())?;
        if !self.source.place().is_empty() {
            write!(formatter, ", {}", self.source.place())?;
        }
        if let Some(chapter) = self.chapter {
            write!(formatter, ", ch. {chapter}")?;
        }
        if !self.detail.is_empty() {
            write!(formatter, ", {}", self.detail)?;
        }
        Ok(())
    }
}

/// The citations behind one rule or one class, written apart by `; `.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Reference(pub(crate) &'static [Citation]);

impl Reference {
    /// The citations in the order they are written.
    #[must_use]
    pub const fn citations(self) -> &'static [Citation] {
        self.0
    }
}

impl fmt::Display for Reference {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (position, citation) in self.0.iter().enumerate() {
            if position > 0 {
                formatter.write_str("; ")?;
            }
            write!(formatter, "{citation}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_name_parses_back_to_its_work() {
        for &source in Source::ALL {
            assert_eq!(source.to_string().parse::<Source>().ok(), Some(source));
        }
    }

    #[test]
    fn an_unknown_work_is_refused() {
        assert!(matches!(
            "Dewick 2002".parse::<Source>(),
            Err(Error::UnknownSource(_))
        ));
    }

    #[test]
    fn a_written_citation_names_its_work_and_chapter() {
        assert_eq!(
            Source::cited_in("Dewick 2009, ch. 3, fatty acids"),
            Some((Source::Dewick2009, Some(3)))
        );
        assert_eq!(
            Source::cited_in("Dewick 2009, p. 42"),
            Some((Source::Dewick2009, None))
        );
        assert_eq!(
            Source::cited_in("Fisch 2013, RSC Adv. 3, 18228, scheme 2"),
            Some((Source::Fisch2013, None))
        );
        assert_eq!(Source::cited_in("Hu et al. 2016, scheme 1"), None);
    }

    #[test]
    fn each_work_of_a_written_reference_is_read() {
        let works: Vec<_> = Source::each_cited_in(
            "Nett et al. 2023, Nature 624, 182; Payer et al. 2025, J. Am. Chem. Soc. 147, 20265; Hu et al. 2016",
        )
        .map(|(_, work)| work.map(|(source, _)| source))
        .collect();
        assert_eq!(
            works,
            [Some(Source::Nett2023), Some(Source::Payer2025), None]
        );
    }

    #[test]
    fn a_chapter_of_an_edited_book_opens_that_chapter() {
        let citation =
            Citation::in_chapter(Source::Poupon2011, 1, "serratezomine A from serratinine");
        assert_eq!(
            citation.to_string(),
            "Poupon et al. 2011, Biomimetic Organic Synthesis, ch. 1, serratezomine A from serratinine"
        );
        assert_eq!(citation.url(), "https://doi.org/10.1002/9783527634606.ch1");
    }

    #[test]
    fn a_work_whose_name_holds_a_comma_is_recognised() {
        assert_eq!(
            Source::cited_in("Reitz, Sandy and Butler 2017, Metallomics 9, 824, enterobactin"),
            Some((Source::ReitzSandyButler2017, None))
        );
    }

    #[test]
    fn a_paper_without_detail_is_written_with_its_journal() {
        assert_eq!(
            Citation::paper(Source::Fisch2013, "").to_string(),
            "Fisch 2013, RSC Adv. 3, 18228"
        );
    }
}
