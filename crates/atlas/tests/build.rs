//! Builds an atlas from a six-row table and checks the two hierarchies and the queries over them.

use biosynthesizer_atlas::{
    Atlas,
    build::{Provenance, Record, build},
};

const NARINGENIN: &str = "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12";
const QUERCITRIN: &str = "CC1OC(Oc2c(-c3ccc(O)c(O)c3)oc3cc(O)cc(O)c3c2=O)C(O)C(O)C1O";
const LIMONENE: &str = "CC1=CCC(CC1)C(C)=C";
const MENTHOL: &str = "CC(C)C1CCC(C)CC1O";
const CAFFEINE: &str = "Cn1cnc2c1c(=O)n(C)c(=O)n2C";

const MINT: [&str; 7] = [
    "Eukaryota",
    "Archaeplastida",
    "Streptophyta",
    "Magnoliopsida",
    "Lamiales",
    "Lamiaceae",
    "Mentha",
];
const GRAPEFRUIT: [&str; 7] = [
    "Eukaryota",
    "Archaeplastida",
    "Streptophyta",
    "Magnoliopsida",
    "Sapindales",
    "Rutaceae",
    "Citrus",
];
const UNPLACED: [&str; 7] = ["NA", "", "NA", "", "", "", ""];

fn record(
    structure: u32,
    smiles: &str,
    name: &str,
    organism: (&str, &str),
    lineage: [&str; 7],
) -> Record {
    Record {
        structure: format!("http://www.wikidata.org/entity/Q{structure}"),
        smiles: smiles.to_owned(),
        name: name.to_owned(),
        organism: format!("http://www.wikidata.org/entity/{}", organism.0),
        organism_name: organism.1.to_owned(),
        lineage: lineage.map(str::to_owned),
    }
}

fn atlas() -> Atlas {
    let mint = ("Q156037", "Mentha piperita");
    let grapefruit = ("Q21552830", "Citrus paradisi");
    let records = [
        record(1, NARINGENIN, "naringenin", grapefruit, GRAPEFRUIT),
        record(2, LIMONENE, "limonene", grapefruit, GRAPEFRUIT),
        record(2, LIMONENE, "limonene", grapefruit, GRAPEFRUIT),
        record(2, LIMONENE, "limonene", mint, MINT),
        record(3, MENTHOL, "menthol", mint, MINT),
        record(4, QUERCITRIN, "quercitrin", mint, MINT),
        record(
            5,
            CAFFEINE,
            "caffeine",
            ("Q999", "Unknownus mysticus"),
            UNPLACED,
        ),
    ];
    let provenance = Provenance {
        title: "six rows".to_owned(),
        doi: "10.0000/example".to_owned(),
        licence: "CC0".to_owned(),
    };
    let built = build(&records, provenance, 2);
    let pair_bytes: Vec<u8> = built
        .pairs
        .iter()
        .flat_map(|&structure| u32::try_from(structure).expect("index fits").to_le_bytes())
        .collect();
    assert_eq!(
        built
            .details
            .iter()
            .map(|detail| detail.name.as_str())
            .collect::<Vec<_>>(),
        [
            "naringenin",
            "quercitrin",
            "limonene",
            "menthol",
            "caffeine"
        ]
    );
    assert_eq!(built.details[0].wikidata, "Q1");
    assert_eq!(built.details[0].pathways, "shikimate:9;acetate:6");
    Atlas::new(built.index, &pair_bytes, built.shares).expect("built files fit together")
}

fn names(atlas: &Atlas, taxa: impl IntoIterator<Item = usize>) -> Vec<String> {
    taxa.into_iter()
        .map(|taxon| atlas.index().taxa[taxon].name.clone())
        .collect()
}

fn taxon(atlas: &Atlas, name: &str) -> usize {
    atlas
        .index()
        .taxa
        .iter()
        .position(|taxon| taxon.name == name)
        .expect("taxon exists")
}

#[test]
fn structures_are_grouped_by_skeleton_pathways_then_by_block_formula() {
    let atlas = atlas();
    let index = atlas.index();
    let sets: Vec<(&str, usize)> = index
        .sets
        .iter()
        .map(|set| (set.label.as_str(), set.structures.len()))
        .collect();
    assert_eq!(
        sets,
        [
            ("acetate + shikimate", 2),
            ("terpenoid", 2),
            ("nucleotide", 1)
        ]
    );
    let formulas: Vec<(&str, usize, usize)> = index
        .formulas
        .iter()
        .map(|formula| {
            (
                formula.label.as_str(),
                formula.set,
                formula.structures.len(),
            )
        })
        .collect();
    assert_eq!(
        formulas,
        [("C6C3 + 3 × C2", 0, 2), ("2 × C5", 1, 2), ("purine", 2, 1)]
    );
    assert_eq!(index.structure_count, 5);
    assert_eq!((index.source.pairs, index.source.organisms), (6, 3));
}

#[test]
fn taxa_run_from_the_root_to_organisms_and_skip_missing_ranks() {
    let atlas = atlas();
    let index = atlas.index();
    assert_eq!(
        names(&atlas, 0..index.taxa.len()),
        [
            "Life",
            "Eukaryota",
            "Archaeplastida",
            "Streptophyta",
            "Magnoliopsida",
            "Lamiales",
            "Lamiaceae",
            "Mentha",
            "Mentha piperita",
            "Sapindales",
            "Rutaceae",
            "Citrus",
            "Citrus paradisi",
            "Unplaced organisms",
            "Unknownus mysticus",
        ]
    );
    let mint = &index.taxa[taxon(&atlas, "Mentha piperita")];
    assert_eq!(
        (mint.rank.as_str(), mint.wikidata.as_deref()),
        ("organism", Some("Q156037"))
    );
    assert_eq!(index.taxa[0].pairs, 0..6);
    assert_eq!(
        names(&atlas, atlas.lineage(taxon(&atlas, "Rutaceae"))),
        [
            "Life",
            "Eukaryota",
            "Archaeplastida",
            "Streptophyta",
            "Magnoliopsida",
            "Sapindales",
            "Rutaceae"
        ]
    );
}

#[test]
fn child_summaries_count_distinct_structures_largest_first() {
    let atlas = atlas();
    let summaries = atlas.child_summaries(taxon(&atlas, "Magnoliopsida"), None);
    let counts: Vec<(String, usize)> = summaries
        .iter()
        .map(|summary| {
            (
                atlas.index().taxa[summary.taxon].name.clone(),
                summary.structures,
            )
        })
        .collect();
    assert_eq!(
        counts,
        [("Lamiales".to_owned(), 3), ("Sapindales".to_owned(), 2)]
    );
    let terpenoid = atlas
        .index()
        .pathways
        .iter()
        .position(|name| name == "terpenoid")
        .expect("pathway");
    assert_eq!(summaries[0].shares[terpenoid], 2 * 255);
}

#[test]
fn a_biosynthetic_filter_drops_taxa_without_matching_structures() {
    let atlas = atlas();
    let terpenoids = atlas.index().sets[1].structures.clone();
    let summaries = atlas.child_summaries(0, Some(&terpenoids));
    assert_eq!(summaries.len(), 1);
    assert_eq!(
        (
            atlas.index().taxa[summaries[0].taxon].name.as_str(),
            summaries[0].structures
        ),
        ("Eukaryota", 2)
    );
}

#[test]
fn a_taxon_filter_recounts_every_formula() {
    let atlas = atlas();
    assert_eq!(atlas.formula_counts(None), [2, 2, 1]);
    assert_eq!(
        atlas.formula_counts(Some(taxon(&atlas, "Citrus"))),
        [1, 1, 0]
    );
}

#[test]
fn structures_are_listed_under_both_filters() {
    let atlas = atlas();
    let flavonoids = atlas.index().formulas[0].structures.clone();
    assert_eq!(
        atlas.structures(Some(taxon(&atlas, "Mentha")), Some(&flavonoids)),
        [1]
    );
    assert_eq!(
        atlas.structures(Some(taxon(&atlas, "Mentha")), None),
        [1, 2, 3]
    );
    assert_eq!(atlas.structures(None, Some(&flavonoids)), [0, 1]);
}
