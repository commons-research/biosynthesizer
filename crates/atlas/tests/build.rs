//! Builds an atlas from a six-row table and checks the two hierarchies and the queries over them.

use std::collections::BTreeMap;

use biosynthesizer_atlas::{
    Atlas,
    build::{Built, Provenance, Record, build},
    wikidata_shard,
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

fn built() -> Built {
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
        link: "https://example.org/six-rows".to_owned(),
        licence: "CC0".to_owned(),
    };
    let built = build(&records, provenance, 2);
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
    assert_eq!(
        built.details[4].class, "alkaloids > purine alkaloids",
        "caffeine carries its class lineage"
    );
    built
}

fn atlas() -> Atlas {
    let built = built();
    let pair_bytes: Vec<u8> = built
        .pairs
        .iter()
        .flat_map(|&structure| u32::try_from(structure).expect("index fits").to_le_bytes())
        .collect();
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

fn origin(atlas: &Atlas, label: &str) -> usize {
    atlas
        .index()
        .origins
        .iter()
        .position(|origin| origin.label == label)
        .expect("origin exists")
}

#[test]
fn structures_are_grouped_by_class_lineage_then_by_block_formula() {
    let atlas = atlas();
    let index = atlas.index();
    let origins: Vec<(&str, Option<usize>, usize)> = index
        .origins
        .iter()
        .map(|origin| {
            (
                origin.label.as_str(),
                origin.parent,
                origin.structures.len(),
            )
        })
        .collect();
    assert_eq!(
        origins,
        [
            ("aromatic amino acids and phenylpropanoids", None, 2),
            ("aromatic polyketides with a shikimate starter", Some(0), 2),
            ("flavonoids and stilbenes", Some(1), 2),
            ("C6C3 + 3 × C2", Some(2), 2),
            ("terpenoids and steroids", None, 2),
            ("monoterpenes", Some(4), 2),
            ("2 × C5", Some(5), 2),
            ("alkaloids", None, 1),
            ("purine alkaloids", Some(7), 1),
            ("purine", Some(8), 1),
        ]
    );
    assert_eq!(atlas.origin_children(None), [0, 4, 7]);
    assert_eq!(atlas.origin_children(Some(4)), [5]);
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
    let terpenoids = atlas.index().origins[origin(&atlas, "terpenoids and steroids")]
        .structures
        .clone();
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
fn a_taxon_filter_recounts_every_origin() {
    let atlas = atlas();
    assert_eq!(atlas.origin_counts(None), [2, 2, 2, 2, 2, 2, 2, 1, 1, 1]);
    assert_eq!(
        atlas.origin_counts(Some(taxon(&atlas, "Citrus"))),
        [1, 1, 1, 1, 1, 1, 1, 0, 0, 0]
    );
}

#[test]
fn every_structure_is_found_by_its_wikidata_identifier_in_its_shard() {
    let built = built();
    let shards = built.index.wikidata_shards;
    assert_eq!(built.wikidata.len(), shards);
    for (position, detail) in built.details.iter().enumerate() {
        let shard = wikidata_shard(&detail.wikidata, shards).expect("a structure names an item");
        assert_eq!(
            built.wikidata[shard].get(&detail.wikidata),
            Some(&position),
            "{}",
            detail.wikidata
        );
    }
    assert_eq!(
        built.wikidata.iter().map(BTreeMap::len).sum::<usize>(),
        built.details.len()
    );
}

#[test]
fn the_organisms_of_a_structure_are_the_organisms_it_was_reported_in_in_taxonomic_order() {
    let atlas = atlas();
    let limonene = 2;
    assert_eq!(
        names(&atlas, atlas.organisms(limonene)),
        ["Mentha piperita", "Citrus paradisi"]
    );
    let caffeine = 4;
    assert_eq!(
        names(&atlas, atlas.organisms(caffeine)),
        ["Unknownus mysticus"]
    );
}

#[test]
fn structures_are_listed_under_both_filters() {
    let atlas = atlas();
    let flavonoids = atlas.index().origins[origin(&atlas, "flavonoids and stilbenes")]
        .structures
        .clone();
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
