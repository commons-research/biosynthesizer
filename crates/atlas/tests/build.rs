//! Builds an atlas from a six-row table and checks the two hierarchies and the queries over them.

use std::{collections::BTreeMap, fs, path::PathBuf};

use biosynthesizer_atlas::{
    Atlas, AtlasError, AtlasSpace, Filter, Index, Summary,
    build::{BuildError, Built, Placement, Provenance, Record, build, read_space, write},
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
    fixture(None).expect("atlas builds")
}

fn fixture(placement: Option<&Placement>) -> Result<Built, BuildError> {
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
    let built = build(&records, provenance, 2, placement)?;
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
        built
            .details
            .iter()
            .map(|detail| detail.formula.as_str())
            .collect::<Vec<_>>(),
        [
            "C6C3 + 3 × C2",
            "C6C3 + 3 × C2 + sugar",
            "2 × C5",
            "2 × C5",
            "purine + 3 × C1"
        ]
    );
    assert_eq!(
        built.details[4].class, "alkaloids > purine alkaloids",
        "caffeine carries its class lineage"
    );
    Ok(built)
}

fn scratch(name: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!(
        "biosynthesizer-atlas-build-{name}-{}",
        std::process::id()
    ));
    fs::create_dir_all(&directory).expect("scratch directory is writable");
    directory
}

#[test]
fn placement_round_trips_in_atlas_order() {
    let directory = scratch("placed");
    fs::write(
        directory.join("positions.tsv"),
        "structure\tx\ty\nQ2\t0.25\t-0.125\nQ4\t-0.5\t0.375\n",
    )
    .unwrap();
    fs::write(
        directory.join("edges.tsv"),
        "structure\tneighbour\nQ2\tQ4\n",
    )
    .unwrap();
    let placement = read_space(&directory).unwrap();
    let built = fixture(Some(&placement)).unwrap();
    let space = built.space.as_ref().unwrap();
    let expected = [None, Some([-0.5, 0.375]), Some([0.25, -0.125]), None, None];
    for (structure, position) in expected.into_iter().enumerate() {
        assert_eq!(space.position(structure), position);
    }
    assert_eq!(space.branches(), &[[2, 1]]);
    write(&built, &directory).unwrap();
    let index: Index =
        serde_json::from_slice(&fs::read(directory.join("index.json")).unwrap()).unwrap();
    assert!(index.has_space);
    let positions = fs::read(directory.join("space.bin")).unwrap();
    let values: Vec<_> = positions
        .as_chunks::<4>()
        .0
        .iter()
        .copied()
        .map(f32::from_le_bytes)
        .collect();
    assert!(values[..2].iter().all(|value| value.is_nan()));
    assert!(values[6..].iter().all(|value| value.is_nan()));
    let branches = fs::read(directory.join("tree.bin")).unwrap();
    assert_eq!(branches, [2, 0, 0, 0, 1, 0, 0, 0]);
    let space = AtlasSpace::new(index.structure_count, &positions, &branches).unwrap();
    assert_eq!(
        (0..index.structure_count)
            .map(|structure| space.position(structure))
            .collect::<Vec<_>>(),
        expected
    );
    assert_eq!(space.branches(), &[[2, 1]]);
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn no_placement_writes_no_space_files() {
    let directory = scratch("without");
    write(&built(), &directory).unwrap();
    let index: Index =
        serde_json::from_slice(&fs::read(directory.join("index.json")).unwrap()).unwrap();
    assert!(!index.has_space);
    assert!(!directory.join("space.bin").exists());
    assert!(!directory.join("tree.bin").exists());
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn placement_refuses_unknown_identifiers_in_positions_and_branches() {
    let mut placement = Placement {
        positions: [("Q99".to_owned(), [0.0, 0.0])].into(),
        branches: vec![],
    };
    assert!(
        matches!(fixture(Some(&placement)), Err(BuildError::UnknownPlacementStructure(identifier)) if identifier == "Q99")
    );
    placement.positions = [("Q2".to_owned(), [0.0, 0.0])].into();
    placement.branches = vec![["Q2".to_owned(), "Q98".to_owned()]];
    assert!(
        matches!(fixture(Some(&placement)), Err(BuildError::UnknownPlacementStructure(identifier)) if identifier == "Q98")
    );
}

#[test]
fn placement_refuses_a_coordinate_that_is_not_finite() {
    let placement = Placement {
        positions: [("Q2".to_owned(), [0.25, f32::NAN])].into(),
        branches: vec![],
    };
    assert!(
        matches!(fixture(Some(&placement)), Err(BuildError::InvalidCoordinate { structure, .. }) if structure == "Q2")
    );
}

#[test]
fn placement_reader_reports_unreadable_files_missing_columns_and_invalid_numbers() {
    let directory = scratch("bad-tsv");
    let path = directory.join("positions.tsv");
    assert!(
        matches!(read_space(&directory), Err(BuildError::File { path: missing, .. }) if missing == path)
    );
    fs::write(&path, "structure\tx\nQ1\t0\n").unwrap();
    assert!(matches!(
        read_space(&directory),
        Err(BuildError::MissingColumn("y"))
    ));
    fs::write(&path, "structure\tx\ty\nQ1\t0\twrong\n").unwrap();
    assert!(
        matches!(read_space(&directory), Err(BuildError::InvalidCoordinate { structure, .. }) if structure == "Q1")
    );
    fs::remove_dir_all(directory).unwrap();
}

#[test]
fn space_loader_rejects_wrong_position_length() {
    assert!(matches!(
        AtlasSpace::new(2, &[0; 8], &[]),
        Err(AtlasError::SpaceLength { .. })
    ));
}

#[test]
fn space_loader_rejects_incomplete_branches() {
    assert!(matches!(
        AtlasSpace::new(1, &[0; 8], &[0; 4]),
        Err(AtlasError::TreeLength(4))
    ));
}

#[test]
fn space_loader_rejects_an_endpoint_outside_the_index() {
    assert!(matches!(
        AtlasSpace::new(1, &[0; 8], &[0, 0, 0, 0, 1, 0, 0, 0]),
        Err(AtlasError::UnknownBranchStructure {
            structure: 1,
            count: 1
        })
    ));
}

#[test]
fn space_loader_rejects_a_branch_to_an_unplaced_structure() {
    let positions: Vec<_> = [0.0, 0.0, f32::NAN, f32::NAN]
        .into_iter()
        .flat_map(f32::to_le_bytes)
        .collect();
    assert!(matches!(
        AtlasSpace::new(2, &positions, &[0, 0, 0, 0, 1, 0, 0, 0]),
        Err(AtlasError::UnplacedBranchStructure(1))
    ));
}

#[test]
fn older_indexes_default_to_no_space() {
    let index: Index = serde_json::from_str(
        r#"{
        "source": {"title": "LOTUS", "link": "", "licence": "CC0", "pairs": 0, "organisms": 0},
        "pathways": [], "origins": [], "taxa": [], "structure_count": 0,
        "chunk_size": 2, "wikidata_shards": 1
    }"#,
    )
    .unwrap();
    assert!(!index.has_space);
}

#[test]
fn older_indexes_default_origins_to_no_class() {
    let index: Index = serde_json::from_str(
        r#"{
        "source": {"title": "LOTUS", "link": "", "licence": "CC0", "pairs": 1, "organisms": 1},
        "pathways": [], "origins": [{"label":"terpenoid","parent":null,"structures":{"start":0,"end":1}}],
        "taxa": [], "structure_count": 1, "chunk_size": 2, "wikidata_shards": 1
    }"#,
    )
    .expect("an index without classes parses");
    assert_eq!(index.origins[0].class, None);
}

#[test]
fn an_even_split_between_terpenoid_classes_labels_the_common_family() {
    let mint = ("Q156037", "Mentha piperita");
    let records = [
        record(1, LIMONENE, "limonene", mint, MINT),
        record(
            2,
            "CC(C)CCCC(C)C1CCC2C3CC=C4CC(O)CCC4(C)C3CCC12C",
            "cholesterol",
            mint,
            MINT,
        ),
    ];
    let provenance = Provenance {
        title: "Two terpenoids".to_owned(),
        link: String::new(),
        licence: "CC0".to_owned(),
    };
    let built = build(&records, provenance, 2, None).expect("atlas builds");
    for (label, expected_lineage, expected_count) in [
        ("terpenoid", "terpenoids and steroids", 2),
        ("2 × C5", "terpenoids and steroids > monoterpenes", 1),
    ] {
        let origin = built
            .index
            .origins
            .iter()
            .find(|origin| origin.label == label)
            .expect("origin exists");
        let class = origin.class.as_ref().expect("origin has a majority class");
        assert_eq!(
            (class.lineage.as_str(), class.structures),
            (expected_lineage, expected_count)
        );
    }
}

fn pair_bytes(built: &Built) -> Vec<u8> {
    built
        .pairs
        .iter()
        .flat_map(|&structure| u32::try_from(structure).expect("index fits").to_le_bytes())
        .collect()
}

fn loaded(built: Built) -> Atlas {
    let pair_bytes = pair_bytes(&built);
    Atlas::new(built.index, &pair_bytes, built.shares, built.classes)
        .expect("built files fit together")
}

fn atlas() -> Atlas {
    loaded(built())
}

/// An atlas of limonene, water and a string that is no structure, all reported in mint.
fn atlas_with_unfiled_structures() -> Atlas {
    let mint = ("Q156037", "Mentha piperita");
    let records = [
        record(1, LIMONENE, "limonene", mint, MINT),
        record(2, "O", "water", mint, MINT),
        record(3, "not a structure", "scribble", mint, MINT),
    ];
    let provenance = Provenance {
        title: "three rows".to_owned(),
        link: String::new(),
        licence: "CC0".to_owned(),
    };
    loaded(build(&records, provenance, 3, None).expect("atlas builds"))
}

fn class(atlas: &Atlas, name: &str) -> usize {
    atlas
        .index()
        .classes
        .iter()
        .position(|class| class.name == name)
        .expect("class exists")
}

fn class_names(atlas: &Atlas, classes: impl IntoIterator<Item = usize>) -> Vec<&str> {
    classes
        .into_iter()
        .map(|class| atlas.index().classes[class].name.as_str())
        .collect()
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

/// Labels of the nodes that hold the structure named `name`, widest first.
fn lineage<'a>(built: &'a Built, name: &str) -> Vec<&'a str> {
    let structure = built
        .details
        .iter()
        .position(|detail| detail.name == name)
        .expect("the structure is in the atlas");
    built
        .index
        .origins
        .iter()
        .filter(|origin| origin.structures.contains(&structure))
        .map(|origin| origin.label.as_str())
        .collect()
}

#[test]
fn a_structure_is_filed_by_its_core_skeleton_and_then_by_its_partners() {
    let mint = ("Q156037", "Mentha piperita");
    let structures = [
        (
            "cholesteryl acetate",
            "CC(C)CCCC(C)C1CCC2C3CC=C4CC(OC(C)=O)CCC4(C)C3CCC12C",
        ),
        (
            "acetyl cinnamoyl bornanediol",
            "CC1(C)C2CC(OC(C)=O)C1(C)C(C2)OC(=O)C=Cc1ccccc1",
        ),
        (
            "diacetyl bornanediol",
            "CC1(C)C2CC(OC(C)=O)C1(C)C(C2)OC(C)=O",
        ),
        ("capsaicin", "COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O"),
        ("glucose", "OCC1OC(O)C(O)C(O)C1O"),
        ("methyl glucoside", "COC1OC(CO)C(O)C(O)C1O"),
        ("water", "O"),
        ("scribble", "not a structure"),
    ];
    let records: Vec<Record> = structures
        .into_iter()
        .zip(1..)
        .map(|((name, smiles), structure)| record(structure, smiles, name, mint, MINT))
        .collect();
    let provenance = Provenance {
        title: "eight rows".to_owned(),
        link: "https://example.org/eight-rows".to_owned(),
        licence: "CC0".to_owned(),
    };
    let built = build(&records, provenance, 4, None).expect("atlas builds");
    assert_eq!(
        lineage(&built, "cholesteryl acetate"),
        ["terpenoid", "C5", "6 × C5", "partners C2"]
    );
    assert_eq!(
        lineage(&built, "acetyl cinnamoyl bornanediol"),
        ["terpenoid", "C5", "2 × C5", "partners C2, C6C3"]
    );
    assert_eq!(
        lineage(&built, "diacetyl bornanediol"),
        ["terpenoid", "C5", "2 × C5", "partners C2"]
    );
    assert_eq!(
        lineage(&built, "capsaicin"),
        [
            "acetate + shikimate",
            "C6C1 + C2",
            "C6C1 + 5 × C2",
            "no partner"
        ]
    );
    assert_eq!(
        lineage(&built, "glucose"),
        ["carbohydrate", "sugar", "sugar", "no partner"]
    );
    assert_eq!(
        lineage(&built, "methyl glucoside"),
        [
            "carbohydrate + one-carbon",
            "sugar + C1",
            "sugar + C1",
            "no partner"
        ]
    );
    assert_eq!(lineage(&built, "water"), ["no building block"]);
    assert_eq!(lineage(&built, "scribble"), ["unreadable structure"]);
}

#[test]
fn structures_are_grouped_by_the_pathways_the_blocks_and_the_formula_of_their_core() {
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
            ("acetate + shikimate", None, 2),
            ("C6C3 + C2", Some(0), 2),
            ("C6C3 + 3 × C2", Some(1), 2),
            ("no partner", Some(2), 2),
            ("terpenoid", None, 2),
            ("C5", Some(4), 2),
            ("2 × C5", Some(5), 2),
            ("no partner", Some(6), 2),
            ("nucleotide", None, 1),
            ("purine", Some(8), 1),
            ("purine", Some(9), 1),
            ("no partner", Some(10), 1),
        ]
    );
    assert_eq!(atlas.origin_children(None), [0, 4, 8]);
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
                atlas.index().taxa[summary.node].name.clone(),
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
    let terpenoids = Filter::origin(
        atlas.index().origins[origin(&atlas, "terpenoid")]
            .structures
            .clone(),
    );
    let summaries = atlas.child_summaries(0, Some(&terpenoids));
    assert_eq!(summaries.len(), 1);
    assert_eq!(
        (
            atlas.index().taxa[summaries[0].node].name.as_str(),
            summaries[0].structures
        ),
        ("Eukaryota", 2)
    );
}

/// Label and number of structures of each summarised node of the biosynthetic hierarchy.
fn origin_counts<'a>(atlas: &'a Atlas, summaries: &[Summary]) -> Vec<(&'a str, usize)> {
    summaries
        .iter()
        .map(|summary| {
            (
                atlas.index().origins[summary.node].label.as_str(),
                summary.structures,
            )
        })
        .collect()
}

#[test]
fn origin_summaries_count_the_listed_structures_below_a_node_largest_first() {
    let atlas = atlas();
    let all = atlas.structures(None, None);
    let top = atlas.origin_summaries(None, &all);
    assert_eq!(
        origin_counts(&atlas, &top)[..2],
        [("acetate + shikimate", 2), ("terpenoid", 2)]
    );
    assert_eq!((top.len(), top[2].structures), (3, 1));
    let terpenoid_share = atlas
        .index()
        .pathways
        .iter()
        .position(|name| name == "terpenoid")
        .expect("pathway");
    assert_eq!(top[1].shares[terpenoid_share], 2 * 255);
    let citrus = atlas.structures(Some(taxon(&atlas, "Citrus")), None);
    assert_eq!(
        origin_counts(&atlas, &atlas.origin_summaries(None, &citrus)),
        [("acetate + shikimate", 1), ("terpenoid", 1)]
    );
    let terpenoid = origin(&atlas, "terpenoid");
    assert_eq!(
        origin_counts(&atlas, &atlas.origin_summaries(Some(terpenoid), &all)),
        [("C5", 2)]
    );
    assert_eq!(atlas.origin_summaries(Some(terpenoid), &[]), Vec::new());
    let region = atlas.structures(None, Some(&Filter::region(vec![2, 0])));
    let inside: Vec<usize> = atlas
        .origin_children(None)
        .iter()
        .map(|&node| {
            region
                .iter()
                .filter(|structure| atlas.index().origins[node].structures.contains(structure))
                .count()
        })
        .filter(|&count| count > 0)
        .collect();
    let mut counted: Vec<usize> = atlas
        .origin_summaries(None, &region)
        .iter()
        .map(|summary| summary.structures)
        .collect();
    counted.sort_unstable();
    let mut expected = inside;
    expected.sort_unstable();
    assert_eq!((region.as_slice(), counted), ([0, 2].as_slice(), expected));
}

#[test]
fn the_listed_structures_of_a_node_are_a_run_of_the_list_and_their_shares_add_up() {
    let atlas = atlas();
    let all = atlas.structures(None, None);
    let terpenoid = origin(&atlas, "terpenoid");
    let range = atlas.index().origins[terpenoid].structures.clone();
    assert_eq!(atlas.within(None, &all), all);
    assert_eq!(
        atlas.within(Some(terpenoid), &all),
        range.clone().collect::<Vec<_>>()
    );
    let region = [range.start, usize::MAX];
    assert_eq!(atlas.within(Some(terpenoid), &region), [range.start]);
    assert_eq!(atlas.share_sums(&[]), [0; 7]);
    let sums = atlas.share_sums(atlas.within(Some(terpenoid), &all));
    assert_eq!(sums.iter().sum::<usize>(), 2 * 255);
}

#[test]
fn the_lineage_of_an_origin_runs_from_its_pathways_down_to_it() {
    let atlas = atlas();
    let labels: Vec<&str> = atlas
        .origin_lineage(origin(&atlas, "2 × C5"))
        .into_iter()
        .map(|node| atlas.index().origins[node].label.as_str())
        .collect();
    assert_eq!(labels, ["terpenoid", "C5", "2 × C5"]);
}

#[test]
fn family_summaries_count_the_families_below_a_taxon_largest_first() {
    let atlas = atlas();
    let counts = |summaries: Vec<Summary>| -> Vec<(String, usize)> {
        summaries
            .iter()
            .map(|summary| {
                (
                    atlas.index().taxa[summary.node].name.clone(),
                    summary.structures,
                )
            })
            .collect()
    };
    assert_eq!(
        counts(atlas.family_summaries(0, None)),
        [("Lamiaceae".to_owned(), 3), ("Rutaceae".to_owned(), 2)]
    );
    let terpenoids = Filter::origin(
        atlas.index().origins[origin(&atlas, "terpenoid")]
            .structures
            .clone(),
    );
    assert_eq!(
        counts(atlas.family_summaries(taxon(&atlas, "Magnoliopsida"), Some(&terpenoids))),
        [("Lamiaceae".to_owned(), 2), ("Rutaceae".to_owned(), 1)]
    );
    assert_eq!(
        atlas.family_summaries(taxon(&atlas, "Mentha"), None),
        Vec::new()
    );
    assert_eq!(
        atlas.family_summaries(taxon(&atlas, "Rutaceae"), None),
        Vec::new()
    );
}

#[test]
fn every_class_is_in_the_index_in_the_order_of_the_book_and_a_structure_is_filed_under_one() {
    let atlas = atlas();
    let index = atlas.index();
    assert_eq!(
        class_names(&atlas, 0..index.classes.len()),
        biosynthesizer::Class::ALL
            .iter()
            .map(|class| class.name())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        class_names(&atlas, atlas.class_children(None).iter().copied()),
        [
            "fatty acids and polyketides",
            "aromatic amino acids and phenylpropanoids",
            "terpenoids and steroids",
            "alkaloids",
            "peptides, proteins and other amino acid derivatives",
            "carbohydrates",
        ]
    );
    let flavonoids = class(&atlas, "flavonoids and stilbenes");
    assert_eq!(
        class_names(&atlas, atlas.class_lineage(flavonoids)),
        [
            "aromatic amino acids and phenylpropanoids",
            "aromatic polyketides with a shikimate starter",
            "flavonoids and stilbenes",
        ]
    );
    assert_eq!(
        class_names(
            &atlas,
            atlas
                .class_children(Some(class(&atlas, "phenylpropanoids")))
                .iter()
                .copied()
        ),
        [
            "cinnamic acids and esters",
            "lignans",
            "phenylpropenes",
            "coumarins"
        ]
    );
    assert_eq!(atlas.class_children(Some(flavonoids)), [0_usize; 0]);
    let filed: Vec<&str> = (0..index.structure_count)
        .map(|structure| {
            let class = atlas
                .class_of(structure)
                .expect("the structure has a class");
            index.classes[class].name.as_str()
        })
        .collect();
    assert_eq!(
        filed,
        [
            "flavonoids and stilbenes",
            "flavonoids and stilbenes",
            "monoterpenes",
            "monoterpenes",
            "purine alkaloids",
        ]
    );
}

#[test]
fn class_summaries_count_every_class_with_the_classes_below_it_and_keep_the_empty_ones() {
    let atlas = atlas();
    let all = atlas.structures(None, None);
    let summaries = atlas.class_summaries(&all);
    assert_eq!(
        summaries
            .iter()
            .map(|summary| summary.node)
            .collect::<Vec<_>>(),
        (0..atlas.index().classes.len()).collect::<Vec<_>>()
    );
    let counted = |summaries: &[Summary], name: &str| summaries[class(&atlas, name)].structures;
    let names = [
        "aromatic amino acids and phenylpropanoids",
        "aromatic polyketides with a shikimate starter",
        "flavonoids and stilbenes",
        "lignans",
        "terpenoids and steroids",
        "monoterpenes",
        "alkaloids",
        "purine alkaloids",
    ];
    assert_eq!(
        names.map(|name| counted(&summaries, name)),
        [2, 2, 2, 0, 2, 2, 1, 1]
    );
    let chapters: usize = atlas
        .class_children(None)
        .iter()
        .map(|&chapter| summaries[chapter].structures)
        .sum();
    assert_eq!(chapters, all.len());
    for summary in &summaries {
        assert_eq!(
            atlas.class_filter(summary.node, None).len(),
            summary.structures,
            "{}",
            atlas.index().classes[summary.node].name
        );
    }
    let terpenoid = atlas
        .index()
        .pathways
        .iter()
        .position(|name| name == "terpenoid")
        .expect("pathway");
    assert_eq!(
        summaries[class(&atlas, "terpenoids and steroids")].shares[terpenoid],
        2 * 255
    );
    assert_eq!(summaries[class(&atlas, "lignans")].shares, [0; 7]);

    let citrus = atlas.structures(Some(taxon(&atlas, "Citrus")), None);
    let in_citrus = atlas.class_summaries(&citrus);
    assert_eq!(
        names.map(|name| counted(&in_citrus, name)),
        [1, 1, 1, 0, 1, 1, 0, 0]
    );
    assert!(
        atlas
            .class_summaries(&[])
            .iter()
            .all(|summary| summary.structures == 0)
    );
}

#[test]
fn a_structure_without_a_class_is_counted_under_no_class() {
    let atlas = atlas_with_unfiled_structures();
    let filed: Vec<Option<&str>> = (0..3)
        .map(|structure| {
            atlas
                .class_of(structure)
                .map(|class| atlas.index().classes[class].name.as_str())
        })
        .collect();
    assert_eq!(
        filed.iter().flatten().copied().collect::<Vec<_>>(),
        ["monoterpenes"]
    );
    assert_eq!(filed.iter().filter(|class| class.is_none()).count(), 2);
    let all = atlas.structures(None, None);
    let chapters: usize = atlas
        .class_children(None)
        .iter()
        .map(|&chapter| atlas.class_summaries(&all)[chapter].structures)
        .sum();
    assert_eq!((all.len(), chapters), (3, 1));
}

#[test]
fn a_class_filter_keeps_the_structures_of_a_class_among_those_another_filter_keeps() {
    let atlas = atlas();
    let terpenoids = class(&atlas, "terpenoids and steroids");
    let flavonoids = class(&atlas, "flavonoids and stilbenes");
    let kept = |filter: &Filter| filter.iter().collect::<Vec<_>>();
    assert_eq!(kept(&atlas.class_filter(terpenoids, None)), [2, 3]);
    assert_eq!(
        atlas.structures(
            Some(taxon(&atlas, "Citrus")),
            Some(&atlas.class_filter(terpenoids, None))
        ),
        [2]
    );
    let flavonoid_formula = Filter::origin(
        atlas.index().origins[origin(&atlas, "C6C3 + 3 × C2")]
            .structures
            .clone(),
    );
    assert_eq!(
        kept(&atlas.class_filter(flavonoids, Some(&flavonoid_formula))),
        [0, 1]
    );
    assert!(
        atlas
            .class_filter(terpenoids, Some(&flavonoid_formula))
            .is_empty()
    );
    let region = Filter::region(vec![3, 0, 9]);
    assert_eq!(kept(&atlas.class_filter(terpenoids, Some(&region))), [3]);
    assert_eq!(
        atlas
            .taxon_summary(0, Some(&atlas.class_filter(terpenoids, None)))
            .structures,
        2
    );
    assert_eq!(
        atlas
            .family_summaries(0, Some(&atlas.class_filter(flavonoids, None)))
            .iter()
            .map(|summary| (
                atlas.index().taxa[summary.node].name.as_str(),
                summary.structures
            ))
            .collect::<Vec<_>>(),
        [("Lamiaceae", 1), ("Rutaceae", 1)]
    );
}

#[test]
fn formula_summaries_list_the_formulas_below_a_node_and_the_partners_below_a_formula() {
    let atlas = atlas();
    let all = atlas.structures(None, None);
    assert_eq!(
        origin_counts(&atlas, &atlas.formula_summaries(None, &all)),
        [("2 × C5", 2), ("C6C3 + 3 × C2", 2), ("purine", 1)]
    );
    let formula = atlas.formula_summaries(None, &all)[0].node;
    assert_eq!(
        origin_counts(
            &atlas,
            &atlas.formula_summaries(Some(origin(&atlas, "terpenoid")), &all)
        ),
        [("2 × C5", 2)]
    );
    assert_eq!(
        origin_counts(
            &atlas,
            &atlas.formula_summaries(Some(origin(&atlas, "C5")), &all)
        ),
        [("2 × C5", 2)]
    );
    let partners = atlas.formula_summaries(Some(formula), &all);
    assert_eq!(origin_counts(&atlas, &partners), [("no partner", 2)]);
    assert_eq!(
        atlas.formula_summaries(Some(partners[0].node), &all),
        Vec::new()
    );
    let citrus = atlas.structures(Some(taxon(&atlas, "Citrus")), None);
    assert_eq!(
        origin_counts(&atlas, &atlas.formula_summaries(None, &citrus)),
        [("2 × C5", 1), ("C6C3 + 3 × C2", 1)]
    );
    let flavonoids = atlas.structures(
        None,
        Some(&atlas.class_filter(class(&atlas, "flavonoids and stilbenes"), None)),
    );
    assert_eq!(
        origin_counts(&atlas, &atlas.formula_summaries(None, &flavonoids)),
        [("C6C3 + 3 × C2", 2)]
    );
}

#[test]
fn a_node_above_the_formulas_with_nothing_below_it_is_listed_with_the_formulas() {
    let atlas = atlas_with_unfiled_structures();
    let all = atlas.structures(None, None);
    assert_eq!(
        origin_counts(&atlas, &atlas.formula_summaries(None, &all)),
        [
            ("2 × C5", 1),
            ("no building block", 1),
            ("unreadable structure", 1)
        ]
    );
}

#[test]
fn a_class_file_that_does_not_fit_the_index_is_refused() {
    let built = built();
    let pair_bytes = pair_bytes(&built);
    let load = |index: Index, classes: Vec<u8>| {
        Atlas::new(index, &pair_bytes, built.shares.clone(), classes)
    };
    assert!(matches!(
        load(built.index.clone(), built.classes[..4].to_vec()),
        Err(AtlasError::ClassLength {
            found: 4,
            expected: 5
        })
    ));
    let count = built.index.classes.len();
    let mut unknown = built.classes.clone();
    unknown[2] = 200;
    assert!(matches!(
        load(built.index.clone(), unknown),
        Err(AtlasError::UnknownClass { structure: 2, class: 200, count: found }) if found == count
    ));
    let mut unfiled = built.classes.clone();
    unfiled[2] = u8::MAX;
    assert_eq!(
        load(built.index.clone(), unfiled)
            .expect("a structure may have no class")
            .class_of(2),
        None
    );
    let mut index = built.index.clone();
    index.classes[0].parent = Some(3);
    assert!(matches!(
        load(index, built.classes.clone()),
        Err(AtlasError::Class(0))
    ));
}

#[test]
fn the_written_class_file_reads_back_as_the_class_of_each_structure() {
    let directory = scratch("classes");
    let built = built();
    write(&built, &directory).unwrap();
    let index: Index =
        serde_json::from_slice(&fs::read(directory.join("index.json")).unwrap()).unwrap();
    let atlas = Atlas::new(
        index,
        &fs::read(directory.join("pairs.bin")).unwrap(),
        fs::read(directory.join("shares.bin")).unwrap(),
        fs::read(directory.join("classes.bin")).unwrap(),
    )
    .expect("written files fit together");
    assert_eq!(
        class_names(
            &atlas,
            (0..5).filter_map(|structure| atlas.class_of(structure))
        ),
        [
            "flavonoids and stilbenes",
            "flavonoids and stilbenes",
            "monoterpenes",
            "monoterpenes",
            "purine alkaloids",
        ]
    );
    fs::remove_dir_all(directory).unwrap();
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
fn an_organism_is_found_by_its_wikidata_item_and_nothing_else_is() {
    let atlas = atlas();
    let mint = atlas.organism("Q156037").expect("mint is in the atlas");
    assert_eq!(atlas.index().taxa[mint].name, "Mentha piperita");
    assert_eq!(
        names(&atlas, atlas.organism("Q999")),
        ["Unknownus mysticus"]
    );
    for identifier in ["Q1", "Mentha piperita", "", "Q156037 "] {
        assert_eq!(atlas.organism(identifier), None, "{identifier:?}");
    }
}

#[test]
fn structures_are_listed_under_both_filters() {
    let atlas = atlas();
    let flavonoids = Filter::origin(
        atlas.index().origins[origin(&atlas, "C6C3 + 3 × C2")]
            .structures
            .clone(),
    );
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
