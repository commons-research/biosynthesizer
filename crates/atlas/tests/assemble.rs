//! Assembles small sets of query answers and checks which structure, name and lineage each pair gets.

use std::{fs, path::PathBuf};

use biosynthesizer_atlas::{
    assemble::{Answers, Lineage, assemble, read_answers},
    build::{Record, read_lotus, write_lotus},
};

const MINT: &str = "http://www.wikidata.org/entity/Q156037";
const GRAPEFRUIT: &str = "http://www.wikidata.org/entity/Q21552830";
const LIMONENE: &str = "http://www.wikidata.org/entity/Q278809";
const MENTHOL: &str = "http://www.wikidata.org/entity/Q407418";
const MINT_LINEAGE: [&str; 7] = [
    "Eukaryota",
    "Archaeplastida",
    "Streptophyta",
    "Magnoliopsida",
    "Lamiales",
    "Lamiaceae",
    "Mentha",
];

fn rows(rows: &[(&str, &str)]) -> Vec<(String, String)> {
    rows.iter()
        .map(|&(subject, value)| (subject.to_owned(), value.to_owned()))
        .collect()
}

fn lineage(organism_name: &str, identifier: &str, ranks: [&str; 7]) -> Lineage {
    Lineage {
        organism_name: organism_name.to_owned(),
        identifier: identifier.to_owned(),
        ranks: ranks.map(str::to_owned),
    }
}

fn mint_answers() -> Answers {
    Answers {
        pairs: rows(&[(MENTHOL, MINT), (LIMONENE, MINT)]),
        isomeric_smiles: rows(&[(MENTHOL, "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O")]),
        canonical_smiles: rows(&[
            (MENTHOL, "CC(C)C1CCC(C)CC1O"),
            (LIMONENE, "CC1=CCC(CC1)C(C)=C"),
        ]),
        labels: rows(&[(MENTHOL, "menthol")]),
        taxon_names: rows(&[(MINT, "Mentha piperita")]),
        taxon_identifiers: rows(&[(MINT, "872588")]),
        lineages: vec![lineage("Mentha piperita", "872588", MINT_LINEAGE)],
    }
}

/// A directory of its own under the temporary directory of the system, emptied first.
fn scratch(name: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!(
        "biosynthesizer-atlas-{}-{name}",
        std::process::id()
    ));
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("scratch directory can be emptied");
    }
    fs::create_dir_all(&directory).expect("scratch directory can be created");
    directory
}

#[test]
fn isomeric_smiles_wins_and_canonical_smiles_fills_in() {
    let assembled = assemble(&mint_answers());
    assert_eq!(
        assembled.records,
        [
            Record {
                structure: LIMONENE.to_owned(),
                smiles: "CC1=CCC(CC1)C(C)=C".to_owned(),
                name: String::new(),
                organism: MINT.to_owned(),
                organism_name: "Mentha piperita".to_owned(),
                lineage: MINT_LINEAGE.map(str::to_owned),
            },
            Record {
                structure: MENTHOL.to_owned(),
                smiles: "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O".to_owned(),
                name: "menthol".to_owned(),
                organism: MINT.to_owned(),
                organism_name: "Mentha piperita".to_owned(),
                lineage: MINT_LINEAGE.map(str::to_owned),
            },
        ]
    );
    assert_eq!(assembled.pairs_without_smiles, 0);
    assert_eq!(assembled.pairs_without_taxon_name, 0);
    assert_eq!(assembled.organisms_without_lineage, 0);
}

#[test]
fn pair_without_smiles_or_without_taxon_name_is_left_out_and_counted() {
    let mut answers = mint_answers();
    answers.pairs = rows(&[
        (MENTHOL, MINT),
        ("http://www.wikidata.org/entity/Q1", MINT),
        (MENTHOL, "http://www.wikidata.org/entity/Q2"),
        (LIMONENE, "http://www.wikidata.org/entity/Q2"),
    ]);
    let assembled = assemble(&answers);
    let kept: Vec<(&str, &str)> = assembled
        .records
        .iter()
        .map(|record| (record.structure.as_str(), record.organism.as_str()))
        .collect();
    assert_eq!(kept, [(MENTHOL, MINT)]);
    assert_eq!(assembled.pairs_without_smiles, 1);
    assert_eq!(assembled.pairs_without_taxon_name, 2);
}

#[test]
fn organism_absent_from_the_lineage_table_has_no_lineage_and_is_counted_once() {
    let mut answers = mint_answers();
    answers.pairs = rows(&[
        (MENTHOL, GRAPEFRUIT),
        (LIMONENE, GRAPEFRUIT),
        (MENTHOL, MINT),
    ]);
    answers.taxon_names = rows(&[(MINT, "Mentha piperita"), (GRAPEFRUIT, "Citrus paradisi")]);
    let assembled = assemble(&answers);
    let lineages: Vec<(&str, bool)> = assembled
        .records
        .iter()
        .map(|record| {
            (
                record.organism_name.as_str(),
                record.lineage.iter().all(String::is_empty),
            )
        })
        .collect();
    assert_eq!(
        lineages,
        [
            ("Citrus paradisi", true),
            ("Mentha piperita", false),
            ("Citrus paradisi", true),
        ]
    );
    assert_eq!(assembled.organisms_without_lineage, 1);
}

/// Two organisms share the genus name Ficus, a fig tree and a sea snail.
#[test]
fn organism_with_an_identifier_takes_the_lineage_of_that_identifier_among_homonyms() {
    const FIG: &str = "http://www.wikidata.org/entity/Q3";
    const SNAIL: &str = "http://www.wikidata.org/entity/Q4";
    const UNIDENTIFIED: &str = "http://www.wikidata.org/entity/Q5";
    const ELSEWHERE: &str = "http://www.wikidata.org/entity/Q6";
    let plant = [
        "Eukaryota",
        "Archaeplastida",
        "Streptophyta",
        "Magnoliopsida",
        "Rosales",
        "Moraceae",
        "Ficus",
    ];
    let animal = [
        "Eukaryota",
        "Metazoa",
        "Mollusca",
        "Gastropoda",
        "",
        "Ficidae",
        "Ficus",
    ];
    let mut answers = mint_answers();
    answers.pairs = rows(&[
        (MENTHOL, FIG),
        (MENTHOL, SNAIL),
        (MENTHOL, UNIDENTIFIED),
        (MENTHOL, ELSEWHERE),
    ]);
    answers.taxon_names = rows(&[
        (FIG, "Ficus"),
        (SNAIL, "Ficus"),
        (UNIDENTIFIED, "Ficus"),
        (ELSEWHERE, "Ficus"),
    ]);
    answers.taxon_identifiers =
        rows(&[(FIG, "20"), (SNAIL, "7"), (SNAIL, "30"), (ELSEWHERE, "99")]);
    answers.lineages = vec![
        lineage("Ficus", "30", animal),
        lineage("Ficus", "20", plant),
    ];
    let assembled = assemble(&answers);
    let kingdoms: Vec<(&str, &str)> = assembled
        .records
        .iter()
        .map(|record| (record.organism.as_str(), record.lineage[1].as_str()))
        .collect();
    assert_eq!(
        kingdoms,
        [
            (FIG, "Archaeplastida"),
            (SNAIL, "Metazoa"),
            (UNIDENTIFIED, "Archaeplastida"),
            (ELSEWHERE, ""),
        ],
        "an organism without identifier takes the row of its name with the smallest identifier, \
         and an organism whose identifier the table lacks stays unplaced"
    );
    assert_eq!(assembled.organisms_without_lineage, 1);
}

#[test]
fn choice_among_several_values_does_not_depend_on_their_order() {
    let mut forward = mint_answers();
    forward.isomeric_smiles = rows(&[
        (MENTHOL, "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"),
        (MENTHOL, "C[C@@H]1CC[C@H](C(C)C)[C@@H](O)C1"),
    ]);
    forward.labels = rows(&[(MENTHOL, "menthol"), (MENTHOL, "(-)-menthol")]);
    let mut backward = forward.clone();
    backward.isomeric_smiles.reverse();
    backward.labels.reverse();
    backward.pairs.reverse();
    assert_eq!(assemble(&forward), assemble(&backward));
}

#[test]
fn table_keeps_bond_directions_and_punctuation_of_names() {
    let directory = scratch("table");
    let records = [Record {
        structure: "http://www.wikidata.org/entity/Q104253439".to_owned(),
        smiles: r"O=S(=O)(O)O/N=C(\Cc1ccccc1)SC1OC(CO)C(O)C(O)C1O".to_owned(),
        name: r#"3',4"-di-O-methyl, "so called""#.to_owned(),
        organism: MINT.to_owned(),
        organism_name: "Mentha piperita".to_owned(),
        lineage: [
            "Eukaryota",
            "",
            "Streptophyta",
            "",
            "",
            "Lamiaceae",
            "Mentha",
        ]
        .map(str::to_owned),
    }];
    for file in ["pairs.csv", "pairs.csv.gz"] {
        let path = directory.join(file);
        write_lotus(&records, &path).expect("table can be written");
        assert_eq!(read_lotus(&path).expect("table can be read"), records);
    }
    fs::remove_dir_all(directory).expect("scratch directory can be removed");
}

#[test]
fn answers_are_read_from_the_files_the_queries_are_named_after() {
    let directory = scratch("answers");
    let write = |file: &str, content: &str| {
        fs::write(directory.join(file), content).expect("answer file can be written");
    };
    write("pairs.csv", &format!("compound,taxon\n{MENTHOL},{MINT}\n"));
    write(
        "smiles_isomeric.csv",
        &format!("compound,smiles\n{MENTHOL},CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O\n"),
    );
    write(
        "smiles_canonical.csv",
        &format!("compound,smiles\n{MENTHOL},CC(C)C1CCC(C)CC1O\n"),
    );
    write(
        "compound_label.csv",
        &format!("compound,label\n{MENTHOL},\"menthol, natural\"\n"),
    );
    write(
        "taxon_name.csv",
        &format!("taxon,name\n{MINT},Mentha piperita\n"),
    );
    write("taxon_ott.csv", &format!("taxon,ott\n{MINT},1\n"));
    write(
        "ott.tsv",
        "organism_name\torganism_taxonomy_ottid\torganism_taxonomy_01domain\torganism_taxonomy_02kingdom\torganism_taxonomy_03phylum\torganism_taxonomy_04class\torganism_taxonomy_05order\torganism_taxonomy_06family\torganism_taxonomy_07tribe\torganism_taxonomy_08genus\torganism_taxonomy_09species\torganism_taxonomy_10varietas\n\
         Mentha piperita\t1\tEukaryota\tArchaeplastida\tStreptophyta\tMagnoliopsida\tLamiales\tLamiaceae\tnotClassified\tMentha\tMentha piperita\tnotClassified\n\
         Biota\t0\tBiota\tnotClassified\tnotClassified\tnotClassified\tnotClassified\tnotClassified\tnotClassified\tnotClassified\tnotClassified\tnotClassified\n",
    );
    let answers = read_answers(&directory).expect("answers can be read");
    assert_eq!(answers.pairs, rows(&[(MENTHOL, MINT)]));
    assert_eq!(answers.labels, rows(&[(MENTHOL, "menthol, natural")]));
    assert_eq!(answers.taxon_identifiers, rows(&[(MINT, "1")]));
    assert_eq!(
        answers.lineages,
        [
            lineage("Mentha piperita", "1", MINT_LINEAGE),
            lineage("Biota", "0", ["Biota", "", "", "", "", "", ""]),
        ],
        "ranks the lineage table marks as unclassified are empty"
    );
    assert_eq!(
        assemble(&answers).records[0].lineage,
        MINT_LINEAGE.map(str::to_owned)
    );
    fs::remove_dir_all(directory).expect("scratch directory can be removed");
}
