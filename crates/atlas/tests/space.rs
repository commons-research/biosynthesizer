//! Lays out the compounds Dewick names and checks the positions and the spanning forest.

use std::{fs, path::PathBuf, sync::LazyLock};

use biosynthesizer_atlas::{
    build::{Record, place, write_space},
    space::{Space, lay_out},
};

const CASES: &str = include_str!("../../../tests/classes.tsv");

fn structures() -> Vec<&'static str> {
    CASES
        .lines()
        .skip(1)
        .map(|line| {
            line.split('\t')
                .nth(1)
                .expect("a row holds a SMILES string")
        })
        .collect()
}

static LAID_OUT: LazyLock<Space> = LazyLock::new(|| lay_out(&structures()));

/// Finds the tree a structure belongs to, shortening the path it walked.
fn tree_of(parent: &mut [usize], mut structure: usize) -> usize {
    while parent[structure] != structure {
        parent[structure] = parent[parent[structure]];
        structure = parent[structure];
    }
    structure
}

#[test]
fn every_structure_is_placed_inside_the_unit_square() {
    assert_eq!(LAID_OUT.positions.len(), structures().len());
    for (structure, position) in LAID_OUT.positions.iter().enumerate() {
        let [x, y] = position.unwrap_or_else(|| panic!("structure {structure} has no position"));
        assert!(
            (-0.5..=0.5).contains(&x) && (-0.5..=0.5).contains(&y),
            "structure {structure} lies at {x}, {y}"
        );
    }
}

#[test]
fn the_branches_form_a_forest_that_reaches_most_structures() {
    let count = LAID_OUT.positions.len();
    let mut parent: Vec<usize> = (0..count).collect();
    for &[left, right] in &LAID_OUT.edges {
        let (left, right) = (tree_of(&mut parent, left), tree_of(&mut parent, right));
        assert_ne!(left, right, "a branch closes a cycle");
        parent[left] = right;
    }
    let mut sizes = vec![0_usize; count];
    for structure in 0..count {
        let tree = tree_of(&mut parent, structure);
        sizes[tree] += 1;
    }
    let largest = sizes.into_iter().max().unwrap_or_default();
    assert!(
        largest * 10 >= count * 9,
        "the largest tree holds {largest} of {count} structures"
    );
}

#[test]
fn the_same_structures_get_the_same_positions_on_every_run() {
    assert_eq!(lay_out(&structures()), *LAID_OUT);
}

#[test]
fn a_structure_keeps_close_to_its_homologue() {
    let structures = structures();
    let position_of = |wanted: &str| {
        let structure = structures
            .iter()
            .position(|&smiles| smiles == wanted)
            .expect("the compound is in the table");
        LAID_OUT.positions[structure].expect("the compound is placed")
    };
    let distance = |left: [f32; 2], right: [f32; 2]| (left[0] - right[0]).hypot(left[1] - right[1]);
    let palmitic = position_of("CCCCCCCCCCCCCCCC(=O)O");
    let stearic = position_of("CCCCCCCCCCCCCCCCCC(=O)O");
    let caffeine = position_of("CN1C=NC2=C1C(=O)N(C(=O)N2C)C");
    assert!(distance(palmitic, stearic) * 5.0 < distance(palmitic, caffeine));
}

#[test]
fn an_unreadable_structure_has_no_position_and_no_branch() {
    let mut structures = structures();
    structures.truncate(60);
    structures.insert(7, "not a structure");
    let space = lay_out(&structures);
    assert_eq!(space.positions.len(), 61);
    assert_eq!(space.positions[7], None);
    assert_eq!(space.positions.iter().flatten().count(), 60);
    assert!(space.edges.iter().all(|branch| !branch.contains(&7)));
}

#[test]
fn no_structure_gives_an_empty_space() {
    assert_eq!(
        lay_out::<&str>(&[]),
        Space {
            positions: Vec::new(),
            edges: Vec::new(),
        }
    );
}

fn record(structure: u32, smiles: &str) -> Record {
    Record {
        structure: format!("http://www.wikidata.org/entity/Q{structure}"),
        smiles: smiles.to_owned(),
        name: String::new(),
        organism: "http://www.wikidata.org/entity/Q156037".to_owned(),
        organism_name: "Mentha piperita".to_owned(),
        lineage: Default::default(),
    }
}

/// A directory of its own under the temporary directory of the system, emptied first.
fn scratch(name: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!(
        "biosynthesizer-atlas-space-{name}-{}",
        std::process::id()
    ));
    if directory.exists() {
        fs::remove_dir_all(&directory).expect("scratch directory can be emptied");
    }
    directory
}

#[test]
fn the_files_name_each_structure_once_by_its_identifier() {
    let records: Vec<Record> = structures()
        .into_iter()
        .take(40)
        .zip(1..)
        .flat_map(|(smiles, structure)| [record(structure, smiles), record(structure, smiles)])
        .chain([record(900, "not a structure")])
        .collect();
    let placed = place(&records);
    let directory = scratch("files");
    write_space(&placed, &directory).expect("the files can be written");

    let positions = fs::read_to_string(directory.join("positions.tsv")).expect("positions exist");
    let mut rows = positions.lines();
    assert_eq!(rows.next(), Some("structure\tx\ty"));
    let mut named: Vec<u32> = rows
        .map(|row| {
            let fields: Vec<&str> = row.split('\t').collect();
            let [structure, x, y] = fields[..] else {
                panic!("row `{row}` does not hold three fields");
            };
            assert!(x.parse::<f32>().is_ok_and(f32::is_finite), "{row}");
            assert!(y.parse::<f32>().is_ok_and(f32::is_finite), "{row}");
            structure
                .strip_prefix('Q')
                .and_then(|number| number.parse().ok())
                .unwrap_or_else(|| panic!("`{structure}` is not an identifier"))
        })
        .collect();
    named.sort_unstable();
    assert_eq!(named, (1..=40).collect::<Vec<u32>>());

    let edges = fs::read_to_string(directory.join("edges.tsv")).expect("edges exist");
    let mut rows = edges.lines();
    assert_eq!(rows.next(), Some("structure\tneighbour"));
    let branches: Vec<&str> = rows.collect();
    assert_eq!(branches.len(), placed.space.edges.len());
    assert!(branches.iter().all(|row| {
        row.split('\t')
            .all(|structure| structure.starts_with('Q') && structure != "Q900")
    }));
    fs::remove_dir_all(directory).expect("scratch directory can be removed");
}
