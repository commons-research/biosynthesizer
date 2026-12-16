//! Skeletal formula and highlight contract tests.

use biosynthesizer_depict::{HighlightGroup, centroid, depict, render_svg};
use roxmltree::{Document, Node};

#[test]
fn highlights_cover_induced_bonds_and_expose_atom_ids() {
    let depiction = depict("CCO").expect("ethanol");
    let group = HighlightGroup {
        atoms: &[1, 0, 1],
        class: "acetate",
        label: Some("C2"),
    };
    let center = centroid(&depiction, &group).expect("nonempty group");
    let first = depiction.atoms()[0].position;
    let second = depiction.atoms()[1].position;
    assert!((center.x - first.x.midpoint(second.x)).abs() < 1e-10);
    assert!((center.y - first.y.midpoint(second.y)).abs() < 1e-10);
    let svg = render_svg(&depiction, &[group]);
    let document = Document::parse(&svg).expect("well-formed SVG");
    let root = document.root_element();
    assert!(root.has_tag_name(("http://www.w3.org/2000/svg", "svg")));
    assert!(root.attribute("viewBox").is_some());
    assert!(root.attribute("width").is_none());
    assert!(root.attribute("height").is_none());
    assert_eq!(
        root.descendants()
            .filter(|node| is_class(*node, "line", "halo acetate"))
            .count(),
        1
    );
    let atoms: Vec<_> = root
        .descendants()
        .filter(|node| is_class(*node, "circle", "halo acetate"))
        .map(|node| node.attribute("data-atom"))
        .collect();
    assert_eq!(atoms, [Some("0"), Some("1")]);
    assert!(root.descendants().all(|node| node.text() != Some("C2")));
}

#[test]
fn plain_skeleton_shows_hydrogens_and_charge() {
    let depiction = depict("C[NH2+]C").expect("dimethylammonium");
    let svg = render_svg(&depiction, &[]);
    let document = Document::parse(&svg).expect("well-formed SVG");
    let elements = || document.descendants().filter(Node::is_element);
    assert_eq!(
        elements()
            .filter(|node| is_class(*node, "line", "bond"))
            .count(),
        2
    );
    assert!(elements().all(|node| {
        !node
            .attribute("class")
            .is_some_and(|class| class.contains("halo"))
    }));
    let label = elements()
        .find(|node| is_class(*node, "text", "atom-label"))
        .expect("nitrogen label");
    assert_eq!(label.attribute("fill"), Some("currentColor"));
    assert!(label.descendants().any(|node| node.attribute("baseline-shift") == Some("sub") && node.text() == Some("2")));
    assert!(
        label
            .descendants()
            .any(|node| node.attribute("baseline-shift") == Some("super")
                && node.text() == Some("+"))
    );
}

#[test]
fn class_data_cannot_insert_attributes_or_elements() {
    let depiction = depict("O").expect("water");
    let class = "chosen\"<&";
    let svg = render_svg(
        &depiction,
        &[HighlightGroup {
            atoms: &[0],
            class,
            label: None,
        }],
    );
    let document = Document::parse(&svg).expect("well-formed SVG");
    let disc = document
        .descendants()
        .find(|node| node.has_tag_name("circle"))
        .expect("halo disc");
    assert_eq!(disc.attribute("class"), Some("halo chosen\"<&"));
}

#[test]
fn terminal_hydrogen_faces_away_from_the_bond() {
    for (smiles, oxygen, carbon) in [("OC", 0, 1), ("CO", 1, 0)] {
        let depiction = depict(smiles).expect("methanol");
        let svg = render_svg(&depiction, &[]);
        let document = Document::parse(&svg).expect("well-formed SVG");
        let label = document
            .descendants()
            .find(|node| is_class(*node, "text", "atom-label"))
            .expect("oxygen label");
        let hydrogen_left =
            depiction.atoms()[carbon].position.x > depiction.atoms()[oxygen].position.x;
        assert_eq!(label.text(), Some(if hydrogen_left { "HO" } else { "OH" }));
    }
}

#[test]
fn aromatic_strokes_are_inside_the_ring_and_dashed() {
    let depiction = depict("c1ccccc1").expect("benzene");
    let svg = render_svg(&depiction, &[]);
    let document = Document::parse(&svg).expect("well-formed SVG");
    let center_x = depiction
        .atoms()
        .iter()
        .map(|atom| atom.position.x)
        .sum::<f64>()
        / 6.0;
    let center_y = depiction
        .atoms()
        .iter()
        .map(|atom| atom.position.y)
        .sum::<f64>()
        / 6.0;
    let distance = |node: Node<'_, '_>| {
        let value = |attribute| {
            node.attribute(attribute)
                .expect("line coordinate")
                .parse::<f64>()
                .expect("number")
        };
        (value("x1").midpoint(value("x2")) - center_x)
            .hypot(value("y1").midpoint(value("y2")) - center_y)
    };
    let lines: Vec<_> = document
        .descendants()
        .filter(|node| is_class(*node, "line", "bond"))
        .collect();
    assert_eq!(lines.len(), 12);
    for strokes in lines.as_chunks::<2>().0 {
        assert!(strokes[0].attribute("stroke-dasharray").is_none());
        assert!(strokes[1].attribute("stroke-dasharray").is_some());
        assert!(distance(strokes[1]) < distance(strokes[0]));
    }
}

fn is_class(node: Node<'_, '_>, tag: &str, class: &str) -> bool {
    node.has_tag_name(tag) && node.attribute("class") == Some(class)
}
