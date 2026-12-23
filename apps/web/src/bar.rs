//! Stacked bars that show how carbons divide among pathways.

use dioxus::prelude::*;

const PATHWAYS: [&str; 7] = [
    "acetate",
    "shikimate",
    "terpenoid",
    "amino acid",
    "carbohydrate",
    "nucleotide",
    "one-carbon",
];

/// One coloured part of a bar.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Segment {
    /// Pathway name, which also selects the colour.
    pub(crate) pathway: String,
    /// Size relative to the other segments.
    pub(crate) weight: usize,
}

/// Style class that carries the colour of a pathway.
pub(crate) fn pathway_class(pathway: &str) -> String {
    pathway.replace(' ', "-")
}

/// A bar divided in proportion to the segment weights, on a grey ground that stands for what no segment covers.
#[component]
pub(crate) fn ShareBar(segments: Vec<Segment>, remainder: usize) -> Element {
    rsx! {
        div { class: "bar",
            for segment in segments {
                span {
                    class: "segment {pathway_class(&segment.pathway)}",
                    style: "flex-grow: {segment.weight}",
                    title: "{segment.pathway}",
                }
            }
            if remainder > 0 {
                span { class: "segment unassigned", style: "flex-grow: {remainder}", title: "unassigned" }
            }
        }
    }
}

/// The colour of each pathway, under the word that names what the colours stand for.
#[component]
pub(crate) fn Legend() -> Element {
    rsx! {
        ul { class: "legend",
            li { "Pathways" }
            for pathway in PATHWAYS {
                li {
                    span { class: "swatch {pathway_class(pathway)}" }
                    {pathway}
                }
            }
            li {
                span { class: "swatch unassigned" }
                "unassigned"
            }
        }
    }
}
