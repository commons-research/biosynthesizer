//! What a lens of the atlas shows while another lens leads: the largest groups of its tree for the selection, each a filter.

use std::rc::Rc;

use biosynthesizer_atlas::{Atlas, Summary};
use dioxus::prelude::*;

use crate::{
    atlas::{SHARE_SCALE, View},
    bar::{Segment, ShareBar},
    dendrogram::Lead,
    hierarchy::Basis,
    lens::{Event, Tree},
};

/// Groups a summary lists before it counts the rest.
const GROUPS_SHOWN: usize = 10;

/// The groups of `tree` for a selection: the nodes below the selected node, or the top nodes without one, and the families below a taxon where there are any. A node without anything below shows its siblings.
fn groups(atlas: &Atlas, tree: Tree, selected: Option<usize>, basis: &Basis) -> Vec<Summary> {
    let parent = selected.and_then(|node| {
        if tree.below(atlas, Some(node)).is_empty() {
            tree.parent(atlas.index(), node)
        } else {
            Some(node)
        }
    });
    match basis {
        Basis::Chemistry(structures) => atlas.origin_summaries(parent, structures),
        Basis::Taxonomy(filter) => {
            let taxon = parent.or(tree.top()).unwrap_or_default();
            let families = atlas.family_summaries(taxon, filter.as_ref());
            if families.is_empty() {
                atlas.child_summaries(taxon, filter.as_ref())
            } else {
                families
            }
        }
    }
}

/// The card of a lens that does not lead, for one of the two hierarchies.
#[component]
pub(crate) fn GroupSummary(tree: Tree) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let lead = use_context::<Lead>();
    let listed = use_memo({
        let atlas = Rc::clone(&atlas);
        move || groups(&atlas, tree, view.selected(tree), &view.basis(tree, &atlas))
    });
    let index = atlas.index();
    let selected = view.selected(tree);
    let (title, hint) = match tree {
        Tree::Chemistry => (
            "Biosynthetic origin",
            "The largest origins below the selected origin, counted for the rest of the selection.",
        ),
        Tree::Taxonomy => (
            "Taxonomy",
            "The largest families below the selected taxon, or the taxa directly below it where no family is, counted for the rest of the selection.",
        ),
    };
    let listed = listed.read();
    let hidden = listed.len().saturating_sub(GROUPS_SHOWN);
    rsx! {
        section { class: "card",
            div { class: "table-header",
                h2 { {title} }
                button {
                    onclick: {
                        let atlas = Rc::clone(&atlas);
                        move |_| {
                            let place = view
                                .selected(tree)
                                .map(|node| tree.place(&atlas, node, lead.lenses().root(tree)));
                            lead.send(Event::Promote(tree, place));
                        }
                    },
                    "Lead"
                }
            }
            p { class: "hint", {hint} }
            div { class: "tree",
                for summary in listed.iter().take(GROUPS_SHOWN) {
                    div {
                        key: "{summary.node}",
                        class: if selected == Some(summary.node) { "row selected" } else { "row" },
                        span {
                            class: "name",
                            title: tree.tooltip(index, summary.node, summary.structures),
                            onclick: {
                                let node = summary.node;
                                move |_| view.select(tree, Some(node))
                            },
                            {tree.name(index, summary.node)}
                            " "
                            span { class: "rank", {tree.kind(index, summary.node)} }
                        }
                        span { class: "count", "{summary.structures}" }
                        ShareBar {
                            segments: index
                                .pathways
                                .iter()
                                .zip(summary.shares)
                                .filter(|&(_, weight)| weight > 0)
                                .map(|(pathway, weight)| Segment {
                                    pathway: pathway.clone(),
                                    weight,
                                })
                                .collect::<Vec<_>>(),
                            remainder: (summary.structures * SHARE_SCALE).saturating_sub(summary.shares.iter().sum()),
                        }
                    }
                }
            }
            if hidden > 0 {
                p { class: "hint", "and {hidden} smaller ones" }
            }
        }
    }
}
