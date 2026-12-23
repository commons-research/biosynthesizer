//! What a lens of the atlas shows while another lens leads: the largest groups of its tree for the selection, each a filter.

use std::rc::Rc;

use biosynthesizer_atlas::{Atlas, Summary};
use dioxus::prelude::*;

use crate::{
    atlas::{SHARE_SCALE, View},
    bar::{Segment, ShareBar},
    dendrogram::Lead,
    hierarchy::{Basis, Counts},
    lens::{Event, Tree},
};

/// Groups a summary lists before it counts the rest.
pub(crate) const GROUPS_SHOWN: usize = 10;

/// The groups of `tree` for a selection. Of the tree of life, the families below the selected taxon where there are any, and the taxa directly below it otherwise. Of the hierarchy of building blocks, the formulas below the selected node, and the partners below a formula. A node without anything below shows its siblings.
fn groups(atlas: &Atlas, tree: Tree, selected: Option<usize>, basis: &Basis) -> Vec<Summary> {
    let parent = selected.and_then(|node| {
        if tree.below(atlas, Some(node)).is_empty() {
            tree.parent(atlas.index(), node)
        } else {
            Some(node)
        }
    });
    match basis {
        Basis::Blocks(structures) => atlas.formula_summaries(parent, structures),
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

/// One group of a list of the atlas: its name, what completes the name, the number of its structures and the pathways their carbons come from. A group without a structure is greyed and takes no press.
#[component]
pub(crate) fn GroupRow(
    name: String,
    kind: String,
    tooltip: String,
    counts: Counts,
    selected: bool,
    depth: usize,
    onpress: EventHandler<()>,
) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let empty = counts.structures == 0;
    rsx! {
        div {
            class: "row",
            class: if selected { "selected" },
            class: if empty { "empty" },
            style: "--depth: {depth}",
            span {
                class: "name",
                title: tooltip,
                onclick: move |_| {
                    if !empty {
                        onpress.call(());
                    }
                },
                {name}
                " "
                span { class: "rank", {kind} }
            }
            span { class: "count", "{counts.structures}" }
            ShareBar {
                segments: atlas
                    .index()
                    .pathways
                    .iter()
                    .zip(counts.shares)
                    .filter(|&(_, weight)| weight > 0)
                    .map(|(pathway, weight)| Segment {
                        pathway: pathway.clone(),
                        weight,
                    })
                    .collect::<Vec<_>>(),
                remainder: (counts.structures * SHARE_SCALE).saturating_sub(counts.shares.iter().sum()),
            }
        }
    }
}

/// The card of a lens that does not lead: its rows, the number of groups it leaves out and a control that makes the lens lead.
#[component]
pub(crate) fn SummaryCard(
    title: String,
    hint: String,
    hidden: usize,
    onlead: EventHandler<()>,
    children: Element,
) -> Element {
    rsx! {
        section { class: "card",
            div { class: "table-header",
                h2 { {title} }
                button { onclick: move |_| onlead.call(()), "Lead" }
            }
            p { class: "hint", {hint} }
            div { class: "tree", {children} }
            if hidden > 0 {
                p { class: "hint", "and {hidden} smaller ones" }
            }
        }
    }
}

/// The card of a lens that does not lead, for one of the two hierarchies the circular tree draws.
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
    // The class of a node of building blocks is the one most of its structures have in the whole atlas, which a selected class can contradict.
    let labelled = tree == Tree::Taxonomy || view.selected_class().is_none();
    let (title, hint) = match tree {
        Tree::Blocks => (
            "Building blocks",
            "What the structures of the selection are made of. The largest formulas, each the building blocks of a core skeleton with their numbers, and below a selected formula the partners that hang on it.",
        ),
        Tree::Taxonomy => (
            "Taxonomy",
            "The largest families below the selected taxon, or the taxa directly below it where no family is, counted for the rest of the selection.",
        ),
    };
    let listed = listed.read();
    rsx! {
        SummaryCard {
            title,
            hint,
            hidden: listed.len().saturating_sub(GROUPS_SHOWN),
            onlead: {
                let atlas = Rc::clone(&atlas);
                move |()| {
                    let place = view
                        .selected(tree)
                        .map(|node| tree.place(&atlas, node, lead.lenses().root(tree)));
                    lead.send(Event::Promote(tree, place));
                }
            },
            for summary in listed.iter().take(GROUPS_SHOWN) {
                GroupRow {
                    key: "{summary.node}",
                    name: tree.name(index, summary.node),
                    kind: if labelled { tree.kind(index, summary.node) } else { "" },
                    tooltip: tree.tooltip(index, summary.node, summary.structures),
                    counts: Counts::from(summary),
                    selected: selected == Some(summary.node),
                    depth: 0,
                    onpress: {
                        let node = summary.node;
                        move |()| view.select(tree, Some(node))
                    },
                }
            }
        }
    }
}
