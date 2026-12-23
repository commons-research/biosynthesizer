//! The class lens of the atlas: every class as a list in the order of the book when it leads, and the largest classes of the selection otherwise.

use core::cmp::Reverse;
use std::rc::Rc;

use biosynthesizer_atlas::{Atlas, Summary};
use dioxus::prelude::*;

use crate::{
    atlas::View,
    dendrogram::Lead,
    hierarchy::Counts,
    lens::{Event, Lens},
    summary::{GROUPS_SHOWN, GroupRow, SummaryCard},
};

/// Every class with its depth below a chapter, each class followed by the classes below it.
fn outline_rows(atlas: &Atlas) -> Vec<(usize, usize)> {
    let mut rows = Vec::with_capacity(atlas.index().classes.len());
    let mut pending: Vec<(usize, usize)> = atlas
        .class_children(None)
        .iter()
        .rev()
        .map(|&chapter| (chapter, 0))
        .collect();
    while let Some((class, depth)) = pending.pop() {
        rows.push((class, depth));
        pending.extend(
            atlas
                .class_children(Some(class))
                .iter()
                .rev()
                .map(|&below| (below, depth + 1)),
        );
    }
    rows
}

/// The classes below the selected class that hold one of `structures`, or the chapters without a selected class, largest first and those of one size in the order of the book. A class without classes below it shows its siblings.
fn class_groups(atlas: &Atlas, selected: Option<usize>, structures: &[usize]) -> Vec<Summary> {
    let parent = selected.and_then(|class| {
        if atlas.class_children(Some(class)).is_empty() {
            atlas.index().classes[class].parent
        } else {
            Some(class)
        }
    });
    let below = atlas.class_children(parent);
    let mut groups: Vec<Summary> = atlas
        .class_summaries(structures)
        .into_iter()
        .filter(|summary| summary.structures > 0 && below.contains(&summary.node))
        .collect();
    groups.sort_by_key(|summary| Reverse(summary.structures));
    groups
}

/// The names of the classes from a chapter down to `class`.
pub(crate) fn class_described(atlas: &Atlas, class: usize) -> String {
    atlas
        .class_lineage(class)
        .into_iter()
        .map(|above| atlas.index().classes[above].name.as_str())
        .collect::<Vec<_>>()
        .join(" › ")
}

/// Positions of up to `limit` classes the lower-case `needle` finds, in the order of the book. A class is found by its name or by the name of a class above it.
pub(crate) fn classes_found(atlas: &Atlas, needle: &str, limit: usize) -> Vec<usize> {
    (0..atlas.index().classes.len())
        .filter(|&class| {
            class_described(atlas, class)
                .to_lowercase()
                .contains(needle)
        })
        .take(limit)
        .collect()
}

/// What hovering a class tells: its lineage and the `count` of its structures in the selection.
fn tooltip(atlas: &Atlas, class: usize, count: usize) -> String {
    format!("{} · {count} structures", class_described(atlas, class))
}

/// The class lens when it leads: every class in the order of the book, counted for the rest of the selection.
#[component]
pub(crate) fn ClassOutline() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let rows = use_hook(|| Rc::new(outline_rows(&atlas)));
    let counted = use_memo({
        let atlas = Rc::clone(&atlas);
        move || {
            let structures = view.class_basis(&atlas);
            (atlas.class_summaries(&structures), structures.len())
        }
    });
    let index = atlas.index();
    let selected = view.selected_class();
    let counted = counted.read();
    let (summaries, total) = &*counted;
    let filed: usize = atlas
        .class_children(None)
        .iter()
        .map(|&chapter| summaries[chapter].structures)
        .sum();
    let unfiled = total.saturating_sub(filed);
    rsx! {
        section { class: "card",
            h2 { "Class" }
            p { class: "hint",
                "Where a compound is filed, one class to a compound. The {index.classes.len()} classes are the chapters and sections of Dewick's "
                em { "Medicinal Natural Products" }
                " in the order of the book, with a few classes from later works. The tab Building blocks and rules tells what files a structure under each class. "
                "A bar shows which pathways supply the carbons of a class. Select a name to filter the atlas."
            }
            div { class: "tree",
                for &(class , depth) in rows.iter() {
                    GroupRow {
                        key: "{class}",
                        name: index.classes[class].name.clone(),
                        kind: String::new(),
                        tooltip: tooltip(&atlas, class, summaries[class].structures),
                        counts: Counts::from(&summaries[class]),
                        selected: selected == Some(class),
                        depth,
                        onpress: move |()| view.select_class(class),
                    }
                }
            }
            if unfiled > 0 {
                p { class: "hint", "{unfiled} structures of the selection have no class." }
            }
        }
    }
}

/// The class lens while another lens leads: the largest classes below the selected class.
#[component]
pub(crate) fn ClassSummary() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let lead = use_context::<Lead>();
    let listed = use_memo({
        let atlas = Rc::clone(&atlas);
        move || class_groups(&atlas, view.selected_class(), &view.class_basis(&atlas))
    });
    let index = atlas.index();
    let selected = view.selected_class();
    let listed = listed.read();
    rsx! {
        SummaryCard {
            title: "Class",
            hint: "Where the structures of the selection are filed. The largest classes below the selected class, or the chapters without one.",
            hidden: listed.len().saturating_sub(GROUPS_SHOWN),
            onlead: move |()| lead.send(Event::Switch(Lens::Class)),
            for summary in listed.iter().take(GROUPS_SHOWN) {
                GroupRow {
                    key: "{summary.node}",
                    name: index.classes[summary.node].name.clone(),
                    kind: String::new(),
                    tooltip: tooltip(&atlas, summary.node, summary.structures),
                    counts: Counts::from(summary),
                    selected: selected == Some(summary.node),
                    depth: 0,
                    onpress: {
                        let class = summary.node;
                        move |()| view.select_class(class)
                    },
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use biosynthesizer_atlas::{Atlas, ClassNode, Index, PATHWAY_COUNT, Source, Taxon};

    use super::{class_described, class_groups, classes_found, outline_rows};

    const ALKALOIDS: usize = 0;
    const LYSINE: usize = 1;
    const PIPERIDINE: usize = 2;
    const PURINE: usize = 3;
    const CARBOHYDRATES: usize = 4;

    /// An atlas of five classes in two chapters and six structures, one of them without a class.
    fn atlas() -> Atlas {
        let class = |name: &str, parent| ClassNode {
            name: name.to_owned(),
            parent,
        };
        let index = Index {
            source: Source {
                title: String::new(),
                link: String::new(),
                licence: String::new(),
                pairs: 0,
                organisms: 0,
            },
            pathways: Vec::new(),
            classes: vec![
                class("alkaloids", None),
                class("alkaloids derived from lysine", Some(ALKALOIDS)),
                class("piperidine alkaloids", Some(LYSINE)),
                class("purine alkaloids", Some(ALKALOIDS)),
                class("carbohydrates", None),
            ],
            origins: Vec::new(),
            taxa: vec![Taxon {
                name: "Life".to_owned(),
                rank: "root".to_owned(),
                parent: None,
                pairs: 0..0,
                wikidata: None,
            }],
            structure_count: 6,
            chunk_size: 6,
            wikidata_shards: 1,
            has_space: false,
        };
        Atlas::new(
            index,
            &[],
            vec![0; 6 * PATHWAY_COUNT],
            vec![2, 2, 3, 4, u8::MAX, 1],
        )
        .expect("atlas fixture fits together")
    }

    /// Class and number of structures of each summary.
    fn counts(atlas: &Atlas, selected: Option<usize>, structures: &[usize]) -> Vec<(usize, usize)> {
        class_groups(atlas, selected, structures)
            .iter()
            .map(|summary| (summary.node, summary.structures))
            .collect()
    }

    #[test]
    fn the_list_runs_through_every_class_in_the_order_of_the_book_with_its_depth() {
        assert_eq!(
            outline_rows(&atlas()),
            [
                (ALKALOIDS, 0),
                (LYSINE, 1),
                (PIPERIDINE, 2),
                (PURINE, 1),
                (CARBOHYDRATES, 0)
            ]
        );
    }

    #[test]
    fn a_summary_lists_the_classes_below_the_selected_one_largest_first_and_leaves_out_empty_ones()
    {
        let atlas = atlas();
        let all = [0, 1, 2, 3, 4, 5];
        assert_eq!(
            counts(&atlas, None, &all),
            [(ALKALOIDS, 4), (CARBOHYDRATES, 1)]
        );
        assert_eq!(
            counts(&atlas, Some(ALKALOIDS), &all),
            [(LYSINE, 3), (PURINE, 1)]
        );
        assert_eq!(counts(&atlas, Some(LYSINE), &all), [(PIPERIDINE, 2)]);
        assert_eq!(counts(&atlas, Some(ALKALOIDS), &[2, 3, 4]), [(PURINE, 1)]);
        assert_eq!(counts(&atlas, None, &[4]), [(0_usize, 0_usize); 0]);
    }

    #[test]
    fn a_class_without_classes_below_it_shows_its_siblings_and_ties_keep_the_order_of_the_book() {
        let atlas = atlas();
        let all = [0, 1, 2, 3, 4, 5];
        assert_eq!(
            counts(&atlas, Some(PURINE), &all),
            [(LYSINE, 3), (PURINE, 1)]
        );
        assert_eq!(
            counts(&atlas, Some(CARBOHYDRATES), &all),
            [(ALKALOIDS, 4), (CARBOHYDRATES, 1)]
        );
        assert_eq!(
            counts(&atlas, None, &[2, 3]),
            [(ALKALOIDS, 1), (CARBOHYDRATES, 1)]
        );
    }

    #[test]
    fn a_class_is_found_by_its_name_or_by_the_name_of_a_class_above_it() {
        let atlas = atlas();
        assert_eq!(
            class_described(&atlas, PIPERIDINE),
            "alkaloids › alkaloids derived from lysine › piperidine alkaloids"
        );
        assert_eq!(classes_found(&atlas, "lysine", 20), [LYSINE, PIPERIDINE]);
        assert_eq!(classes_found(&atlas, "purine", 20), [PURINE]);
        assert_eq!(classes_found(&atlas, "carbo", 20), [CARBOHYDRATES]);
        assert_eq!(classes_found(&atlas, "alkaloids", 2), [ALKALOIDS, LYSINE]);
        assert_eq!(classes_found(&atlas, "lignans", 20), [0_usize; 0]);
    }
}
