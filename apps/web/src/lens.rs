//! Which lens of the atlas leads and where each tree is rooted, as the table of events in the design record sets them.

/// One way of looking at the selection of the atlas.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Lens {
    /// The classes, as a list in the order of the book.
    Class,
    /// The hierarchy of building blocks.
    Blocks,
    /// The tree of life.
    Taxonomy,
    /// The chemical-space view.
    Similarity,
}

impl Lens {
    /// What the lead switch calls the lens.
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::Class => "Class",
            Self::Blocks => "Building blocks",
            Self::Taxonomy => "Taxonomy",
            Self::Similarity => "Similarity",
        }
    }
}

/// One of the two hierarchies the circular tree draws.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Tree {
    /// The hierarchy of building blocks.
    Blocks,
    /// The tree of life.
    Taxonomy,
}

impl Tree {
    /// The lens that draws this tree.
    pub(crate) const fn lens(self) -> Lens {
        match self {
            Self::Blocks => Lens::Blocks,
            Self::Taxonomy => Lens::Taxonomy,
        }
    }
}

/// Where a node sits in its tree, as far as rooting the tree at it needs to know.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Place {
    /// Position of the node.
    pub(crate) node: usize,
    /// Position of the node above it, absent for a top node.
    pub(crate) parent: Option<usize>,
    /// Whether no node lies below it.
    pub(crate) leaf: bool,
    /// Whether the node is the root its tree is drawn from, or lies below that root.
    pub(crate) in_view: bool,
}

impl Place {
    /// The node a tree is drawn from to show this one: the node itself, or the node above a leaf.
    const fn root(self) -> Option<usize> {
        if self.leaf {
            self.parent
        } else {
            Some(self.node)
        }
    }
}

/// Something the reader does that can change the lead or a root.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Event {
    /// The lead switch was pressed on a lens.
    Switch(Lens),
    /// The `Lead` control of the summary of a tree was pressed, with the place of the node selected in that tree.
    Promote(Tree, Option<Place>),
    /// A node was double pressed or a crumb was pressed, and the tree is to be drawn from it, or from the top without one.
    Focus(Tree, Option<usize>),
    /// The search box found a node of a tree.
    Found(Tree, Place),
}

/// The lens that leads and the node each tree is drawn from, the whole tree without one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Lenses {
    lead: Lens,
    blocks_root: Option<usize>,
    taxonomy_root: Option<usize>,
    /// Whether the atlas holds a layout, without which no Similarity lens exists.
    similarity: bool,
}

impl Lenses {
    /// The lenses of a page that opens, Class leading and both trees whole.
    pub(crate) const fn new(similarity: bool) -> Self {
        Self {
            lead: Lens::Class,
            blocks_root: None,
            taxonomy_root: None,
            similarity,
        }
    }

    /// The lens that takes the large panel.
    pub(crate) const fn lead(self) -> Lens {
        self.lead
    }

    /// The node `tree` is drawn from, the whole tree without one.
    pub(crate) const fn root(self, tree: Tree) -> Option<usize> {
        match tree {
            Tree::Blocks => self.blocks_root,
            Tree::Taxonomy => self.taxonomy_root,
        }
    }

    /// The lenses the atlas offers, in the order of the switch.
    pub(crate) fn offered(self) -> impl Iterator<Item = Lens> {
        [Lens::Class, Lens::Blocks, Lens::Taxonomy]
            .into_iter()
            .chain(self.similarity.then_some(Lens::Similarity))
    }

    /// The lenses after `event`.
    #[must_use]
    pub(crate) fn after(self, event: Event) -> Self {
        match event {
            Event::Switch(Lens::Similarity) if !self.similarity => self,
            Event::Switch(lead) => Self { lead, ..self },
            Event::Promote(tree, place) => {
                let promoted = Self {
                    lead: tree.lens(),
                    ..self
                };
                match place {
                    Some(place) if !place.in_view => promoted.rooted(tree, place.root()),
                    _ => promoted,
                }
            }
            Event::Focus(tree, root) => self.rooted(tree, root),
            Event::Found(tree, place) => Self {
                lead: tree.lens(),
                ..self
            }
            .rooted(tree, place.root()),
        }
    }

    /// The same lenses with `tree` drawn from `root`.
    const fn rooted(self, tree: Tree, root: Option<usize>) -> Self {
        match tree {
            Tree::Blocks => Self {
                blocks_root: root,
                ..self
            },
            Tree::Taxonomy => Self {
                taxonomy_root: root,
                ..self
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Event, Lens, Lenses, Place, Tree};

    /// The lenses with `lead` leading, both trees whole and a layout in the atlas.
    fn leading(lead: Lens) -> Lenses {
        Lenses::new(true).after(Event::Switch(lead))
    }

    const INNER: Place = Place {
        node: 7,
        parent: Some(3),
        leaf: false,
        in_view: false,
    };
    const LEAF: Place = Place {
        node: 9,
        parent: Some(7),
        leaf: true,
        in_view: false,
    };

    const LEADS: [Lens; 4] = [Lens::Class, Lens::Blocks, Lens::Taxonomy, Lens::Similarity];

    #[test]
    fn the_page_opens_with_class_leading_and_both_trees_whole() {
        let lenses = Lenses::new(true);
        assert_eq!(lenses.lead(), Lens::Class);
        assert_eq!(
            (lenses.root(Tree::Blocks), lenses.root(Tree::Taxonomy)),
            (None, None)
        );
        assert_eq!(lenses.offered().collect::<Vec<_>>(), LEADS);
    }

    #[test]
    fn the_switch_changes_the_lead_and_keeps_the_roots() {
        let rooted = Lenses::new(true)
            .after(Event::Focus(Tree::Blocks, Some(4)))
            .after(Event::Focus(Tree::Taxonomy, Some(12)));
        for from in LEADS {
            for to in LEADS {
                let switched = rooted.after(Event::Switch(from)).after(Event::Switch(to));
                assert_eq!(switched.lead(), to, "{from:?} to {to:?}");
                assert_eq!(
                    (switched.root(Tree::Blocks), switched.root(Tree::Taxonomy)),
                    (Some(4), Some(12))
                );
            }
        }
        assert_eq!(
            leading(Lens::Taxonomy).after(Event::Switch(Lens::Taxonomy)),
            leading(Lens::Taxonomy)
        );
    }

    #[test]
    fn an_atlas_without_a_layout_offers_no_similarity_lens() {
        let lenses = Lenses::new(false);
        assert_eq!(
            lenses.offered().collect::<Vec<_>>(),
            [Lens::Class, Lens::Blocks, Lens::Taxonomy]
        );
        assert_eq!(lenses.after(Event::Switch(Lens::Similarity)), lenses);
        assert_eq!(
            lenses.after(Event::Switch(Lens::Taxonomy)).lead(),
            Lens::Taxonomy
        );
    }

    #[test]
    fn the_lead_control_of_a_summary_makes_its_lens_lead_and_brings_the_selected_node_into_view() {
        for lead in [Lens::Class, Lens::Taxonomy, Lens::Similarity] {
            let promoted = leading(lead).after(Event::Promote(Tree::Blocks, None));
            assert_eq!(
                (promoted.lead(), promoted.root(Tree::Blocks)),
                (Lens::Blocks, None)
            );
            let promoted = leading(lead).after(Event::Promote(Tree::Blocks, Some(INNER)));
            assert_eq!(
                (promoted.lead(), promoted.root(Tree::Blocks)),
                (Lens::Blocks, Some(7))
            );
            let promoted = leading(lead).after(Event::Promote(Tree::Blocks, Some(LEAF)));
            assert_eq!(promoted.root(Tree::Blocks), Some(7));
        }
        let rooted = leading(Lens::Class).after(Event::Focus(Tree::Taxonomy, Some(3)));
        let in_view = Place {
            in_view: true,
            ..INNER
        };
        let promoted = rooted.after(Event::Promote(Tree::Taxonomy, Some(in_view)));
        assert_eq!(
            (
                promoted.lead(),
                promoted.root(Tree::Taxonomy),
                promoted.root(Tree::Blocks)
            ),
            (Lens::Taxonomy, Some(3), None)
        );
    }

    #[test]
    fn a_double_press_or_a_crumb_roots_one_tree_and_leaves_the_lead_and_the_other_tree() {
        for lead in LEADS {
            let focused = leading(lead).after(Event::Focus(Tree::Blocks, Some(5)));
            assert_eq!(
                (
                    focused.lead(),
                    focused.root(Tree::Blocks),
                    focused.root(Tree::Taxonomy)
                ),
                (lead, Some(5), None)
            );
            let back = focused.after(Event::Focus(Tree::Blocks, None));
            assert_eq!(back, leading(lead));
            let focused = leading(lead).after(Event::Focus(Tree::Taxonomy, Some(8)));
            assert_eq!(
                (focused.root(Tree::Blocks), focused.root(Tree::Taxonomy)),
                (None, Some(8))
            );
        }
    }

    #[test]
    fn a_search_result_makes_its_lens_lead_and_roots_its_tree_at_it_or_above_a_leaf() {
        for lead in LEADS {
            let found = leading(lead).after(Event::Found(Tree::Taxonomy, INNER));
            assert_eq!(
                (
                    found.lead(),
                    found.root(Tree::Taxonomy),
                    found.root(Tree::Blocks)
                ),
                (Lens::Taxonomy, Some(7), None)
            );
            let found = leading(lead).after(Event::Found(Tree::Blocks, LEAF));
            assert_eq!(
                (
                    found.lead(),
                    found.root(Tree::Blocks),
                    found.root(Tree::Taxonomy)
                ),
                (Lens::Blocks, Some(7), None)
            );
            let top_leaf = Place {
                node: 2,
                parent: None,
                leaf: true,
                in_view: true,
            };
            let found = leading(lead)
                .after(Event::Focus(Tree::Blocks, Some(5)))
                .after(Event::Found(Tree::Blocks, top_leaf));
            assert_eq!(found.root(Tree::Blocks), None);
        }
    }
}
