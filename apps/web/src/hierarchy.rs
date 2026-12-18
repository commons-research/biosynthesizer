//! The two hierarchies of the atlas behind one set of questions, so that the circular tree and the summaries read either of them.

use std::{collections::HashMap, rc::Rc};

use biosynthesizer_atlas::{Atlas, Filter, Index, OriginClass, PATHWAY_COUNT, Summary};

use crate::lens::{Place, Tree};

/// Position of the root of the tree of life in the index.
const LIFE: usize = 0;

impl Tree {
    /// The node the whole tree is drawn from: the root of the tree of life, or no node for the biosynthetic hierarchy, which has several top nodes.
    pub(crate) const fn top(self) -> Option<usize> {
        match self {
            Self::Chemistry => None,
            Self::Taxonomy => Some(LIFE),
        }
    }

    /// Positions of the nodes directly below `node`, or of the top nodes without one.
    pub(crate) fn below(self, atlas: &Atlas, node: Option<usize>) -> &[usize] {
        match self {
            Self::Chemistry => atlas.origin_children(node),
            Self::Taxonomy => atlas.children(node.unwrap_or(LIFE)),
        }
    }

    /// Position of the node above `node`, absent for a top node.
    pub(crate) fn parent(self, index: &Index, node: usize) -> Option<usize> {
        match self {
            Self::Chemistry => index.origins[node].parent,
            Self::Taxonomy => index.taxa[node].parent,
        }
    }

    /// Positions of the nodes from the top of the tree down to `node`.
    pub(crate) fn lineage(self, atlas: &Atlas, node: usize) -> Vec<usize> {
        match self {
            Self::Chemistry => atlas.origin_lineage(node),
            Self::Taxonomy => atlas.lineage(node),
        }
    }

    /// Label of a node of the biosynthetic hierarchy or name of a taxon.
    pub(crate) fn name(self, index: &Index, node: usize) -> &str {
        match self {
            Self::Chemistry => &index.origins[node].label,
            Self::Taxonomy => &index.taxa[node].name,
        }
    }

    /// What completes the name of a node: the rank of a taxon, or the class most structures of a node of the biosynthetic hierarchy belong to. A node whose class is that of the node above it has none, since the node above says it.
    pub(crate) fn kind(self, index: &Index, node: usize) -> &str {
        match self {
            Self::Chemistry => own_class(index, node).map_or("", OriginClass::name),
            Self::Taxonomy => &index.taxa[node].rank,
        }
    }

    /// What hovering a node tells: its name, its kind, the `count` of its structures in the selection and, for a node of the biosynthetic hierarchy, its class with the share of the node that class holds in the whole atlas.
    pub(crate) fn tooltip(self, index: &Index, node: usize, count: usize) -> String {
        let name = self.name(index, node);
        match self {
            Self::Chemistry => {
                let origin = &index.origins[node];
                origin.class.as_ref().map_or_else(
                    || format!("{name} · {count} structures"),
                    |class| {
                        format!(
                            "{name} · {count} structures · in the whole atlas {}",
                            class_share(class, origin.structures.len())
                        )
                    },
                )
            }
            Self::Taxonomy => {
                format!("{name} ({}) · {count} structures", index.taxa[node].rank)
            }
        }
    }

    /// Positions of up to `limit` nodes of the biosynthetic hierarchy that the lower-case `needle` finds, largest first. A node is found by its label, or by the lineage of its class unless the node above it is of the same class.
    pub(crate) fn origins_found(index: &Index, needle: &str, limit: usize) -> Vec<usize> {
        let mut found: Vec<usize> = index
            .origins
            .iter()
            .enumerate()
            .filter(|&(node, origin)| {
                origin.label.to_lowercase().contains(needle)
                    || own_class(index, node)
                        .is_some_and(|class| class.lineage.to_lowercase().contains(needle))
            })
            .map(|(node, _)| node)
            .collect();
        found.sort_by_key(|&node| core::cmp::Reverse(index.origins[node].structures.len()));
        found.truncate(limit);
        found
    }

    /// What tells a node from another of the same name: the name of a taxon, which its rank completes, or the labels of a node of the biosynthetic hierarchy from its pathways down to it.
    pub(crate) fn described(self, atlas: &Atlas, node: usize) -> String {
        match self {
            Self::Chemistry => atlas
                .origin_lineage(node)
                .into_iter()
                .map(|ancestor| atlas.index().origins[ancestor].label.as_str())
                .collect::<Vec<_>>()
                .join(" › "),
            Self::Taxonomy => atlas.index().taxa[node].name.clone(),
        }
    }

    /// What the tree as a whole is called where a node would be named.
    pub(crate) const fn whole(self) -> &'static str {
        match self {
            Self::Chemistry => "All origins",
            Self::Taxonomy => "Life",
        }
    }

    /// Where `node` sits, for a tree drawn from `root`.
    pub(crate) fn place(self, atlas: &Atlas, node: usize, root: Option<usize>) -> Place {
        Place {
            node,
            parent: self.parent(atlas.index(), node),
            leaf: self.below(atlas, Some(node)).is_empty(),
            in_view: root
                .or(self.top())
                .is_none_or(|root| self.lineage(atlas, node).contains(&root)),
        }
    }
}

/// A class and the share of a node it holds, as in `sesquiterpenes, 95 % of 23218 structures`, for a node of `total` structures.
fn class_share(class: &OriginClass, total: usize) -> String {
    let percent = (class.structures * 200 + total)
        .checked_div(2 * total)
        .unwrap_or(0);
    format!("{}, {percent} % of {total} structures", class.name())
}

/// The class of a node of the biosynthetic hierarchy, unless the node above it is of the same class.
fn own_class(index: &Index, node: usize) -> Option<&OriginClass> {
    let origin = &index.origins[node];
    let above = origin
        .parent
        .and_then(|parent| index.origins[parent].class.as_ref());
    origin
        .class
        .as_ref()
        .filter(|class| above.is_none_or(|above| above.lineage != class.lineage))
}

/// Number of structures of a node and their summed pathway shares.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Counts {
    pub(crate) structures: usize,
    pub(crate) shares: [usize; PATHWAY_COUNT],
}

impl From<&Summary> for Counts {
    fn from(summary: &Summary) -> Self {
        Self {
            structures: summary.structures,
            shares: summary.shares,
        }
    }
}

impl Counts {
    /// The counts of several nodes added up, a structure found in two of them counted twice.
    pub(crate) fn across(summaries: &[Summary]) -> Self {
        let mut counts = Self::default();
        for summary in summaries {
            counts.structures += summary.structures;
            for (sum, share) in counts.shares.iter_mut().zip(summary.shares) {
                *sum += share;
            }
        }
        counts
    }
}

/// What the rest of the selection leaves of the atlas for one tree to count.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Basis {
    /// The structures of the selected taxon and region, in ascending order, which the biosynthetic hierarchy counts.
    Chemistry(Vec<usize>),
    /// The structures the chemistry side of the selection keeps, which the tree of life counts.
    Taxonomy(Option<Filter>),
}

/// The counts of one tree under a basis, each asked of the atlas once.
#[derive(Debug)]
pub(crate) struct Counted {
    tree: Tree,
    basis: Rc<Basis>,
    children: HashMap<Option<usize>, Vec<Summary>>,
    nodes: HashMap<Option<usize>, Counts>,
}

impl Counted {
    /// The counts of `tree`, none asked yet, under a basis that keeps no structure of the biosynthetic hierarchy and every structure of the tree of life until [`Self::set_basis`] gives the one in force.
    pub(crate) fn new(tree: Tree) -> Self {
        Self {
            tree,
            basis: Rc::new(match tree {
                Tree::Chemistry => Basis::Chemistry(Vec::new()),
                Tree::Taxonomy => Basis::Taxonomy(None),
            }),
            children: HashMap::new(),
            nodes: HashMap::new(),
        }
    }

    /// Takes a basis and forgets the counts made under another one.
    pub(crate) fn set_basis(&mut self, basis: &Rc<Basis>) {
        if Rc::ptr_eq(&self.basis, basis) {
            return;
        }
        if self.basis != *basis {
            self.children.clear();
            self.nodes.clear();
        }
        self.basis = Rc::clone(basis);
    }

    /// Summaries of the nodes directly below `parent` that hold a structure of the basis, largest first.
    pub(crate) fn children(&mut self, atlas: &Atlas, parent: Option<usize>) -> &[Summary] {
        let basis = &*self.basis;
        self.children.entry(parent).or_insert_with(|| match basis {
            Basis::Chemistry(structures) => atlas.origin_summaries(parent, structures),
            Basis::Taxonomy(filter) => {
                atlas.child_summaries(parent.unwrap_or(LIFE), filter.as_ref())
            }
        })
    }

    /// Counts of `node`, or of the whole tree without one.
    pub(crate) fn counts(&mut self, atlas: &Atlas, node: Option<usize>) -> Counts {
        let basis = &*self.basis;
        *self.nodes.entry(node).or_insert_with(|| match basis {
            Basis::Chemistry(structures) => {
                let inside = atlas.within(node, structures);
                Counts {
                    structures: inside.len(),
                    shares: atlas.share_sums(inside),
                }
            }
            Basis::Taxonomy(filter) => {
                Counts::from(&atlas.taxon_summary(node.unwrap_or(LIFE), filter.as_ref()))
            }
        })
    }

    /// Whether a node below `node` holds a structure of the basis, as far as has been counted, and whether any node lies below it otherwise.
    pub(crate) fn has_children(&self, atlas: &Atlas, node: Option<usize>) -> bool {
        self.children.get(&node).map_or_else(
            || !self.tree.below(atlas, node).is_empty(),
            |children| !children.is_empty(),
        )
    }
}

#[cfg(test)]
mod tests {
    use biosynthesizer_atlas::{Index, Origin, OriginClass, Source, Taxon};

    use super::class_share;
    use crate::lens::Tree;

    /// An index of five nodes of the biosynthetic hierarchy, four of them terpenoid and classed, and one taxon.
    fn index() -> Index {
        let origin = |label: &str, parent, structures, class: Option<(&str, usize)>| Origin {
            label: label.to_owned(),
            parent,
            structures,
            class: class.map(|(lineage, structures)| OriginClass {
                lineage: lineage.to_owned(),
                structures,
            }),
        };
        Index {
            source: Source {
                title: String::new(),
                link: String::new(),
                licence: String::new(),
                pairs: 0,
                organisms: 0,
            },
            pathways: Vec::new(),
            origins: vec![
                origin(
                    "terpenoid",
                    None,
                    0..10,
                    Some(("terpenoids and steroids", 9)),
                ),
                origin("C5", Some(0), 0..10, Some(("terpenoids and steroids", 9))),
                origin(
                    "3 × C5",
                    Some(1),
                    0..6,
                    Some(("terpenoids and steroids > sesquiterpenes", 5)),
                ),
                origin(
                    "4 × C5",
                    Some(1),
                    6..10,
                    Some(("terpenoids and steroids > diterpenes", 4)),
                ),
                origin("acetate", None, 10..12, None),
            ],
            taxa: vec![Taxon {
                name: "Gentiana".to_owned(),
                rank: "genus".to_owned(),
                parent: None,
                pairs: 0..0,
                wikidata: None,
            }],
            structure_count: 12,
            chunk_size: 12,
            wikidata_shards: 1,
            has_space: false,
        }
    }

    #[test]
    fn the_share_of_a_class_is_rounded_to_the_nearest_whole_percent() {
        for (structures, total, expected) in [
            (22_057, 23_218, "sesquiterpenes, 95 % of 23218 structures"),
            (5, 8, "sesquiterpenes, 63 % of 8 structures"),
            (7, 11, "sesquiterpenes, 64 % of 11 structures"),
            (7, 12, "sesquiterpenes, 58 % of 12 structures"),
            (0, 0, "sesquiterpenes, 0 % of 0 structures"),
        ] {
            let class = OriginClass {
                lineage: "terpenoids and steroids > sesquiterpenes".to_owned(),
                structures,
            };
            assert_eq!(class_share(&class, total), expected);
        }
    }

    #[test]
    fn a_node_is_completed_by_its_rank_or_by_its_class_unless_the_node_above_says_it() {
        let index = index();
        assert_eq!(Tree::Taxonomy.kind(&index, 0), "genus");
        assert_eq!(
            [0, 1, 2, 3, 4].map(|node| Tree::Chemistry.kind(&index, node)),
            [
                "terpenoids and steroids",
                "",
                "sesquiterpenes",
                "diterpenes",
                ""
            ]
        );
    }

    #[test]
    fn hovering_tells_the_count_in_the_selection_and_the_class_share_in_the_atlas() {
        let index = index();
        assert_eq!(
            Tree::Taxonomy.tooltip(&index, 0, 380),
            "Gentiana (genus) · 380 structures"
        );
        assert_eq!(
            Tree::Chemistry.tooltip(&index, 1, 3),
            "C5 · 3 structures · in the whole atlas terpenoids and steroids, 90 % of 10 structures"
        );
        assert_eq!(
            Tree::Chemistry.tooltip(&index, 4, 2),
            "acetate · 2 structures"
        );
    }

    #[test]
    fn an_origin_is_found_by_its_label_or_by_the_topmost_node_of_its_class() {
        let index = index();
        let found = |needle| Tree::origins_found(&index, needle, 20);
        assert_eq!(found("terpenoids"), [0, 2, 3]);
        assert_eq!(found("steroids"), [0, 2, 3]);
        assert_eq!(found("sesqui"), [2]);
        assert_eq!(found("c5"), [1, 2, 3]);
        assert_eq!(found("acet"), [4]);
        assert_eq!(found("alkaloid"), Vec::<usize>::new());
        assert_eq!(Tree::origins_found(&index, "c5", 2), [1, 2]);
    }
}
