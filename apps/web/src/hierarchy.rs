//! The two hierarchies of the atlas behind one set of questions, so that the circular tree and the summaries read either of them.

use std::{collections::HashMap, rc::Rc};

use biosynthesizer_atlas::{Atlas, Filter, Index, PATHWAY_COUNT, Summary};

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

    /// Rank of a taxon. A node of the biosynthetic hierarchy has none.
    pub(crate) fn rank(self, index: &Index, node: usize) -> &str {
        match self {
            Self::Chemistry => "",
            Self::Taxonomy => &index.taxa[node].rank,
        }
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
