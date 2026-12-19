//! Browsable circular view of a hierarchy of the atlas, the tree of life or the biosynthetic hierarchy.

use core::{cell::RefCell, cmp::Reverse, iter};
use std::{
    collections::{BinaryHeap, HashMap, HashSet},
    rc::Rc,
};

use biosynthesizer_atlas::{Atlas, Index, Summary};
use dioxus::prelude::*;

use crate::{
    atlas::{SHARE_SCALE, View},
    bar::pathway_class,
    hierarchy::{Counted, Counts},
    lens::{Event, Lenses, Tree},
    radial::{LayoutNode, Polar, layout, scalar},
};

/// A node of a tree, or the whole of a hierarchy that has several top nodes.
type Node = Option<usize>;

const LEAF_BUDGET: usize = 220;
const CHILD_STEP: usize = 30;
const VIEWBOX_HALF: f64 = 550.0;
const TREE_RADIUS: f64 = 300.0;
const TOP_GAP: f64 = 0.25;
const RING_GAP: f64 = 9.0;
const MAX_BAR_LENGTH: f64 = 64.0;
const MIN_BAR_WIDTH: f64 = 1.0;
const MAX_BAR_WIDTH: f64 = 10.0;
const BAR_SPACING_FRACTION: f64 = 0.56;
const LABEL_GAP: f64 = 7.0;
const MIN_LEAF_FONT: f64 = 5.0;
const MAX_LEAF_FONT: f64 = 14.0;
const LEAF_FONT_SPACING_FRACTION: f64 = 0.72;
const INNER_FONT: f64 = 11.0;
const LABELLED_INNER_DEPTH: usize = 2;
const DOT_RADIUS: f64 = 2.6;
const COLLAPSED_RADIUS: f64 = 3.0;

/// The node the reader zoomed on, the nodes opened since, and how many nodes are shown below each.
#[derive(Default)]
struct Disclosure {
    zoomed: Option<usize>,
    opened: HashSet<Node>,
    caps: HashMap<Node, usize>,
}

impl Disclosure {
    /// Zooms on `node`, or back out to the whole drawing without one, and closes the nodes the reader opened.
    fn zoom(&mut self, node: Node) {
        self.zoomed = node;
        self.opened.clear();
    }

    fn cap(&self, parent: Node) -> usize {
        self.caps.get(&parent).copied().unwrap_or(CHILD_STEP)
    }

    fn show_more(&mut self, parent: Node) {
        *self.caps.entry(parent).or_insert(CHILD_STEP) += CHILD_STEP;
    }
}

/// The lens that leads, the root of each tree and the nodes opened in each, kept while a tree is not drawn.
#[derive(Clone, Copy)]
pub(crate) struct Lead {
    lenses: Signal<Lenses>,
    chemistry: Signal<Disclosure>,
    taxonomy: Signal<Disclosure>,
}

impl Lead {
    /// The state of a page that opens, with a Similarity lens when the atlas holds a layout.
    pub(crate) fn new(similarity: bool) -> Self {
        Self {
            lenses: Signal::new(Lenses::new(similarity)),
            chemistry: Signal::new(Disclosure::default()),
            taxonomy: Signal::new(Disclosure::default()),
        }
    }

    /// The lens that leads and the roots of the trees.
    pub(crate) fn lenses(self) -> Lenses {
        (self.lenses)()
    }

    /// The nodes opened in `tree`.
    fn disclosure(self, tree: Tree) -> Signal<Disclosure> {
        match tree {
            Tree::Chemistry => self.chemistry,
            Tree::Taxonomy => self.taxonomy,
        }
    }

    /// Takes the lenses through `event`. A tree that is rooted anew, or focused again, forgets its opened nodes.
    pub(crate) fn send(mut self, event: Event) {
        let before = *self.lenses.peek();
        let after = before.after(event);
        for tree in [Tree::Chemistry, Tree::Taxonomy] {
            let focused = matches!(event, Event::Focus(focused, _) if focused == tree);
            if focused || before.root(tree) != after.root(tree) {
                self.disclosure(tree).set(Disclosure::default());
            }
        }
        if after != before {
            self.lenses.set(after);
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NodeKind {
    Node(Node),
    More { parent: Node, hidden: usize },
}

impl NodeKind {
    fn on_path(self, lineage: &[usize]) -> bool {
        matches!(self, Self::Node(Some(node)) if lineage.contains(&node))
    }

    fn key(self) -> String {
        match self {
            Self::Node(Some(node)) => node.to_string(),
            Self::Node(None) => "whole".to_owned(),
            Self::More {
                parent: Some(parent),
                ..
            } => format!("more-{parent}"),
            Self::More { parent: None, .. } => "more".to_owned(),
        }
    }
}

#[derive(PartialEq)]
struct VisibleNode {
    kind: NodeKind,
    counts: Counts,
    layout: LayoutNode,
    expandable: bool,
}

/// The nodes from `root`, which the tree is drawn from, down to the node zoomed on. `root` alone when nothing is zoomed on or the node lies outside the drawing.
fn zoom_path(tree: Tree, atlas: &Atlas, root: Node, zoomed: Option<usize>) -> Vec<Node> {
    let lineage = zoomed
        .map(|node| tree.lineage(atlas, node))
        .unwrap_or_default();
    let below = root.map_or(0, |root| {
        lineage
            .iter()
            .position(|&node| node == root)
            .map_or(lineage.len(), |position| position + 1)
    });
    iter::once(root)
        .chain(lineage.into_iter().skip(below).map(Some))
        .collect()
}

/// The leaves `node` adds to the drawing when it opens, with the nodes below it that hold a structure of the basis. Nothing for a node without any.
fn opening<'counted>(
    atlas: &Atlas,
    counted: &'counted mut Counted,
    node: Node,
) -> Option<(usize, &'counted [Summary])> {
    if !counted.has_children(atlas, node) {
        return None;
    }
    let children = counted.children(atlas, node);
    let shown = children.len().min(CHILD_STEP);
    let aggregate = usize::from(shown < children.len());
    (shown > 0).then(|| (shown + aggregate - 1, children))
}

/// Opens the nodes of `path`, which runs from the root of the drawing down to the node zoomed on, then the largest nodes below the last of them that fit without exceeding the budget of drawn leaves. The nodes beside the path stay closed. A path ends early at a node whose successor holds no structure of the basis.
fn initial_expansions(
    atlas: &Atlas,
    counted: &mut Counted,
    path: &[Node],
    leaf_budget: usize,
) -> HashSet<Node> {
    let candidate = |child: &Summary| (child.structures, Reverse(Some(child.node)));
    let mut open = HashSet::new();
    let mut candidates = BinaryHeap::new();
    let mut leaves = 1;
    let mut rest = path;
    while let [node, below @ ..] = rest {
        let Some((added, children)) = opening(atlas, counted, *node) else {
            break;
        };
        leaves += added;
        open.insert(*node);
        rest = below;
        let continues = below
            .first()
            .is_some_and(|next| children.iter().any(|child| Some(child.node) == *next));
        if !continues {
            candidates.extend(children.iter().take(CHILD_STEP).map(candidate));
            break;
        }
    }
    while leaves < leaf_budget {
        let Some((_, Reverse(node))) = candidates.pop() else {
            break;
        };
        let Some((added, children)) = opening(atlas, counted, node) else {
            continue;
        };
        if leaves + added > leaf_budget {
            continue;
        }
        leaves += added;
        open.insert(node);
        candidates.extend(children.iter().take(CHILD_STEP).map(candidate));
    }
    open
}

/// Emits real and aggregate nodes in preorder under the current disclosure.
fn visible_nodes(
    atlas: &Atlas,
    counted: &mut Counted,
    root: Node,
    defaults: &HashSet<Node>,
    disclosure: &Disclosure,
) -> Vec<VisibleNode> {
    let mut nodes = Vec::new();
    let mut pending = vec![(NodeKind::Node(root), counted.counts(atlas, root), None, 0)];
    while let Some((kind, counts, parent, depth)) = pending.pop() {
        let mut expandable = false;
        let mut leaf = true;
        if let NodeKind::Node(node) = kind {
            expandable = counted.has_children(atlas, node);
            if expandable && (defaults.contains(&node) || disclosure.opened.contains(&node)) {
                let children = counted.children(atlas, node);
                let cap = children.len().min(disclosure.cap(node));
                let (shown, hidden) = children.split_at(cap);
                leaf = shown.is_empty();
                expandable = !leaf;
                let parent = Some(nodes.len());
                if !hidden.is_empty() {
                    pending.push((
                        NodeKind::More {
                            parent: node,
                            hidden: hidden.len(),
                        },
                        Counts::across(hidden),
                        parent,
                        depth + 1,
                    ));
                }
                pending.extend(shown.iter().rev().map(|child| {
                    (
                        NodeKind::Node(Some(child.node)),
                        child.into(),
                        parent,
                        depth + 1,
                    )
                }));
            }
        }
        nodes.push(VisibleNode {
            kind,
            counts,
            layout: LayoutNode {
                parent,
                depth,
                leaf,
            },
            expandable,
        });
    }
    nodes
}

#[derive(PartialEq)]
struct DrawingNode {
    node: VisibleNode,
    position: Polar,
    path: Option<String>,
}

#[derive(PartialEq)]
struct Drawing {
    nodes: Vec<DrawingNode>,
    font: f64,
    bar_width: f64,
    largest: f64,
}

impl Drawing {
    fn new(nodes: Vec<VisibleNode>) -> Self {
        let leaves = nodes.iter().filter(|node| node.layout.leaf).count();
        let spacing = TREE_RADIUS * (core::f64::consts::TAU - TOP_GAP) / scalar(leaves.max(1));
        let largest = nodes
            .iter()
            .filter(|node| node.layout.leaf)
            .map(|node| node.counts.structures)
            .max()
            .unwrap_or(0);
        let structure = nodes.iter().map(|node| node.layout).collect::<Vec<_>>();
        let placements = layout(&structure, TREE_RADIUS, TOP_GAP);
        Self {
            nodes: nodes
                .into_iter()
                .zip(placements)
                .map(|(node, placement)| DrawingNode {
                    node,
                    position: placement.position,
                    path: placement.link.map(crate::radial::Link::path),
                })
                .collect(),
            font: (spacing * LEAF_FONT_SPACING_FRACTION).clamp(MIN_LEAF_FONT, MAX_LEAF_FONT),
            bar_width: (spacing * BAR_SPACING_FRACTION).clamp(MIN_BAR_WIDTH, MAX_BAR_WIDTH),
            largest: scalar(largest.max(1)).ln_1p(),
        }
    }
}

#[derive(Clone, Copy)]
struct Actions {
    tree: Tree,
    lead: Lead,
    view: View,
}

impl Actions {
    /// Draws the tree from `node`, or from its top without one.
    fn focus(self, node: Node) {
        self.lead.send(Event::Focus(self.tree, node));
    }
}

/// The large panel of a lens that leads with one of the two hierarchies.
#[component]
pub(crate) fn Dendrogram(tree: Tree) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let lead = use_context::<Lead>();
    let actions = Actions { tree, lead, view };
    let disclosure = lead.disclosure(tree);
    let counted = use_hook(|| Rc::new(RefCell::new(Counted::new(tree))));
    let pathway_classes = use_hook(|| {
        Rc::new(
            atlas
                .index()
                .pathways
                .iter()
                .map(|pathway| pathway_class(pathway))
                .collect::<Vec<_>>(),
        )
    });
    let basis = use_memo({
        let atlas = Rc::clone(&atlas);
        move || Rc::new(view.basis(tree, &atlas))
    });
    let root = use_memo(move || lead.lenses().root(tree).or(tree.top()));
    let zoomed = use_memo(move || disclosure.read().zoomed);
    let defaults = use_memo({
        let atlas = Rc::clone(&atlas);
        let counted = Rc::clone(&counted);
        move || {
            let path = zoom_path(tree, &atlas, root(), zoomed());
            let mut counted = counted.borrow_mut();
            counted.set_basis(&basis.read());
            initial_expansions(&atlas, &mut counted, &path, LEAF_BUDGET)
        }
    });
    let drawing = use_memo({
        let atlas = Rc::clone(&atlas);
        move || {
            let defaults = defaults.read();
            let mut counted = counted.borrow_mut();
            counted.set_basis(&basis.read());
            Drawing::new(visible_nodes(
                &atlas,
                &mut counted,
                root(),
                &defaults,
                &disclosure.read(),
            ))
        }
    });
    let index = atlas.index();
    let root = root();
    let crumbs = tree
        .top()
        .is_none()
        .then_some(None)
        .into_iter()
        .chain(
            root.map(|root| tree.lineage(&atlas, root))
                .unwrap_or_default()
                .into_iter()
                .map(Some),
        )
        .collect::<Vec<Node>>();
    let name_of = |node: Node| node.map_or(tree.whole(), |node| tree.name(index, node));
    let selected = view.selected(tree);
    let selected_path = selected
        .map(|node| tree.lineage(&atlas, node))
        .unwrap_or_default();
    let drawing = drawing.read();
    let side = 2.0 * VIEWBOX_HALF;
    let (title, hint) = match tree {
        Tree::Chemistry => (
            "Biosynthetic origin",
            "The pathways that supply the core skeleton, then its building blocks, their numbers and the partners that hang on it through esters or ethers. Methyl and sugar units are left out. Select a name to filter the atlas. Press a ring to open a node, or the dot of an open node to zoom on it, which closes the nodes beside it. Double-click a name to draw the tree from that node.",
        ),
        Tree::Taxonomy => (
            "Tree of life",
            "Select a name to filter the atlas. Press a ring to open a clade, or the dot of an open clade to zoom on it, which closes the clades beside it. Double-click a name to draw the tree from that taxon.",
        ),
    };

    rsx! {
        section { class: "card dendrogram",
            h2 { {title} }
            p { class: "hint", {hint} }
            nav { class: "dendrogram-controls", aria_label: "Focus lineage",
                for ancestor in crumbs {
                    button {
                        key: "{NodeKind::Node(ancestor).key()}",
                        class: "link",
                        aria_current: if ancestor == root { "location" },
                        onclick: move |_| actions.focus(ancestor),
                        {name_of(ancestor)}
                    }
                }
            }
            div { class: "controls",
                if let Some(node) = selected {
                    button { onclick: move |_| actions.focus(Some(node)), "Focus on {tree.name(index, node)}" }
                }
                button { onclick: move |_| actions.focus(None), "Reset" }
            }
            svg {
                class: "dendrogram-graphic",
                view_box: "-{VIEWBOX_HALF} -{VIEWBOX_HALF} {side} {side}",
                "aria-label": "Circular dendrogram rooted at {name_of(root)}",
                for entry in &drawing.nodes {
                    if let Some(path) = &entry.path {
                        path {
                            key: "{entry.node.kind.key()}",
                            class: if entry.node.kind.on_path(&selected_path) { "dendrogram-link on-path" } else { "dendrogram-link" },
                            d: path.as_str(),
                        }
                    }
                }
                for entry in &drawing.nodes {
                    g {
                        key: "{entry.node.kind.key()}",
                        {render_node(entry, index, &pathway_classes, &drawing, selected, &selected_path, actions)}
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
enum NodeAction {
    Open(Node),
    Zoom(Node),
    Select(Node),
    More(Node),
}

impl NodeAction {
    fn run(self, actions: Actions) {
        let mut disclosure = actions.lead.disclosure(actions.tree);
        match self {
            Self::Open(node) => {
                disclosure.write().opened.insert(node);
            }
            Self::Zoom(node) => disclosure.write().zoom(node),
            Self::Select(node) => actions.view.select(actions.tree, node),
            Self::More(parent) => disclosure.write().show_more(parent),
        }
    }
}

fn activate_on_key(event: &KeyboardEvent, action: NodeAction, actions: Actions) {
    let key = event.key();
    if key == Key::Enter || matches!(key, Key::Character(character) if character == " ") {
        event.prevent_default();
        action.run(actions);
    }
}

fn render_node(
    entry: &DrawingNode,
    index: &Index,
    pathway_classes: &[String],
    drawing: &Drawing,
    selected: Option<usize>,
    selected_path: &[usize],
    actions: Actions,
) -> Element {
    let node = &entry.node;
    let count = node.counts.structures;
    let grouped_name;
    let tree = actions.tree;
    let (name, description, selection, focus) = match node.kind {
        NodeKind::Node(Some(position)) => (
            tree.name(index, position),
            tree.tooltip(index, position, count),
            NodeAction::Select(Some(position)),
            Some(Some(position)),
        ),
        NodeKind::Node(None) => (
            tree.whole(),
            format!("{} · {count} structures", tree.whole()),
            NodeAction::Select(None),
            Some(None),
        ),
        NodeKind::More { parent, hidden } => {
            grouped_name = format!("{hidden} more");
            (
                grouped_name.as_str(),
                format!("{hidden} more · {count} structures counted across them"),
                NodeAction::More(parent),
                None,
            )
        }
    };
    let class = if selected.is_some() && focus == Some(selected) {
        "dendrogram-node selected"
    } else if node.kind.on_path(selected_path) {
        "dendrogram-node on-path"
    } else {
        "dendrogram-node"
    };
    let (horizontal, vertical) = entry.position.cartesian();
    let inner_horizontal = horizontal + LABEL_GAP;
    let bar = LeafBar {
        position: entry.position,
        counts: node.counts,
        width: drawing.bar_width,
        largest_log: drawing.largest,
    };

    rsx! {
        g {
            class,
            ondoubleclick: move |_| {
                if let Some(node) = focus {
                    actions.focus(node);
                }
            },
            {svg_title(&description)}
            {render_dot(node, (horizontal, vertical), name, selection, actions)}
            if node.layout.leaf {
                {render_leaf(&bar, name, drawing.font, pathway_classes, selection, actions)}
            } else if (1..=LABELLED_INNER_DEPTH).contains(&node.layout.depth) {
                text {
                    class: "dendrogram-label",
                    x: "{inner_horizontal:.3}",
                    y: "{vertical:.3}",
                    font_size: "{INNER_FONT}",
                    dominant_baseline: "central",
                    tabindex: "0",
                    role: "button",
                    onclick: move |_| selection.run(actions),
                    onkeydown: move |event| activate_on_key(&event, selection, actions),
                    {name}
                }
            }
        }
    }
}

/// Renders a tooltip in the SVG namespace.
fn svg_title(text: &str) -> Element {
    mod dioxus_elements {
        pub mod elements {
            pub mod title {
                pub const TAG_NAME: &str = "title";
                pub const NAME_SPACE: Option<&str> =
                    dioxus::prelude::dioxus_elements::svg::NAME_SPACE;
            }
        }

        pub use elements::title;
    }

    rsx! { title { {text} } }
}

fn render_dot(
    node: &VisibleNode,
    (horizontal, vertical): (f64, f64),
    name: &str,
    selection: NodeAction,
    actions: Actions,
) -> Element {
    let (class, radius, label, action) = match node.kind {
        NodeKind::Node(position) if node.expandable && node.layout.leaf => (
            "dendrogram-dot collapsed",
            COLLAPSED_RADIUS,
            "Open",
            NodeAction::Open(position),
        ),
        NodeKind::Node(position) if node.expandable => (
            "dendrogram-dot",
            DOT_RADIUS,
            "Zoom on",
            NodeAction::Zoom(position),
        ),
        NodeKind::Node(_) => ("dendrogram-dot", DOT_RADIUS, "Select", selection),
        NodeKind::More { .. } => ("dendrogram-dot", DOT_RADIUS, "Show", selection),
    };
    rsx! {
        circle {
            class,
            cx: "{horizontal:.3}",
            cy: "{vertical:.3}",
            r: "{radius}",
            tabindex: "0",
            role: "button",
            "aria-label": "{label} {name}",
            onclick: move |_| action.run(actions),
            onkeydown: move |event| activate_on_key(&event, action, actions),
        }
    }
}

struct LeafBar {
    position: Polar,
    counts: Counts,
    width: f64,
    largest_log: f64,
}

fn render_leaf(
    bar: &LeafBar,
    name: &str,
    font: f64,
    pathway_classes: &[String],
    selection: NodeAction,
    actions: Actions,
) -> Element {
    let angle = bar.position.angle.to_degrees();
    let start = TREE_RADIUS + RING_GAP;
    let length = MAX_BAR_LENGTH * scalar(bar.counts.structures).ln_1p() / bar.largest_log;
    let bar_top = -bar.width / 2.0;
    let label_radius = start + length + LABEL_GAP;
    let (label_angle, label_place, anchor) = if bar.position.angle.cos() < 0.0 {
        (angle + 180.0, -label_radius, "end")
    } else {
        (angle, label_radius, "start")
    };
    let total = bar.counts.structures * SHARE_SCALE;
    let remainder = total.saturating_sub(bar.counts.shares.iter().sum());
    let weights = pathway_classes
        .iter()
        .map(String::as_str)
        .zip(bar.counts.shares)
        .chain(core::iter::once(("unassigned", remainder)));
    let mut offset = start;
    let pieces = weights
        .filter(|&(_, weight)| weight > 0)
        .map(|(class, weight)| {
            let width = scalar(weight) / scalar(total) * length;
            let left = offset;
            offset += width;
            (class, left, width)
        });

    rsx! {
        g {
            class: "dendrogram-leaf-content",
            onclick: move |_| selection.run(actions),
            g { transform: "rotate({angle:.3})",
                line {
                    class: "dendrogram-leader",
                    x1: "{bar.position.radius:.3}",
                    x2: "{start}",
                    y1: "0",
                    y2: "0",
                }
                for (class, left, width) in pieces {
                    rect {
                        key: "{class}",
                        class: "dendrogram-segment {class}",
                        x: "{left:.3}",
                        y: "{bar_top:.3}",
                        width: "{width:.3}",
                        height: "{bar.width:.3}",
                    }
                }
            }
            text {
                class: "dendrogram-label",
                transform: "rotate({label_angle:.3})",
                x: "{label_place:.3}",
                y: "0",
                text_anchor: anchor,
                dominant_baseline: "central",
                font_size: "{font:.3}",
                tabindex: "0",
                role: "button",
                onkeydown: move |event| activate_on_key(&event, selection, actions),
                {name}
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use core::ops::Range;
    use std::{collections::HashSet, rc::Rc};

    use biosynthesizer_atlas::{Atlas, Filter, Index, Origin, PATHWAY_COUNT, Source, Taxon};
    use dioxus::prelude::dioxus_core::TemplateNode;

    use super::{
        Disclosure, Node, NodeKind, initial_expansions, svg_title, visible_nodes, zoom_path,
    };
    use crate::{
        hierarchy::{Basis, Counted},
        lens::Tree,
    };

    #[test]
    fn tooltips_are_svg_titles() {
        let title = svg_title("Life (root) · 1 structures").expect("tooltip element");
        assert!(matches!(
            title.template.roots,
            [TemplateNode::Element {
                tag: "title",
                namespace: Some("http://www.w3.org/2000/svg"),
                ..
            }]
        ));
    }

    /// Builds an atlas from the parent and the structures of each taxon, and the parent and the structure range of each node of the biosynthetic hierarchy.
    fn make_atlas(
        taxa: &[(Option<usize>, &[u32])],
        origins: &[(Option<usize>, Range<usize>)],
        structure_count: usize,
    ) -> Atlas {
        let mut pairs = Vec::new();
        let mut pair_count = 0;
        let taxa = taxa
            .iter()
            .enumerate()
            .map(|(taxon, &(parent, structures))| {
                let start = pair_count;
                pairs.extend(structures.iter().copied().flat_map(u32::to_le_bytes));
                pair_count += structures.len();
                Taxon {
                    name: format!("Taxon {taxon:03}"),
                    rank: "taxon".to_owned(),
                    parent,
                    pairs: start..pair_count,
                    wikidata: None,
                }
            })
            .collect();
        let origins = origins
            .iter()
            .enumerate()
            .map(|(origin, (parent, structures))| Origin {
                label: format!("Origin {origin:03}"),
                parent: *parent,
                structures: structures.clone(),
                class: None,
            })
            .collect();
        let index = Index {
            source: Source {
                title: String::new(),
                link: String::new(),
                licence: String::new(),
                pairs: pair_count,
                organisms: 0,
            },
            pathways: Vec::new(),
            origins,
            taxa,
            structure_count,
            chunk_size: structure_count,
            wikidata_shards: 1,
            has_space: false,
        };
        Atlas::new(index, &pairs, vec![0; structure_count * PATHWAY_COUNT])
            .expect("atlas fixture fits together")
    }

    /// The nodes opened at first for `tree` drawn from `root` under `basis`, with room for three leaves.
    fn opened(atlas: &Atlas, tree: Tree, root: Node, basis: Basis) -> HashSet<Node> {
        let mut counted = Counted::new(tree);
        counted.set_basis(&Rc::new(basis));
        initial_expansions(atlas, &mut counted, &[root], 3)
    }

    /// Seven taxa and six nodes of the biosynthetic hierarchy over six structures, each tree two levels deep with a larger and a smaller half.
    fn two_level_atlas() -> Atlas {
        make_atlas(
            &[
                (None, &[0, 1, 2, 3, 4, 5]),
                (Some(0), &[0, 1, 2, 3]),
                (Some(0), &[4, 5]),
                (Some(1), &[0, 1]),
                (Some(1), &[2, 3]),
                (Some(2), &[4]),
                (Some(2), &[5]),
            ],
            &[
                (None, 0..4),
                (Some(0), 0..2),
                (Some(0), 2..4),
                (None, 4..6),
                (Some(3), 4..5),
                (Some(3), 5..6),
            ],
            6,
        )
    }

    #[test]
    fn the_path_of_a_zoom_runs_from_the_root_of_the_drawing_down_to_the_node() {
        let atlas = two_level_atlas();
        for (tree, root, zoomed, path) in [
            (Tree::Taxonomy, Some(0), None, vec![Some(0)]),
            (
                Tree::Taxonomy,
                Some(0),
                Some(3),
                vec![Some(0), Some(1), Some(3)],
            ),
            (Tree::Taxonomy, Some(1), Some(3), vec![Some(1), Some(3)]),
            (Tree::Taxonomy, Some(2), Some(3), vec![Some(2)]),
            (Tree::Chemistry, None, Some(4), vec![None, Some(3), Some(4)]),
        ] {
            assert_eq!(zoom_path(tree, &atlas, root, zoomed), path);
        }
    }

    #[test]
    fn a_zoom_keeps_its_lineage_open_and_leaves_the_nodes_beside_it_closed() {
        let atlas = two_level_atlas();
        for (tree, basis, overview, path) in [
            (
                Tree::Taxonomy,
                Basis::Taxonomy(None),
                [Some(0), Some(1), Some(2)],
                [Some(0), Some(2)],
            ),
            (
                Tree::Chemistry,
                Basis::Chemistry((0..6).collect()),
                [None, Some(0), Some(3)],
                [None, Some(3)],
            ),
        ] {
            let mut counted = Counted::new(tree);
            counted.set_basis(&Rc::new(basis));
            assert_eq!(
                initial_expansions(&atlas, &mut counted, &path[..1], 10),
                HashSet::from(overview)
            );
            assert_eq!(
                initial_expansions(&atlas, &mut counted, &path, 10),
                HashSet::from(path)
            );
        }
    }

    #[test]
    fn a_zoom_on_a_node_the_selection_empties_falls_back_to_the_node_above_it() {
        let atlas = two_level_atlas();
        let mut counted = Counted::new(Tree::Taxonomy);
        counted.set_basis(&Rc::new(Basis::Taxonomy(Some(Filter::origin(0..4)))));
        assert_eq!(
            initial_expansions(&atlas, &mut counted, &[Some(0), Some(2)], 10),
            HashSet::from([Some(0), Some(1)])
        );
    }

    #[test]
    fn a_zoom_closes_the_nodes_the_reader_opened_and_opens_the_zoomed_one() {
        let atlas = two_level_atlas();
        let mut counted = Counted::new(Tree::Taxonomy);
        counted.set_basis(&Rc::new(Basis::Taxonomy(None)));
        let mut disclosure = Disclosure::default();
        let mut drawn = |disclosure: &Disclosure| {
            let path = zoom_path(Tree::Taxonomy, &atlas, Some(0), disclosure.zoomed);
            let defaults = initial_expansions(&atlas, &mut counted, &path, 2);
            visible_nodes(&atlas, &mut counted, Some(0), &defaults, disclosure)
                .iter()
                .map(|node| match node.kind {
                    NodeKind::Node(Some(taxon)) => (taxon, node.layout.leaf),
                    kind => panic!("unexpected node {kind:?}"),
                })
                .collect::<Vec<_>>()
        };
        disclosure.opened.insert(Some(1));
        assert_eq!(
            drawn(&disclosure),
            [(0, false), (1, false), (3, true), (4, true), (2, true)]
        );
        disclosure.zoom(Some(2));
        assert_eq!(
            drawn(&disclosure),
            [(0, false), (1, true), (2, false), (5, true), (6, true)]
        );
    }

    #[test]
    fn overview_expands_the_largest_node_that_fits_and_recounts_under_another_basis() {
        let atlas = two_level_atlas();
        assert_eq!(
            opened(&atlas, Tree::Taxonomy, Some(0), Basis::Taxonomy(None)),
            HashSet::from([Some(0), Some(1)])
        );
        assert_eq!(
            opened(
                &atlas,
                Tree::Taxonomy,
                Some(0),
                Basis::Taxonomy(Some(Filter::origin(4..6)))
            ),
            HashSet::from([Some(0), Some(2)])
        );
        assert_eq!(
            opened(
                &atlas,
                Tree::Chemistry,
                None,
                Basis::Chemistry((0..6).collect())
            ),
            HashSet::from([None, Some(0)])
        );
        assert_eq!(
            opened(&atlas, Tree::Chemistry, None, Basis::Chemistry(vec![4, 5])),
            HashSet::from([None, Some(3)])
        );
    }

    #[test]
    fn capped_children_are_grouped_until_the_parent_is_expanded_in_place() {
        let structure = [0];
        let mut taxa = vec![(None, structure.as_slice())];
        taxa.extend(core::iter::repeat_n((Some(0), structure.as_slice()), 32));
        let origins: Vec<_> = (0..32).map(|origin| (None, origin..origin + 1)).collect();
        let atlas = make_atlas(&taxa, &origins, 32);
        for (tree, root, basis, last, whole) in [
            (Tree::Taxonomy, Some(0), Basis::Taxonomy(None), 32, 1),
            (
                Tree::Chemistry,
                None,
                Basis::Chemistry((0..32).collect()),
                31,
                32,
            ),
        ] {
            let mut counted = Counted::new(tree);
            counted.set_basis(&Rc::new(basis));
            let defaults = HashSet::from([root]);
            let mut disclosure = Disclosure::default();
            let nodes = visible_nodes(&atlas, &mut counted, root, &defaults, &disclosure);
            let aggregate = nodes
                .last()
                .expect("an aggregate follows the visible children");
            assert_eq!(
                aggregate.kind,
                NodeKind::More {
                    parent: root,
                    hidden: 2
                }
            );
            assert_eq!(aggregate.counts.structures, 2);
            disclosure.show_more(root);
            let nodes = visible_nodes(&atlas, &mut counted, root, &defaults, &disclosure);
            assert_eq!(
                nodes.last().expect("last child is visible").kind,
                NodeKind::Node(Some(last))
            );
            assert_eq!(nodes[0].counts.structures, whole);
        }
    }
}
