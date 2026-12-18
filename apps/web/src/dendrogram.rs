//! Browsable circular view of the atlas taxonomy.

use core::{cell::RefCell, cmp::Reverse};
use std::{
    collections::{BinaryHeap, HashMap, HashSet},
    rc::Rc,
};

use biosynthesizer_atlas::{Atlas, Filter, Index, PATHWAY_COUNT, TaxonSummary};
use dioxus::prelude::*;

use crate::{
    atlas::{SHARE_SCALE, View},
    bar::pathway_class,
    radial::{LayoutNode, Polar, layout, scalar},
};

const LIFE: usize = 0;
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

#[derive(Default)]
struct CountCache {
    filter: Option<Filter>,
    children: HashMap<usize, Vec<TaxonSummary>>,
    roots: HashMap<usize, TaxonSummary>,
}

impl CountCache {
    /// Sets the filter and discards counts for a different selection.
    fn set_filter(&mut self, filter: Option<Filter>) {
        if self.filter != filter {
            self.filter = filter;
            self.children.clear();
            self.roots.clear();
        }
    }

    fn children(&mut self, atlas: &Atlas, parent: usize) -> &[TaxonSummary] {
        self.children
            .entry(parent)
            .or_insert_with(|| atlas.child_summaries(parent, self.filter.as_ref()))
    }

    fn root_counts(&mut self, atlas: &Atlas, root: usize) -> Counts {
        let summary = self
            .roots
            .entry(root)
            .or_insert_with(|| atlas.taxon_summary(root, self.filter.as_ref()));
        Counts::from(&*summary)
    }

    fn has_children(&self, atlas: &Atlas, taxon: usize) -> bool {
        self.children.get(&taxon).map_or_else(
            || !atlas.children(taxon).is_empty(),
            |children| !children.is_empty(),
        )
    }
}

#[derive(Default)]
struct Disclosure {
    expanded: HashMap<usize, bool>,
    caps: HashMap<usize, usize>,
}

impl Disclosure {
    fn cap(&self, parent: usize) -> usize {
        self.caps.get(&parent).copied().unwrap_or(CHILD_STEP)
    }

    fn show_more(&mut self, parent: usize) {
        *self.caps.entry(parent).or_insert(CHILD_STEP) += CHILD_STEP;
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NodeKind {
    Taxon(usize),
    More { parent: usize, hidden: usize },
}

impl NodeKind {
    fn on_path(self, lineage: &[usize]) -> bool {
        matches!(self, Self::Taxon(taxon) if lineage.contains(&taxon))
    }

    fn key(self) -> String {
        match self {
            Self::Taxon(taxon) => taxon.to_string(),
            Self::More { parent, .. } => format!("more-{parent}"),
        }
    }
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
struct Counts {
    structures: usize,
    shares: [usize; PATHWAY_COUNT],
}

impl From<&TaxonSummary> for Counts {
    fn from(summary: &TaxonSummary) -> Self {
        Self {
            structures: summary.structures,
            shares: summary.shares,
        }
    }
}

impl Counts {
    fn across_taxa(summaries: &[TaxonSummary]) -> Self {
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

#[derive(PartialEq)]
struct VisibleNode {
    kind: NodeKind,
    counts: Counts,
    layout: LayoutNode,
    expandable: bool,
}

/// Opens the largest eligible clades without exceeding the budget of drawn leaves.
fn initial_expansions(
    atlas: &Atlas,
    cache: &mut CountCache,
    root: usize,
    leaf_budget: usize,
) -> HashSet<usize> {
    let mut open = HashSet::new();
    let mut candidates = BinaryHeap::from([(0, Reverse(root))]);
    let mut leaves = 1;
    while leaves < leaf_budget {
        let Some((_, Reverse(taxon))) = candidates.pop() else {
            break;
        };
        if atlas.children(taxon).is_empty() {
            continue;
        }
        let children = cache.children(atlas, taxon);
        let visible = children.len().min(CHILD_STEP);
        let aggregate = usize::from(visible < children.len());
        let expanded_leaves = leaves - 1 + visible + aggregate;
        if visible == 0 || expanded_leaves > leaf_budget {
            continue;
        }
        leaves = expanded_leaves;
        open.insert(taxon);
        candidates.extend(
            children[..visible]
                .iter()
                .filter(|child| !atlas.children(child.taxon).is_empty())
                .map(|child| (child.structures, Reverse(child.taxon))),
        );
    }
    open
}

/// Emits real and aggregate nodes in preorder under the current disclosure.
fn visible_nodes(
    atlas: &Atlas,
    cache: &mut CountCache,
    root: usize,
    defaults: &HashSet<usize>,
    disclosure: &Disclosure,
) -> Vec<VisibleNode> {
    let mut nodes = Vec::new();
    let mut pending = vec![(
        NodeKind::Taxon(root),
        cache.root_counts(atlas, root),
        None,
        0,
    )];
    while let Some((kind, counts, parent, depth)) = pending.pop() {
        let mut expandable = false;
        let mut leaf = true;
        if let NodeKind::Taxon(taxon) = kind {
            expandable = cache.has_children(atlas, taxon);
            let open = disclosure
                .expanded
                .get(&taxon)
                .copied()
                .unwrap_or_else(|| defaults.contains(&taxon));
            if expandable && open {
                let children = cache.children(atlas, taxon);
                let cap = children.len().min(disclosure.cap(taxon));
                let (shown, hidden) = children.split_at(cap);
                leaf = shown.is_empty();
                expandable = !leaf;
                let parent = Some(nodes.len());
                if !hidden.is_empty() {
                    pending.push((
                        NodeKind::More {
                            parent: taxon,
                            hidden: hidden.len(),
                        },
                        Counts::across_taxa(hidden),
                        parent,
                        depth + 1,
                    ));
                }
                pending.extend(shown.iter().rev().map(|child| {
                    (
                        NodeKind::Taxon(child.taxon),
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
    root: Signal<usize>,
    disclosure: Signal<Disclosure>,
    view: View,
}

impl Actions {
    fn focus(mut self, taxon: usize) {
        self.disclosure.set(Disclosure::default());
        self.root.set(taxon);
    }
}

#[component]
pub(crate) fn Dendrogram() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let root = use_signal(|| LIFE);
    let disclosure = use_signal(Disclosure::default);
    let actions = Actions {
        root,
        disclosure,
        view,
    };
    let cache = use_hook(|| Rc::new(RefCell::new(CountCache::default())));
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
    let defaults = use_memo({
        let atlas = Rc::clone(&atlas);
        let cache = Rc::clone(&cache);
        move || {
            let filter = view.chemistry_filter(atlas.index());
            let mut cache = cache.borrow_mut();
            cache.set_filter(filter);
            initial_expansions(&atlas, &mut cache, root(), LEAF_BUDGET)
        }
    });
    let drawing = use_memo({
        let atlas = Rc::clone(&atlas);
        move || {
            let defaults = defaults.read();
            let filter = view.chemistry_filter(atlas.index());
            let mut cache = cache.borrow_mut();
            cache.set_filter(filter);
            Drawing::new(visible_nodes(
                &atlas,
                &mut cache,
                root(),
                &defaults,
                &disclosure.read(),
            ))
        }
    });
    let index = atlas.index();
    let root = root();
    let crumbs = atlas.lineage(root);
    let selected = view.selected_taxon();
    let selected_path = selected
        .map(|taxon| atlas.lineage(taxon))
        .unwrap_or_default();
    let drawing = drawing.read();
    let side = 2.0 * VIEWBOX_HALF;

    rsx! {
        section { class: "card dendrogram",
            h2 { "Tree of life" }
            p { class: "hint",
                "Select a name to filter the atlas. Use the dots to open or close clades, or double-click a taxon to focus on it."
            }
            nav { class: "dendrogram-controls", aria_label: "Focus lineage",
                for ancestor in crumbs {
                    button {
                        key: "{ancestor}",
                        class: "link",
                        aria_current: if ancestor == root { "location" },
                        onclick: move |_| actions.focus(ancestor),
                        {index.taxa[ancestor].name.as_str()}
                    }
                }
            }
            div { class: "controls",
                if let Some(taxon) = selected {
                    button { onclick: move |_| actions.focus(taxon), "Focus on {index.taxa[taxon].name}" }
                }
                button { onclick: move |_| actions.focus(LIFE), "Reset" }
            }
            svg {
                class: "dendrogram-graphic",
                view_box: "-{VIEWBOX_HALF} -{VIEWBOX_HALF} {side} {side}",
                "aria-label": "Circular dendrogram rooted at {index.taxa[root].name}",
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
    Toggle { taxon: usize, leaf: bool },
    Select(usize),
    More(usize),
}

impl NodeAction {
    fn run(self, mut actions: Actions) {
        match self {
            Self::Toggle { taxon, leaf } => {
                actions.disclosure.write().expanded.insert(taxon, leaf);
            }
            Self::Select(taxon) => actions.view.select_taxon(taxon),
            Self::More(parent) => actions.disclosure.write().show_more(parent),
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
    let (name, description, selection, focus) = match node.kind {
        NodeKind::Taxon(taxon) => {
            let record = &index.taxa[taxon];
            (
                record.name.as_str(),
                format!("{} ({}) · {count} structures", record.name, record.rank),
                NodeAction::Select(taxon),
                Some(taxon),
            )
        }
        NodeKind::More { parent, hidden } => {
            grouped_name = format!("{hidden} more");
            (
                grouped_name.as_str(),
                format!("{hidden} more taxa · {count} structures counted across those taxa"),
                NodeAction::More(parent),
                None,
            )
        }
    };
    let class = if selected.is_some() && selected == focus {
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
                if let Some(taxon) = focus {
                    actions.focus(taxon);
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
        NodeKind::Taxon(taxon) if node.expandable && node.layout.leaf => (
            "dendrogram-dot collapsed",
            COLLAPSED_RADIUS,
            "Expand",
            NodeAction::Toggle { taxon, leaf: true },
        ),
        NodeKind::Taxon(taxon) if node.expandable => (
            "dendrogram-dot",
            DOT_RADIUS,
            "Collapse",
            NodeAction::Toggle { taxon, leaf: false },
        ),
        NodeKind::Taxon(_) => ("dendrogram-dot", DOT_RADIUS, "Select", selection),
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
    use std::collections::HashSet;

    use biosynthesizer_atlas::{Atlas, Index, PATHWAY_COUNT, Source, Taxon};

    use dioxus::prelude::dioxus_core::TemplateNode;

    use super::{
        CountCache, Disclosure, Filter, NodeKind, initial_expansions, svg_title, visible_nodes,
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

    fn make_atlas(taxa: &[(Option<usize>, &[u32])], structure_count: usize) -> Atlas {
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
        let index = Index {
            source: Source {
                title: String::new(),
                link: String::new(),
                licence: String::new(),
                pairs: pair_count,
                organisms: 0,
            },
            pathways: Vec::new(),
            origins: Vec::new(),
            taxa,
            structure_count,
            chunk_size: structure_count,
            wikidata_shards: 1,
            has_space: false,
        };
        Atlas::new(index, &pairs, vec![0; structure_count * PATHWAY_COUNT])
            .expect("atlas fixture fits together")
    }

    #[test]
    fn overview_expands_the_largest_clade_that_fits_and_recounts_after_filtering() {
        let atlas = make_atlas(
            &[
                (None, &[0, 1, 2, 3, 4, 5]),
                (Some(0), &[0, 1, 2, 3]),
                (Some(0), &[4, 5]),
                (Some(1), &[0, 1]),
                (Some(1), &[2, 3]),
                (Some(2), &[4]),
                (Some(2), &[5]),
            ],
            6,
        );
        let mut cache = CountCache::default();
        assert_eq!(
            initial_expansions(&atlas, &mut cache, 0, 3),
            HashSet::from([0, 1])
        );
        cache.set_filter(Some(Filter::origin(4..6)));
        assert_eq!(
            initial_expansions(&atlas, &mut cache, 0, 3),
            HashSet::from([0, 2])
        );
    }

    #[test]
    fn capped_children_are_grouped_until_the_parent_is_expanded_in_place() {
        let structure = [0];
        let mut taxa = vec![(None, structure.as_slice())];
        taxa.extend(core::iter::repeat_n((Some(0), structure.as_slice()), 32));
        let atlas = make_atlas(&taxa, 1);
        let mut cache = CountCache::default();
        let defaults = HashSet::from([0]);
        let mut disclosure = Disclosure::default();
        let nodes = visible_nodes(&atlas, &mut cache, 0, &defaults, &disclosure);
        let aggregate = nodes
            .last()
            .expect("an aggregate follows the visible children");
        assert_eq!(
            aggregate.kind,
            NodeKind::More {
                parent: 0,
                hidden: 2
            }
        );
        assert_eq!(aggregate.counts.structures, 2);
        disclosure.show_more(0);
        let nodes = visible_nodes(&atlas, &mut cache, 0, &defaults, &disclosure);
        assert_eq!(
            nodes.last().expect("last child is visible").kind,
            NodeKind::Taxon(32)
        );
        assert_eq!(nodes[0].counts.structures, 1);
    }
}
