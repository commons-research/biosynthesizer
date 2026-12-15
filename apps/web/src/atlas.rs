//! The page that explores a structure-organism atlas by biosynthetic origin and by taxonomy.

use core::ops::Range;
use std::{collections::HashSet, rc::Rc};

use biosynthesizer_atlas::{Atlas, AtlasError, Detail, Index, TaxonSummary};
use dioxus::prelude::*;
use gloo_net::http::Request;

use crate::bar::{Legend, Segment, ShareBar};

const ROWS_SHOWN: usize = 60;
const PAGE_STRUCTURES: usize = 25;
const SEARCH_MATCHES: usize = 20;
const SHARE_SCALE: usize = 255;

#[derive(Debug, thiserror::Error)]
enum LoadError {
    #[error("could not fetch `{file}`, {source}")]
    Fetch {
        file: String,
        #[source]
        source: gloo_net::Error,
    },
    #[error("`{file}` answered with status {status}")]
    Status { file: String, status: u16 },
    #[error(transparent)]
    Atlas(#[from] AtlasError),
}

async fn fetch(file: &str) -> Result<gloo_net::http::Response, LoadError> {
    let failed = |source| LoadError::Fetch {
        file: file.to_owned(),
        source,
    };
    let response = Request::get(file).send().await.map_err(failed)?;
    if response.ok() {
        Ok(response)
    } else {
        Err(LoadError::Status {
            file: file.to_owned(),
            status: response.status(),
        })
    }
}

async fn load_atlas() -> Result<Atlas, LoadError> {
    let failed = |file: &str| {
        let file = file.to_owned();
        move |source| LoadError::Fetch { file, source }
    };
    let index: Index = fetch("atlas/index.json")
        .await?
        .json()
        .await
        .map_err(failed("atlas/index.json"))?;
    let pairs = fetch("atlas/pairs.bin")
        .await?
        .binary()
        .await
        .map_err(failed("atlas/pairs.bin"))?;
    let shares = fetch("atlas/shares.bin")
        .await?
        .binary()
        .await
        .map_err(failed("atlas/shares.bin"))?;
    Ok(Atlas::new(index, &pairs, shares)?)
}

/// Loads the details of `structures`, fetching each detail file once.
async fn load_details(atlas: &Atlas, structures: &[usize]) -> Result<Vec<Detail>, LoadError> {
    let chunk_size = atlas.index().chunk_size.max(1);
    let mut loaded: Option<(usize, Vec<Detail>)> = None;
    let mut details = Vec::with_capacity(structures.len());
    for &structure in structures {
        let chunk = structure / chunk_size;
        if loaded.as_ref().is_none_or(|(current, _)| *current != chunk) {
            let file = format!("atlas/structures/{chunk}.json");
            let content = fetch(&file)
                .await?
                .json()
                .await
                .map_err(|source| LoadError::Fetch { file, source })?;
            loaded = Some((chunk, content));
        }
        if let Some(detail) = loaded
            .as_ref()
            .and_then(|(_, content)| content.get(structure % chunk_size))
        {
            details.push(detail.clone());
        }
    }
    Ok(details)
}

/// A node of the biosynthetic hierarchy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Origin {
    Set(usize),
    Formula(usize),
}

impl Origin {
    fn structures(self, index: &Index) -> Range<usize> {
        match self {
            Self::Set(set) => index.sets[set].structures.clone(),
            Self::Formula(formula) => index.formulas[formula].structures.clone(),
        }
    }

    fn label(self, index: &Index) -> &str {
        match self {
            Self::Set(set) => &index.sets[set].label,
            Self::Formula(formula) => &index.formulas[formula].label,
        }
    }
}

/// What the user has selected and opened.
#[derive(Clone, Copy)]
struct View {
    taxon: Signal<Option<usize>>,
    origin: Signal<Option<Origin>>,
    open_taxa: Signal<HashSet<usize>>,
    open_sets: Signal<HashSet<usize>>,
    page: Signal<usize>,
}

#[component]
pub(crate) fn Explorer() -> Element {
    let atlas = use_resource(|| async {
        load_atlas()
            .await
            .map(Rc::new)
            .map_err(|error| error.to_string())
    });
    match &*atlas.read() {
        None => rsx! {
            section { class: "card",
                p { class: "hint", "Loading the atlas." }
            }
        },
        Some(Err(error)) => rsx! {
            section { class: "card",
                p { class: "notice", "The atlas could not be loaded. {error}" }
            }
        },
        Some(Ok(atlas)) => rsx! {
            Loaded { atlas: atlas.clone() }
        },
    }
}

#[component]
fn Loaded(atlas: Rc<Atlas>) -> Element {
    let atlas = use_context_provider(|| atlas);
    let mut view = use_context_provider(|| View {
        taxon: Signal::new(None),
        origin: Signal::new(None),
        open_taxa: Signal::new(HashSet::new()),
        open_sets: Signal::new(HashSet::new()),
        page: Signal::new(0),
    });
    let index = atlas.index();
    let source = &index.source;
    let taxon_name = (view.taxon)().map(|taxon| index.taxa[taxon].name.clone());
    let origin_label = (view.origin)().map(|origin| origin.label(index).to_owned());
    rsx! {
        section { class: "card",
            h2 { "Chemical tree of life" }
            p { class: "hint",
                "{index.structure_count} structures found in {source.organisms} organisms, {source.pairs} structure-organism pairs from "
                a { href: "https://doi.org/{source.doi}", "{source.title}" }
                " ({source.licence}). Selecting a node on one side recounts the other side."
            }
            Legend {}
            div { class: "controls",
                if let Some(name) = taxon_name {
                    button {
                        class: "chip",
                        onclick: move |_| {
                            view.taxon.set(None);
                            view.page.set(0);
                        },
                        "Taxon {name} ✕"
                    }
                }
                if let Some(label) = origin_label {
                    button {
                        class: "chip",
                        onclick: move |_| {
                            view.origin.set(None);
                            view.page.set(0);
                        },
                        "Origin {label} ✕"
                    }
                }
            }
        }
        div { class: "atlas",
            section { class: "card",
                h2 { "Biosynthetic origin" }
                p { class: "hint", "Pathways of the skeleton, then its building blocks. Methyl and sugar units are left out." }
                OriginTree {}
            }
            section { class: "card",
                h2 { "Taxonomy" }
                TaxonSearch {}
                div { class: "tree",
                    TaxonChildren { parent: 0, depth: 0 }
                }
            }
        }
        StructureList {}
    }
}

#[component]
fn OriginTree() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let mut view = use_context::<View>();
    let counts = use_memo({
        let atlas = atlas.clone();
        move || atlas.formula_counts((view.taxon)())
    });
    let counts = counts.read();
    let index = atlas.index();
    let set_counts: Vec<usize> = index
        .sets
        .iter()
        .map(|set| counts[set.formulas.clone()].iter().sum())
        .collect();
    let largest = set_counts.iter().copied().max().unwrap_or(0).max(1);
    let mut rows: Vec<(usize, String, usize)> = index
        .sets
        .iter()
        .enumerate()
        .map(|(set, entry)| (set, entry.label.clone(), set_counts[set]))
        .filter(|&(_, _, count)| count > 0)
        .collect();
    rows.sort_by_key(|row| core::cmp::Reverse(row.2));
    rsx! {
        div { class: "tree",
            for (set , label , count) in rows {
                div {
                    key: "{set}",
                    class: if (view.origin)() == Some(Origin::Set(set)) { "row selected" } else { "row" },
                    button {
                        class: "toggle",
                        onclick: move |_| {
                            let mut open = view.open_sets.write();
                            if !open.remove(&set) {
                                open.insert(set);
                            }
                        },
                        if view.open_sets.read().contains(&set) {
                            "▾"
                        } else {
                            "▸"
                        }
                    }
                    span {
                        class: "name",
                        title: label.clone(),
                        onclick: move |_| {
                            view.origin.set(Some(Origin::Set(set)));
                            view.page.set(0);
                        },
                        {label.clone()}
                    }
                    span { class: "count", "{count}" }
                    Meter { value: count, largest }
                }
                if view.open_sets.read().contains(&set) {
                    FormulaRows { set, largest: set_counts[set] }
                }
            }
        }
    }
}

#[component]
fn FormulaRows(set: usize, largest: usize) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let mut view = use_context::<View>();
    let mut shown = use_signal(|| ROWS_SHOWN);
    let counts = use_memo({
        let atlas = atlas.clone();
        move || atlas.formula_counts((view.taxon)())
    });
    let counts = counts.read();
    let index = atlas.index();
    let mut rows: Vec<(usize, String, usize)> = index.sets[set]
        .formulas
        .clone()
        .map(|formula| {
            (
                formula,
                index.formulas[formula].label.clone(),
                counts[formula],
            )
        })
        .filter(|&(_, _, count)| count > 0)
        .collect();
    rows.sort_by_key(|row| core::cmp::Reverse(row.2));
    let hidden = rows.len().saturating_sub(shown());
    rows.truncate(shown());
    rsx! {
        for (formula , label , count) in rows {
            div {
                key: "{formula}",
                class: if (view.origin)() == Some(Origin::Formula(formula)) { "row nested selected" } else { "row nested" },
                span {
                    class: "name",
                    title: label.clone(),
                    onclick: move |_| {
                        view.origin.set(Some(Origin::Formula(formula)));
                        view.page.set(0);
                    },
                    {label.clone()}
                }
                span { class: "count", "{count}" }
                Meter { value: count, largest }
            }
        }
        if hidden > 0 {
            button { class: "link nested", onclick: move |_| shown += ROWS_SHOWN, "Show more of {hidden} formulas" }
        }
    }
}

/// A bar whose length is `value` relative to `largest`.
#[component]
fn Meter(value: usize, largest: usize) -> Element {
    rsx! {
        div { class: "meter",
            span { style: "flex-grow: {value}" }
            span { class: "rest", style: "flex-grow: {largest.saturating_sub(value)}" }
        }
    }
}

#[component]
fn TaxonSearch() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let mut view = use_context::<View>();
    let mut query = use_signal(String::new);
    let needle = query.read().trim().to_lowercase();
    let matches: Vec<(usize, String, String)> = if needle.len() < 3 {
        Vec::new()
    } else {
        atlas
            .index()
            .taxa
            .iter()
            .enumerate()
            .filter(|(_, taxon)| taxon.name.to_lowercase().contains(&needle))
            .take(SEARCH_MATCHES)
            .map(|(position, taxon)| (position, taxon.name.clone(), taxon.rank.clone()))
            .collect()
    };
    rsx! {
        input {
            r#type: "search",
            placeholder: "Find a taxon, such as Gentiana",
            value: "{query}",
            oninput: move |event| query.set(event.value()),
        }
        if !matches.is_empty() {
            div { class: "matches",
                for (taxon , name , rank) in matches {
                    button {
                        key: "{taxon}",
                        class: "link",
                        onclick: {
                            let atlas = atlas.clone();
                            move |_| {
                                view.open_taxa.write().extend(atlas.lineage(taxon));
                                view.taxon.set(Some(taxon));
                                view.page.set(0);
                                query.set(String::new());
                            }
                        },
                        "{name} "
                        span { class: "rank", {rank} }
                    }
                }
            }
        }
    }
}

/// The taxa directly below `parent`, each followed by its own children when it is open.
#[component]
fn TaxonChildren(parent: usize, depth: usize) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let mut view = use_context::<View>();
    let mut shown = use_signal(|| ROWS_SHOWN);
    let summaries = use_memo({
        let atlas = atlas.clone();
        move || {
            let filter = (view.origin)().map(|origin| origin.structures(atlas.index()));
            atlas.child_summaries(parent, filter.as_ref())
        }
    });
    let summaries = summaries.read();
    let index = atlas.index();
    let hidden = summaries.len().saturating_sub(shown());
    let rows: Vec<(TaxonSummary, String, String, bool)> = summaries
        .iter()
        .take(shown())
        .map(|summary| {
            let taxon = &index.taxa[summary.taxon];
            (
                summary.clone(),
                taxon.name.clone(),
                taxon.rank.clone(),
                !atlas.children(summary.taxon).is_empty(),
            )
        })
        .collect();
    rsx! {
        for (summary , name , rank , has_children) in rows {
            div {
                key: "{summary.taxon}",
                class: if (view.taxon)() == Some(summary.taxon) { "row selected" } else { "row" },
                style: "padding-left: {depth}rem",
                if has_children {
                    button {
                        class: "toggle",
                        onclick: move |_| {
                            let mut open = view.open_taxa.write();
                            if !open.remove(&summary.taxon) {
                                open.insert(summary.taxon);
                            }
                        },
                        if view.open_taxa.read().contains(&summary.taxon) {
                            "▾"
                        } else {
                            "▸"
                        }
                    }
                } else {
                    span { class: "toggle" }
                }
                span {
                    class: "name",
                    onclick: move |_| {
                        view.taxon.set(Some(summary.taxon));
                        view.page.set(0);
                    },
                    {name}
                    " "
                    span { class: "rank", {rank} }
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
            if has_children && view.open_taxa.read().contains(&summary.taxon) {
                TaxonChildren { parent: summary.taxon, depth: depth + 1 }
            }
        }
        if hidden > 0 {
            button {
                class: "link",
                style: "padding-left: {depth + 1}rem",
                onclick: move |_| shown += ROWS_SHOWN,
                "Show more of {hidden} taxa"
            }
        }
    }
}

/// Splits a summary such as `shikimate:9;acetate:6` into bar segments.
fn segments(pathways: &str) -> Vec<Segment> {
    pathways
        .split(';')
        .filter_map(|entry| {
            let (pathway, carbons) = entry.rsplit_once(':')?;
            Some(Segment {
                pathway: pathway.to_owned(),
                weight: carbons.parse().ok()?,
            })
        })
        .collect()
}

#[component]
fn StructureList() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let mut view = use_context::<View>();
    let listed = use_memo({
        let atlas = atlas.clone();
        move || {
            let filter = (view.origin)().map(|origin| origin.structures(atlas.index()));
            atlas.structures((view.taxon)(), filter.as_ref())
        }
    });
    let details = use_resource({
        let atlas = atlas.clone();
        move || {
            let atlas = atlas.clone();
            let wanted: Vec<usize> = listed
                .read()
                .iter()
                .copied()
                .skip((view.page)() * PAGE_STRUCTURES)
                .take(PAGE_STRUCTURES)
                .collect();
            async move {
                load_details(&atlas, &wanted)
                    .await
                    .map_err(|error| error.to_string())
            }
        }
    });
    let total = listed.read().len();
    let page_count = total.div_ceil(PAGE_STRUCTURES);
    let page = (view.page)();
    rsx! {
        section { class: "card",
            div { class: "table-header",
                h2 { "{total} structures" }
                if page_count > 1 {
                    button { disabled: page == 0, onclick: move |_| view.page -= 1, "Previous" }
                    span { "Page {page + 1} of {page_count}" }
                    button { disabled: page + 1 >= page_count, onclick: move |_| view.page += 1, "Next" }
                }
            }
            match &*details.read() {
                None => rsx! {
                    p { class: "hint", "Loading structures." }
                },
                Some(Err(error)) => rsx! {
                    p { class: "notice", {error.clone()} }
                },
                Some(Ok(details)) => rsx! {
                    table { class: "results compact",
                        thead {
                            tr {
                                th { "Name" }
                                th { "SMILES" }
                                th { "Pathways" }
                                th { "Carbons per pathway" }
                                th { "Blocks" }
                            }
                        }
                        tbody {
                            for detail in details.iter().cloned() {
                                tr { key: "{detail.wikidata}",
                                    td { title: "{detail.name}",
                                        a { href: "https://www.wikidata.org/wiki/{detail.wikidata}", target: "_blank",
                                            if detail.name.is_empty() {
                                                {detail.wikidata.clone()}
                                            } else {
                                                {detail.name.clone()}
                                            }
                                        }
                                    }
                                    td { class: "smiles", title: "{detail.smiles}", {detail.smiles.clone()} }
                                    td {
                                        ShareBar { segments: segments(&detail.pathways), remainder: 0 }
                                    }
                                    td { title: "{detail.pathways}", {detail.pathways.clone()} }
                                    td { title: "{detail.blocks}", {detail.blocks.clone()} }
                                }
                            }
                        }
                    }
                },
            }
        }
    }
}
