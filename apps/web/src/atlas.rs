//! The page that explores a structure-organism atlas by biosynthetic origin and by taxonomy.

use std::{
    collections::{HashMap, HashSet},
    rc::Rc,
};

use biosynthesizer_atlas::{
    Atlas, AtlasError, Detail, Filter, Index, TaxonSummary, wikidata_shard,
};
use dioxus::prelude::*;
use gloo_net::http::Request;

use crate::{
    bar::{Legend, Segment, ShareBar},
    compound::page_fragment,
    dendrogram::Dendrogram,
    space::SpaceView,
    structure::StructureThumbnail,
};

const ROWS_SHOWN: usize = 60;
const PAGE_STRUCTURES: usize = 25;
const SEARCH_MATCHES: usize = 20;
const ORGANISMS_SHOWN: usize = 50;
pub(crate) const SHARE_SCALE: usize = 255;

#[derive(Debug, thiserror::Error)]
pub(crate) enum LoadError {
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

/// Fetches `file`, a path below the page, and refuses any answer but a success.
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

/// Fetches the bytes of `file`, a path below the page.
pub(crate) async fn fetch_bytes(file: &str) -> Result<Vec<u8>, LoadError> {
    fetch(file)
        .await?
        .binary()
        .await
        .map_err(|source| LoadError::Fetch {
            file: file.to_owned(),
            source,
        })
}

async fn load_atlas() -> Result<Atlas, LoadError> {
    let file = "atlas/index.json";
    let index: Index = fetch(file)
        .await?
        .json()
        .await
        .map_err(|source| LoadError::Fetch {
            file: file.to_owned(),
            source,
        })?;
    let pairs = fetch_bytes("atlas/pairs.bin").await?;
    let shares = fetch_bytes("atlas/shares.bin").await?;
    Ok(Atlas::new(index, &pairs, shares)?)
}

/// Loads one detail file, which holds the structures from `chunk` times the chunk size on.
pub(crate) async fn load_chunk(chunk: usize) -> Result<Vec<Detail>, LoadError> {
    let file = format!("atlas/structures/{chunk}.json");
    fetch(&file)
        .await?
        .json()
        .await
        .map_err(|source| LoadError::Fetch { file, source })
}

/// Loads the details of `structures`, fetching each detail file once.
async fn load_details(atlas: &Atlas, structures: &[usize]) -> Result<Vec<Detail>, LoadError> {
    let chunk_size = atlas.index().chunk_size.max(1);
    let mut loaded: Option<(usize, Vec<Detail>)> = None;
    let mut details = Vec::with_capacity(structures.len());
    for &structure in structures {
        let chunk = structure / chunk_size;
        if loaded.as_ref().is_none_or(|(current, _)| *current != chunk) {
            loaded = Some((chunk, load_chunk(chunk).await?));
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

/// What narrows the atlas on the chemistry side.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Chemistry {
    /// Position of a node in the biosynthetic hierarchy of the index.
    Origin(usize),
    /// The structures inside a region marked on the chemical-space view.
    Region(Filter),
}

impl Chemistry {
    /// Position of the node of the biosynthetic hierarchy a selection names, if it names one.
    const fn origin(chemistry: Option<&Self>) -> Option<usize> {
        match chemistry {
            Some(Self::Origin(origin)) => Some(*origin),
            _ => None,
        }
    }

    /// The structures this selection keeps.
    fn filter(&self, index: &Index) -> Filter {
        match self {
            Self::Origin(origin) => Filter::origin(index.origins[*origin].structures.clone()),
            Self::Region(region) => region.clone(),
        }
    }
}

/// What the user has selected and opened.
#[derive(Clone, Copy)]
pub(crate) struct View {
    taxon: Signal<Option<usize>>,
    chemistry: Signal<Option<Chemistry>>,
    open_taxa: Signal<HashSet<usize>>,
    open_origins: Signal<HashSet<usize>>,
    page: Signal<usize>,
}

/// The structures of the selection in ascending order, which the gallery lists and the chemical-space view lights.
#[derive(Clone, Copy)]
pub(crate) struct Listed(pub(crate) Memo<Vec<usize>>);

impl View {
    pub(crate) fn selected_taxon(self) -> Option<usize> {
        (self.taxon)()
    }

    pub(crate) fn select_taxon(mut self, taxon: usize) {
        self.taxon.set(Some(taxon));
        self.page.set(0);
    }

    /// Position of the selected node in the biosynthetic hierarchy, if a node is selected.
    pub(crate) fn selected_origin(self) -> Option<usize> {
        Chemistry::origin(self.chemistry.read().as_ref())
    }

    /// The same, read without making the caller follow the selection.
    pub(crate) fn peek_origin(self) -> Option<usize> {
        Chemistry::origin(self.chemistry.peek().as_ref())
    }

    /// The marked region, if one is selected.
    fn region(self) -> Option<Filter> {
        match &*self.chemistry.read() {
            Some(Chemistry::Region(region)) => Some(region.clone()),
            _ => None,
        }
    }

    /// The structures the chemistry side of the selection keeps, all of them without a selection.
    pub(crate) fn chemistry_filter(self, index: &Index) -> Option<Filter> {
        self.chemistry
            .read()
            .as_ref()
            .map(|chemistry| chemistry.filter(index))
    }

    /// Narrows the atlas to one node of the biosynthetic hierarchy, in place of any region.
    fn select_origin(mut self, origin: usize) {
        self.chemistry.set(Some(Chemistry::Origin(origin)));
        self.page.set(0);
    }

    /// Narrows the atlas to the structures of a region, in place of any node of the biosynthetic hierarchy.
    pub(crate) fn select_region(mut self, structures: Vec<usize>) {
        self.chemistry
            .set(Some(Chemistry::Region(Filter::region(structures))));
        self.page.set(0);
    }

    /// Drops the node or the region that narrows the atlas on the chemistry side.
    fn clear_chemistry(mut self) {
        self.chemistry.set(None);
        self.page.set(0);
    }

    /// Drops the region, and leaves a selected node of the biosynthetic hierarchy as it is.
    pub(crate) fn clear_region(self) {
        if self.region().is_some() {
            self.clear_chemistry();
        }
    }
}

/// The atlas or the reason it could not be loaded, shared by every part of the page that shows it.
type AtlasLoad = Result<Rc<Atlas>, Rc<LoadError>>;

/// The atlas, fetched once, when the first part of the page that shows it asks for it.
#[derive(Clone, Copy)]
pub(crate) struct AtlasLoader {
    wanted: Signal<bool>,
    atlas: Resource<Option<AtlasLoad>>,
}

/// Provides the loader to the components below the caller, without fetching anything yet.
pub(crate) fn use_atlas_loader() {
    let wanted = use_signal(|| false);
    let atlas = use_resource(move || {
        let wanted = wanted();
        async move {
            if !wanted {
                return None;
            }
            Some(load_atlas().await.map(Rc::new).map_err(Rc::new))
        }
    });
    use_context_provider(|| AtlasLoader { wanted, atlas });
}

/// Asks for the atlas and returns it once it has arrived.
fn use_atlas() -> Option<AtlasLoad> {
    let mut loader = use_context::<AtlasLoader>();
    use_effect(move || {
        if !*loader.wanted.peek() {
            loader.wanted.set(true);
        }
    });
    loader.atlas.read().clone().flatten()
}

/// Looks up the structure the Wikidata item `wikidata` names and returns the organisms it was reported in, or `None` outside the atlas.
async fn find_organisms(atlas: &Atlas, wikidata: &str) -> Result<Option<Vec<usize>>, LoadError> {
    let Some(shard) = wikidata_shard(wikidata, atlas.index().wikidata_shards) else {
        return Ok(None);
    };
    let file = format!("atlas/wikidata/{shard}.json");
    let positions: HashMap<String, usize> = fetch(&file)
        .await?
        .json()
        .await
        .map_err(|source| LoadError::Fetch { file, source })?;
    Ok(positions
        .get(wikidata)
        .map(|&structure| atlas.organisms(structure)))
}

/// The organisms the atlas reports the Wikidata item `wikidata` in, each with its lineage.
#[component]
pub(crate) fn Organisms(wikidata: String) -> Element {
    let list = match use_atlas() {
        None => rsx! {
            p { class: "hint", "Loading the atlas to find the organisms." }
        },
        Some(Err(error)) => rsx! {
            p { class: "notice", "The atlas could not be loaded. {error}" }
        },
        Some(Ok(atlas)) => rsx! {
            OrganismList { key: "{wikidata}", atlas, wikidata: wikidata.clone() }
        },
    };
    rsx! {
        h3 { "Organisms" }
        {list}
    }
}

#[component]
fn OrganismList(atlas: Rc<Atlas>, wikidata: String) -> Element {
    let mut shown = use_signal(|| ORGANISMS_SHOWN);
    let organisms = use_resource({
        let atlas = atlas.clone();
        move || {
            let atlas = atlas.clone();
            let wikidata = wikidata.clone();
            async move { find_organisms(&atlas, &wikidata).await.map_err(Rc::new) }
        }
    });
    let source = &atlas.index().source;
    let taxa = &atlas.index().taxa;
    let lookup = organisms.read();
    let organisms = match &*lookup {
        None => {
            return rsx! {
                p { class: "hint", "Looking up the organisms." }
            };
        }
        Some(Err(error)) => {
            return rsx! {
                p { class: "notice", "The organisms could not be looked up. {error}" }
            };
        }
        Some(Ok(None)) => {
            return rsx! {
                p { class: "hint", "This structure is not in the atlas." }
            };
        }
        Some(Ok(Some(organisms))) => organisms,
    };
    let hidden = organisms.len().saturating_sub(shown());
    rsx! {
        p { class: "hint",
            "Reported in {organisms.len()} organisms, after "
            a { href: "{source.link}", target: "_blank", rel: "noopener", "{source.title}" }
            " ({source.licence})."
        }
        ul { class: "organisms",
            for &taxon in organisms.iter().take(shown()) {
                li { key: "{taxon}",
                    if let Some(item) = &taxa[taxon].wikidata {
                        a {
                            href: "https://www.wikidata.org/wiki/{item}",
                            target: "_blank",
                            rel: "noopener",
                            "{taxa[taxon].name}"
                        }
                    } else {
                        "{taxa[taxon].name}"
                    }
                    span { class: "hint",
                        {
                            atlas
                                .lineage(taxon)
                                .iter()
                                .skip(1)
                                .filter(|&&ancestor| ancestor != taxon)
                                .map(|&ancestor| taxa[ancestor].name.as_str())
                                .collect::<Vec<_>>()
                                .join(" > ")
                        }
                    }
                }
            }
        }
        if hidden > 0 {
            button { class: "link", onclick: move |_| shown += ORGANISMS_SHOWN, "Show more of {hidden} organisms" }
        }
    }
}

#[component]
pub(crate) fn Explorer() -> Element {
    match use_atlas() {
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
        chemistry: Signal::new(None),
        open_taxa: Signal::new(HashSet::new()),
        open_origins: Signal::new(HashSet::new()),
        page: Signal::new(0),
    });
    let listed = use_memo({
        let atlas = atlas.clone();
        move || {
            let filter = view.chemistry_filter(atlas.index());
            atlas.structures((view.taxon)(), filter.as_ref())
        }
    });
    use_context_provider(|| Listed(listed));
    let index = atlas.index();
    let source = &index.source;
    let taxon_name = (view.taxon)().map(|taxon| index.taxa[taxon].name.clone());
    let chemistry_label = view
        .chemistry
        .read()
        .as_ref()
        .map(|chemistry| match chemistry {
            Chemistry::Origin(origin) => format!("Origin {}", index.origins[*origin].label),
            Chemistry::Region(region) => format!("Region of {} structures", region.len()),
        });
    rsx! {
        section { class: "card",
            h2 { "Chemical tree of life" }
            p { class: "hint",
                "{index.structure_count} structures found in {source.organisms} organisms, {source.pairs} structure-organism pairs from "
                a { href: "{source.link}", "{source.title}" }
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
                if let Some(label) = chemistry_label {
                    button { class: "chip", onclick: move |_| view.clear_chemistry(), "{label} ✕" }
                }
            }
        }
        Dendrogram {}
        if index.has_space {
            SpaceView {}
        }
        div { class: "atlas",
            section { class: "card",
                h2 { "Biosynthetic origin" }
                p { class: "hint",
                    "The pathways that supply the core skeleton, then its building blocks, their numbers and the partners that hang on it through esters or ethers. Methyl and sugar units are left out."
                }
                div { class: "tree",
                    OriginChildren { parent: None, depth: 0 }
                }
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

/// The nodes of the biosynthetic hierarchy below `parent`, recounted for the selected taxon.
#[component]
fn OriginChildren(parent: Option<usize>, depth: usize) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let mut view = use_context::<View>();
    let mut shown = use_signal(|| ROWS_SHOWN);
    let counts = use_memo({
        let atlas = atlas.clone();
        move || atlas.origin_counts(&atlas.structures((view.taxon)(), view.region().as_ref()))
    });
    let counts = counts.read();
    let index = atlas.index();
    let mut rows: Vec<(usize, String, usize, bool)> = atlas
        .origin_children(parent)
        .iter()
        .map(|&origin| {
            (
                origin,
                index.origins[origin].label.clone(),
                counts[origin],
                !atlas.origin_children(Some(origin)).is_empty(),
            )
        })
        .filter(|&(_, _, count, _)| count > 0)
        .collect();
    rows.sort_by_key(|row| core::cmp::Reverse(row.2));
    let largest = parent
        .map(|parent| counts[parent])
        .or_else(|| rows.first().map(|row| row.2))
        .unwrap_or(0)
        .max(1);
    let hidden = rows.len().saturating_sub(shown());
    rows.truncate(shown());
    rsx! {
        for (origin , label , count , has_children) in rows {
            div {
                key: "{origin}",
                class: if view.selected_origin() == Some(origin) { "row selected" } else { "row" },
                style: "padding-left: {depth}rem",
                if has_children {
                    button {
                        class: "toggle",
                        onclick: move |_| {
                            let mut open = view.open_origins.write();
                            if !open.remove(&origin) {
                                open.insert(origin);
                            }
                        },
                        if view.open_origins.read().contains(&origin) {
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
                    title: label.clone(),
                    onclick: move |_| view.select_origin(origin),
                    {label.clone()}
                }
                span { class: "count", "{count}" }
                Meter { value: count, largest }
            }
            if has_children && view.open_origins.read().contains(&origin) {
                OriginChildren { parent: Some(origin), depth: depth + 1 }
            }
        }
        if hidden > 0 {
            button {
                class: "link",
                style: "padding-left: {depth + 1}rem",
                onclick: move |_| shown += ROWS_SHOWN,
                "Show more of {hidden} entries"
            }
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
                                view.select_taxon(taxon);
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
            let filter = view.chemistry_filter(atlas.index());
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
                    onclick: move |_| view.select_taxon(summary.taxon),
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

/// Address of the page of the structure `detail` records.
pub(crate) fn compound_page(detail: &Detail) -> String {
    format!(
        "#{}",
        page_fragment(&detail.smiles, &detail.name, &detail.wikidata)
    )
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
    let Listed(listed) = use_context();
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
                    Legend {}
                    div { class: "gallery",
                        for (detail , page) in details.iter().map(|detail| (detail, compound_page(detail))) {
                            article { key: "{detail.wikidata}", class: "gallery-card",
                                a {
                                    class: "gallery-drawing",
                                    href: page.as_str(),
                                    target: "_blank",
                                    tabindex: "-1",
                                    StructureThumbnail { smiles: detail.smiles.clone() }
                                }
                                a {
                                    class: "gallery-name",
                                    href: page.as_str(),
                                    target: "_blank",
                                    title: "Open the page of {detail.smiles}",
                                    if detail.name.is_empty() {
                                        {detail.wikidata.clone()}
                                    } else {
                                        {detail.name.clone()}
                                    }
                                }
                                a {
                                    class: "hint",
                                    href: "https://www.wikidata.org/wiki/{detail.wikidata}",
                                    target: "_blank",
                                    rel: "noopener",
                                    title: "{detail.wikidata} on Wikidata",
                                    "Wikidata"
                                }
                                span { class: "gallery-class", title: "{detail.class}",
                                    {detail.class.rsplit(" > ").next().unwrap_or_default().to_owned()}
                                }
                                ShareBar { segments: segments(&detail.pathways), remainder: 0 }
                                span { class: "hint", title: "{detail.pathways}", {detail.blocks.clone()} }
                            }
                        }
                    }
                },
            }
        }
    }
}
