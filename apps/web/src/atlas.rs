//! The page that explores a structure-organism atlas by class, by building blocks and by taxonomy.

use std::{collections::HashMap, rc::Rc};

use biosynthesizer_atlas::{Atlas, AtlasError, Detail, Filter, Index, wikidata_shard};
use dioxus::prelude::*;
use gloo_net::http::Request;

use crate::{
    Navigation,
    bar::{Legend, Segment, ShareBar},
    compound::page_fragment,
    dendrogram::{Dendrogram, Lead},
    hierarchy::Basis,
    lens::{Event, Lens, Tree},
    outline::{ClassOutline, ClassSummary, class_described, classes_found},
    space::SpaceView,
    structure::{Record, StructureThumbnail},
    summary::GroupSummary,
};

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
    let classes = fetch_bytes("atlas/classes.bin").await?;
    Ok(Atlas::new(index, &pairs, shares, classes)?)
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

/// What narrows the atlas beside a taxon and a class, a node of building blocks or a region, of which the selection holds one at most.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Chemistry {
    /// Position of a node in the hierarchy of building blocks of the index.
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

/// What the user has selected.
#[derive(Clone, Copy)]
pub(crate) struct View {
    taxon: Signal<Option<usize>>,
    class: Signal<Option<usize>>,
    chemistry: Signal<Option<Chemistry>>,
    page: Signal<usize>,
}

/// The structures of the selection in ascending order, which the gallery lists and the chemical-space view lights.
#[derive(Clone, Copy)]
pub(crate) struct Listed(pub(crate) Memo<Vec<usize>>);

impl View {
    pub(crate) fn selected_taxon(self) -> Option<usize> {
        (self.taxon)()
    }

    fn select_taxon(mut self, taxon: usize) {
        self.taxon.set(Some(taxon));
        self.page.set(0);
    }

    /// Drops the taxon that narrows the atlas.
    fn clear_taxon(mut self) {
        self.taxon.set(None);
        self.page.set(0);
    }

    /// Position of the selected class in the index, if a class is selected.
    pub(crate) fn selected_class(self) -> Option<usize> {
        (self.class)()
    }

    /// Narrows the atlas to one class and the classes below it, beside the rest of the selection.
    pub(crate) fn select_class(mut self, class: usize) {
        self.class.set(Some(class));
        self.page.set(0);
    }

    /// Drops the class that narrows the atlas.
    fn clear_class(mut self) {
        self.class.set(None);
        self.page.set(0);
    }

    /// Position of the selected node in the hierarchy of building blocks, if a node is selected.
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

    /// The structures the node of building blocks or the region keeps, all of them without either.
    fn marked(self, index: &Index) -> Option<Filter> {
        self.chemistry
            .read()
            .as_ref()
            .map(|chemistry| chemistry.filter(index))
    }

    /// The structures of the selected class among those `within` keeps, or what `within` keeps without a class.
    fn in_class(self, atlas: &Atlas, within: Option<Filter>) -> Option<Filter> {
        match self.selected_class() {
            Some(class) => Some(atlas.class_filter(class, within.as_ref())),
            None => within,
        }
    }

    /// The structures the class, the node of building blocks and the region keep together, all of them without any.
    fn chemistry_filter(self, atlas: &Atlas) -> Option<Filter> {
        self.in_class(atlas, self.marked(atlas.index()))
    }

    /// The structures of the selected taxon, node of building blocks and region in ascending order, which the class list counts. A class does not narrow its own list.
    pub(crate) fn class_basis(self, atlas: &Atlas) -> Vec<usize> {
        atlas.structures(self.selected_taxon(), self.marked(atlas.index()).as_ref())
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

    /// Position of the node selected in `tree`.
    pub(crate) fn selected(self, tree: Tree) -> Option<usize> {
        match tree {
            Tree::Blocks => self.selected_origin(),
            Tree::Taxonomy => self.selected_taxon(),
        }
    }

    /// Narrows the atlas to `node` of `tree`. Without a node, which stands for the whole of a tree, the node selected in that tree is dropped and a region is kept.
    pub(crate) fn select(self, tree: Tree, node: Option<usize>) {
        match (tree, node) {
            (Tree::Blocks, Some(origin)) => self.select_origin(origin),
            (Tree::Taxonomy, Some(taxon)) => self.select_taxon(taxon),
            (Tree::Blocks, None) => {
                if self.peek_origin().is_some() {
                    self.clear_chemistry();
                }
            }
            (Tree::Taxonomy, None) => self.clear_taxon(),
        }
    }

    /// What the rest of the selection leaves for `tree` to count. A node of building blocks does not narrow its own tree.
    pub(crate) fn basis(self, tree: Tree, atlas: &Atlas) -> Basis {
        match tree {
            Tree::Blocks => Basis::Blocks(atlas.structures(
                self.selected_taxon(),
                self.in_class(atlas, self.region()).as_ref(),
            )),
            Tree::Taxonomy => Basis::Taxonomy(self.chemistry_filter(atlas)),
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
                            href: "#taxon={item}",
                            title: "Show {taxa[taxon].name} in the LOTUS atlas",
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
                    if let Some(item) = &taxa[taxon].wikidata {
                        a {
                            class: "hint",
                            href: "https://www.wikidata.org/wiki/{item}",
                            target: "_blank",
                            rel: "noopener",
                            title: "{item} on Wikidata",
                            "Wikidata"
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
    let view = use_context_provider(|| View {
        taxon: Signal::new(None),
        class: Signal::new(None),
        chemistry: Signal::new(None),
        page: Signal::new(0),
    });
    let listed = use_memo({
        let atlas = atlas.clone();
        move || {
            let filter = view.chemistry_filter(&atlas);
            atlas.structures((view.taxon)(), filter.as_ref())
        }
    });
    use_context_provider(|| Listed(listed));
    let index = atlas.index();
    let lead = use_context_provider(|| Lead::new(index.has_space));
    let navigation = use_context::<Navigation>();
    let mut missing = use_signal(|| None::<String>);
    use_effect({
        let atlas = atlas.clone();
        move || {
            let Some(organism) = navigation.organism() else {
                return;
            };
            if let Some(taxon) = atlas.organism(&organism) {
                missing.set(None);
                view.select(Tree::Taxonomy, Some(taxon));
                lead.send(Event::Found(
                    Tree::Taxonomy,
                    Tree::Taxonomy.place(&atlas, taxon, None),
                ));
            } else {
                view.select(Tree::Taxonomy, None);
                missing.set(Some(organism));
            }
        }
    });
    use_effect({
        let atlas = atlas.clone();
        move || {
            let fragment = view
                .selected_taxon()
                .and_then(|taxon| atlas.index().taxa[taxon].wikidata.as_ref())
                .map(|item| format!("taxon={item}"))
                .unwrap_or_default();
            navigation.set_atlas_fragment(fragment);
        }
    });
    let lenses = lead.lenses();
    let source = &index.source;
    let taxon_name = (view.taxon)().map(|taxon| index.taxa[taxon].name.clone());
    let class_name = view
        .selected_class()
        .map(|class| index.classes[class].name.clone());
    let chemistry_label = view
        .chemistry
        .read()
        .as_ref()
        .map(|chemistry| match chemistry {
            Chemistry::Origin(origin) => {
                format!("Building blocks {}", index.origins[*origin].label)
            }
            Chemistry::Region(region) => format!("Region of {} structures", region.len()),
        });
    let panel = |lens: Lens| {
        if lenses.lead() == lens {
            "lens lead"
        } else {
            "lens"
        }
    };
    rsx! {
        section { class: "card selection-bar",
            div { class: "table-header",
                h2 { "Chemical tree of life" }
                span { class: "hint", "{listed.read().len()} of {index.structure_count} structures selected" }
            }
            Search {}
            div { class: "controls",
                span { class: "hint", "Lead with" }
                for lens in lenses.offered() {
                    button {
                        key: "{lens.name()}",
                        aria_pressed: lens == lenses.lead(),
                        onclick: move |_| lead.send(Event::Switch(lens)),
                        {lens.name()}
                    }
                }
                if let Some(name) = taxon_name {
                    button { class: "chip", onclick: move |_| view.clear_taxon(), "Taxon {name} ✕" }
                }
                if let Some(name) = class_name {
                    button { class: "chip", onclick: move |_| view.clear_class(), "Class {name} ✕" }
                }
                if let Some(label) = chemistry_label {
                    button { class: "chip", onclick: move |_| view.clear_chemistry(), "{label} ✕" }
                }
            }
            if let Some(item) = missing().filter(|_| (view.taxon)().is_none()) {
                p { class: "notice", "The organism {item} is not in the atlas." }
            }
            Legend {}
        }
        div { class: "lenses",
            div { class: panel(Lens::Class),
                if lenses.lead() == Lens::Class {
                    ClassOutline {}
                } else {
                    ClassSummary {}
                }
            }
            for tree in [Tree::Blocks, Tree::Taxonomy] {
                div { key: "{tree.lens().name()}", class: panel(tree.lens()),
                    if lenses.lead() == tree.lens() {
                        Dendrogram { tree }
                    } else {
                        GroupSummary { tree }
                    }
                }
            }
            if index.has_space {
                div { class: panel(Lens::Similarity),
                    SpaceView { compact: lenses.lead() != Lens::Similarity }
                }
            }
        }
        StructureList {}
        p { class: "hint",
            "{index.structure_count} structures found in {source.organisms} organisms, {source.pairs} structure-organism pairs from "
            a { href: "{source.link}", "{source.title}" }
            " ({source.licence})."
        }
    }
}

/// One box that finds a taxon by its name, a class by a name of its lineage or a node of building blocks by its label, selects it and lets its lens lead.
#[component]
fn Search() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let lead = use_context::<Lead>();
    let mut query = use_signal(String::new);
    let needle = query.read().trim().to_lowercase();
    let index = atlas.index();
    let (taxa, classes, origins) = if needle.len() < 3 {
        (Vec::new(), Vec::new(), Vec::new())
    } else {
        let taxa: Vec<usize> = index
            .taxa
            .iter()
            .enumerate()
            .filter(|(_, taxon)| taxon.name.to_lowercase().contains(&needle))
            .take(SEARCH_MATCHES)
            .map(|(position, _)| position)
            .collect();
        (
            taxa,
            classes_found(&atlas, &needle, SEARCH_MATCHES),
            Tree::origins_found(index, &needle, SEARCH_MATCHES),
        )
    };
    let found = [(Tree::Taxonomy, taxa), (Tree::Blocks, origins)];
    rsx! {
        input {
            r#type: "search",
            placeholder: "Find a taxon, a class or a building-block formula, such as Gentiana, lignans or secologanin",
            value: "{query}",
            oninput: move |event| query.set(event.value()),
        }
        if !classes.is_empty() {
            div { class: "matches",
                for class in classes {
                    button {
                        key: "{class}",
                        class: "link",
                        onclick: move |_| {
                            view.select_class(class);
                            lead.send(Event::Switch(Lens::Class));
                            query.set(String::new());
                        },
                        {class_described(&atlas, class)}
                        " "
                        span { class: "rank", "class" }
                    }
                }
            }
        }
        for (tree , nodes) in found {
            if !nodes.is_empty() {
                div { key: "{tree.lens().name()}", class: "matches",
                    for node in nodes {
                        button {
                            key: "{node}",
                            class: "link",
                            onclick: {
                                let atlas = atlas.clone();
                                move |_| {
                                    view.select(tree, Some(node));
                                    lead.send(Event::Found(tree, tree.place(&atlas, node, None)));
                                    query.set(String::new());
                                }
                            },
                            {
                                tree.described(&atlas, node)
                            }
                            " "
                            span { class: "rank", {tree.kind(index, node).to_owned()} }
                        }
                    }
                }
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
                                Record {
                                    class: rsx! {
                                        span { class: "gallery-class", title: "{detail.class}",
                                            {detail.class.rsplit(" > ").next().unwrap_or_default().to_owned()}
                                        }
                                    },
                                    blocks: rsx! {
                                        span { title: "{detail.formula}", {detail.formula.clone()} }
                                    },
                                    pathways: rsx! {
                                        div { title: "{detail.pathways}",
                                            ShareBar { segments: segments(&detail.pathways), remainder: 0 }
                                        }
                                    },
                                }
                            }
                        }
                    }
                },
            }
        }
    }
}
