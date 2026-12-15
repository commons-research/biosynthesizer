//! The page that attributes pasted or uploaded structures.

use std::rc::Rc;

use biosynthesizer::{Attributor, Pathway, PathwayShare};
use dioxus::prelude::*;
use gloo_timers::future::TimeoutFuture;

use crate::{
    batch::{Row, attribute_entry, parse_entries, results_table},
    download::save_table,
};

const CHUNK_ROWS: usize = 100;
const PAGE_ROWS: usize = 100;

const EXAMPLES: [(&str, &str); 4] = [
    ("naringenin", "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12"),
    ("strychnine", "O=C1CC2OCC=C3CN4CCC56C4CC3C2C5N1c1ccccc16"),
    (
        "tetrahydrocannabinol",
        "CCCCCc1cc(O)c2c(c1)OC(C)(C)C1CCC(C)=CC21",
    ),
    ("hyoscyamine", "CN1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1"),
];

const LEGEND: [Pathway; 7] = [
    Pathway::Acetate,
    Pathway::Shikimate,
    Pathway::Terpenoid,
    Pathway::AminoAcid,
    Pathway::Carbohydrate,
    Pathway::Nucleotide,
    Pathway::OneCarbon,
];

pub(crate) const fn pathway_class(pathway: Pathway) -> &'static str {
    match pathway {
        Pathway::Acetate => "acetate",
        Pathway::Shikimate => "shikimate",
        Pathway::Terpenoid => "terpenoid",
        Pathway::AminoAcid => "amino-acid",
        Pathway::Carbohydrate => "carbohydrate",
        Pathway::Nucleotide => "nucleotide",
        Pathway::OneCarbon => "one-carbon",
    }
}

#[component]
pub(crate) fn Classifier() -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let mut text = use_signal(String::new);
    let mut rows = use_signal(Vec::<Row>::new);
    let mut progress = use_signal(|| None::<(usize, usize)>);
    let mut selected = use_signal(|| None::<usize>);
    let mut page = use_signal(|| 0_usize);
    let mut notice = use_signal(String::new);

    let run = move |_| {
        let entries = parse_entries(&text.read());
        let total = entries.len();
        if total == 0 {
            notice.set("Paste at least one SMILES string.".to_owned());
            return;
        }
        notice.set(String::new());
        selected.set((total == 1).then_some(0));
        page.set(0);
        progress.set(Some((0, total)));
        let attributor = attributor.clone();
        spawn(async move {
            let mut entries = entries.into_iter();
            let mut done = Vec::with_capacity(total);
            loop {
                let before = done.len();
                done.extend(
                    entries
                        .by_ref()
                        .take(CHUNK_ROWS)
                        .map(|entry| attribute_entry(&attributor, entry)),
                );
                if done.len() == before {
                    break;
                }
                progress.set(Some((done.len(), total)));
                TimeoutFuture::new(0).await;
            }
            rows.set(done);
            progress.set(None);
        });
    };

    let upload = move |event: FormEvent| async move {
        let Some(file) = event.files().into_iter().next() else {
            return;
        };
        match file.read_string().await {
            Ok(content) => {
                notice.set(format!("Loaded {}.", file.name()));
                text.set(content);
            }
            Err(error) => notice.set(format!("Could not read {}, {error}", file.name())),
        }
    };

    let download = move |_| {
        if let Err(error) = save_table("biosynthesizer.tsv", &results_table(&rows.read())) {
            notice.set(error.to_string());
        }
    };

    let row_count = rows.read().len();
    let failures = rows
        .read()
        .iter()
        .filter(|row| row.outcome.is_err())
        .count();
    let page_count = row_count.div_ceil(PAGE_ROWS);
    let first_row = page() * PAGE_ROWS;
    let visible: Vec<(usize, Row)> = rows
        .read()
        .iter()
        .enumerate()
        .skip(first_row)
        .take(PAGE_ROWS)
        .map(|(index, row)| (index, row.clone()))
        .collect();
    let selected_smiles =
        selected().and_then(|index| rows.read().get(index).map(|row| row.entry.smiles.clone()));

    rsx! {
        section { class: "card",
            h2 { "Structures" }
            p { class: "hint",
                "One SMILES string per line, optionally followed by a name. A table with a column named smiles works too."
            }
            textarea {
                rows: "7",
                spellcheck: "false",
                placeholder: "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12 naringenin",
                value: "{text}",
                oninput: move |event| text.set(event.value()),
            }
            div { class: "controls",
                button { class: "primary", disabled: progress().is_some(), onclick: run, "Attribute" }
                label { class: "file",
                    "Load a file"
                    input { r#type: "file", accept: ".smi,.txt,.tsv,.csv", onchange: upload }
                }
                span { class: "examples",
                    "Examples"
                    for (name , smiles) in EXAMPLES {
                        button { class: "link", onclick: move |_| text.set(format!("{smiles} {name}")), {name} }
                    }
                }
            }
            if let Some((done, total)) = progress() {
                p { class: "hint", "Attributed {done} of {total} structures." }
            }
            if !notice.read().is_empty() {
                p { class: "notice", "{notice}" }
            }
        }
        if row_count > 1 {
            section { class: "card",
                div { class: "table-header",
                    h2 { "{row_count} structures" }
                    if failures > 0 {
                        span { class: "notice", "{failures} could not be read" }
                    }
                    button { onclick: download, "Download as TSV" }
                }
                Legend {}
                table { class: "results",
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
                        for (index , row) in visible {
                            tr {
                                key: "{index}",
                                class: if selected() == Some(index) { "selected" },
                                onclick: move |_| selected.set(Some(index)),
                                td { "{row.entry.name}" }
                                td { class: "smiles", "{row.entry.smiles}" }
                                match row.outcome {
                                    Ok(summary) => rsx! {
                                        td {
                                            PathwayBar { shares: summary.shares, carbon_count: summary.carbon_count }
                                        }
                                        td { "{summary.pathways}" }
                                        td { "{summary.blocks}" }
                                    },
                                    Err(error) => rsx! {
                                        td { class: "notice", colspan: "3", {error} }
                                    },
                                }
                            }
                        }
                    }
                }
                if page_count > 1 {
                    div { class: "controls",
                        button { disabled: page() == 0, onclick: move |_| page -= 1, "Previous" }
                        span { "Page {page() + 1} of {page_count}" }
                        button { disabled: page() + 1 >= page_count, onclick: move |_| page += 1, "Next" }
                    }
                }
            }
        }
        if let Some(smiles) = selected_smiles {
            Detail { smiles }
        }
    }
}

#[component]
fn Legend() -> Element {
    rsx! {
        ul { class: "legend",
            for pathway in LEGEND {
                li {
                    span { class: "swatch {pathway_class(pathway)}" }
                    "{pathway}"
                }
            }
            li {
                span { class: "swatch unassigned" }
                "unassigned"
            }
        }
    }
}

/// A bar whose segments are the carbons each pathway supplies, with the unassigned carbons last.
#[component]
pub(crate) fn PathwayBar(shares: Vec<PathwayShare>, carbon_count: usize) -> Element {
    rsx! {
        div { class: "bar",
            for share in shares {
                span {
                    class: "segment {pathway_class(share.pathway)}",
                    style: "flex-grow: {share.carbons}",
                    title: "{share.pathway} {share.carbons} of {carbon_count} carbons",
                }
            }
        }
    }
}

/// Pathways and units of one structure.
#[component]
fn Detail(smiles: String) -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let attribution = match attributor.attribute(&smiles) {
        Ok(attribution) => attribution,
        Err(error) => {
            return rsx! {
                section { class: "card",
                    h2 { "Structure" }
                    p { class: "smiles", {smiles} }
                    p { class: "notice", "{error}" }
                }
            };
        }
    };
    let shares = attribution.pathways();
    let carbon_count = attribution.carbon_count();
    let unassigned = attribution.unassigned_carbons().len();
    rsx! {
        section { class: "card",
            h2 { "Structure" }
            p { class: "smiles", {smiles} }
            Legend {}
            PathwayBar { shares: shares.clone(), carbon_count }
            table { class: "results",
                thead {
                    tr {
                        th { "Pathway" }
                        th { "Carbons" }
                        th { "Share" }
                    }
                }
                tbody {
                    for share in shares {
                        tr {
                            td {
                                span { class: "swatch {pathway_class(share.pathway)}" }
                                "{share.pathway}"
                            }
                            td { "{share.carbons}" }
                            td { "{share.fraction * 100.0:.0} %" }
                        }
                    }
                    if unassigned > 0 {
                        tr {
                            td {
                                span { class: "swatch unassigned" }
                                "unassigned"
                            }
                            td { "{unassigned}" }
                            td { "" }
                        }
                    }
                }
            }
            h3 { "Units" }
            table { class: "results",
                thead {
                    tr {
                        th { "Block" }
                        th { "Pathway" }
                        th { "Carbons" }
                        th { "Rule" }
                        th { "Reference" }
                        th { "Atoms" }
                    }
                }
                tbody {
                    for unit in attribution.units() {
                        tr {
                            td { "{unit.block()}" }
                            td {
                                span { class: "swatch {pathway_class(unit.block().pathway())}" }
                                "{unit.block().pathway()}"
                            }
                            td { "{unit.carbons()}" }
                            td { "{unit.rule()}" }
                            td { "{unit.reference()}" }
                            td { class: "atoms",
                                {unit.atoms().iter().map(ToString::to_string).collect::<Vec<_>>().join(" ")}
                            }
                        }
                    }
                }
            }
            p { class: "hint", "Atoms are numbered from zero in the order the SMILES string writes them." }
        }
    }
}
