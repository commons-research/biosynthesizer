//! The page that attributes pasted or uploaded structures.

use std::rc::Rc;

use biosynthesizer::{Attributor, PathwayShare};
use dioxus::prelude::*;
use gloo_timers::future::TimeoutFuture;

use crate::{
    bar::{Legend, Segment, ShareBar},
    batch::{Row, attribute_entry, parse_entries, results_table},
    compound::{Compound, Detail},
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

/// Turns pathway shares into bar segments and the number of carbons no pathway covers.
fn bar_parts(shares: &[PathwayShare], carbon_count: usize) -> (Vec<Segment>, usize) {
    let segments = shares
        .iter()
        .map(|share| Segment {
            pathway: share.pathway.name().to_owned(),
            weight: share.carbons,
        })
        .collect();
    let assigned: usize = shares.iter().map(|share| share.carbons).sum();
    (segments, carbon_count.saturating_sub(assigned))
}

/// A bar of the carbons each pathway supplies, with the unassigned carbons last.
#[component]
pub(crate) fn PathwayBar(shares: Vec<PathwayShare>, carbon_count: usize) -> Element {
    let (segments, remainder) = bar_parts(&shares, carbon_count);
    rsx! {
        ShareBar { segments, remainder }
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
    let selected_compound = selected().and_then(|index| {
        rows.read().get(index).map(|row| Compound {
            smiles: row.entry.smiles.clone(),
            name: row.entry.name.clone(),
            wikidata: String::new(),
        })
    });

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
                            th { "Class" }
                            th { "Building blocks" }
                            th { "Pathways" }
                            th { "Carbons per pathway" }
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
                                        td { title: "{summary.class}",
                                            {summary.class.rsplit(" > ").next().unwrap_or_default().to_owned()}
                                        }
                                        td { "{summary.formula}" }
                                        td {
                                            PathwayBar { shares: summary.shares, carbon_count: summary.carbon_count }
                                        }
                                        td { "{summary.pathways}" }
                                    },
                                    Err(error) => rsx! {
                                        td { class: "notice", colspan: "4", {error} }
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
        if let Some(compound) = selected_compound {
            Detail { compound, standalone: false }
        }
    }
}
