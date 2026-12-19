//! The part of the rules page that shows the class table.

use std::rc::Rc;

use biosynthesizer::{Attributor, Class, ClassRule, class_rules};
use dioxus::prelude::*;

use crate::{
    Navigation,
    address::scroll_to,
    proposal::proposal_address,
    reference::{CitationText, ReferenceLinks},
    structure::StructureThumbnail,
};

pub(crate) const CASES: &str = include_str!("../../../tests/classes.tsv");
const SHOWN_CASES: usize = 6;
const DETAIL: &str = "class-detail";
const SELECTED: &str = "class-selected";

/// Elements to bring into view when a class is selected, its first row and then its card.
pub(crate) const REVEALED: [&str; 2] = [SELECTED, DETAIL];

/// A compound of the reference table, with the class of the section of Dewick that names it.
struct Case {
    name: &'static str,
    smiles: &'static str,
    class: Class,
    /// Whether the table records that the attribution files the compound under that class.
    agrees: bool,
    /// The page of Dewick that names the compound.
    reference: &'static str,
}

fn cases() -> Vec<Case> {
    CASES
        .lines()
        .skip(1)
        .filter_map(|line| {
            let mut fields = line.split('\t');
            let (name, smiles, class, status, reference) = (
                fields.next()?,
                fields.next()?,
                fields.next()?,
                fields.next()?,
                fields.next()?,
            );
            Some(Case {
                name,
                smiles,
                class: class.parse().ok()?,
                agrees: status == "ok",
                reference,
            })
        })
        .collect()
}

/// The classes above `class`, from the chapter down, as text.
fn ancestry(class: Class) -> String {
    let lineage = class.lineage();
    let above: Vec<&str> = lineage[..lineage.len() - 1]
        .iter()
        .map(|ancestor| ancestor.name())
        .collect();
    above.join(" > ")
}

/// Whether the row files under a class whose lineage holds `words`, or asks for something that does.
fn matches(row: &ClassRule, words: &str) -> bool {
    row.class()
        .lineage()
        .iter()
        .any(|class| class.name().contains(words))
        || row
            .requirements()
            .iter()
            .any(|requirement| requirement.text().to_lowercase().contains(words))
}

#[component]
pub(crate) fn Catalogue() -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let navigation = use_context::<Navigation>();
    let cases = use_hook(|| Rc::new(cases()));
    let mut words = use_signal(String::new);
    use_effect(move || {
        if navigation.class().is_some() {
            for id in REVEALED {
                scroll_to(id);
            }
        }
    });

    let lowered = words.read().trim().to_lowercase();
    let listed: Vec<(usize, &'static ClassRule)> = class_rules()
        .iter()
        .enumerate()
        .filter(|(_, row)| matches(row, &lowered))
        .collect();
    let selected = navigation.class();
    let first_selected = listed
        .iter()
        .find(|(_, row)| Some(row.class()) == selected)
        .map(|&(position, _)| position);

    rsx! {
        div { class: "catalogue",
            section { class: "card",
                h2 { "Classes" }
                p { class: "hint",
                    "A class says where Dewick files a compound. The {class_rules().len()} rows are tried in this order, "
                    "and the first row a structure meets in full names its class. "
                    "The skeleton is the largest set of carbons joined by carbon to carbon bonds once sugar units and one-carbon units on a heteroatom are set aside."
                }
                input {
                    r#type: "search",
                    placeholder: "Filter by class or word",
                    value: "{words}",
                    oninput: move |event| words.set(event.value()),
                }
                div { class: "rule-rows",
                    table { class: "results rule-table",
                        thead {
                            tr {
                                th { "#" }
                                th { "Class and what a structure must meet" }
                            }
                        }
                        tbody {
                            for (position , row) in listed {
                                tr {
                                    key: "{position}",
                                    id: if first_selected == Some(position) { SELECTED },
                                    class: if selected == Some(row.class()) { "selected" },
                                    onclick: move |_| navigation.open_class(row.class()),
                                    td { "{position + 1}" }
                                    td {
                                        span { class: "hint", {ancestry(row.class())} }
                                        span { class: "rule-name", {row.class().name()} }
                                        span { class: "hint",
                                            for requirement in row.requirements() {
                                                "{requirement.text()} "
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            match selected {
                Some(class) => class_card(class, &cases, &attributor, &navigation),
                None => rsx! {
                    section { class: "card",
                        h2 { "Class" }
                        p { class: "hint", "Select a row to see its class, what files a structure there and the compounds Dewick names in it." }
                    }
                },
            }
        }
    }
}

/// Everything the table says about one class, with the reference compounds Dewick names under it.
fn class_card(
    class: Class,
    cases: &[Case],
    attributor: &Attributor,
    navigation: &Navigation,
) -> Element {
    let navigation = *navigation;
    let lineage = class.lineage();
    let rows: Vec<(usize, &'static ClassRule)> = class_rules()
        .iter()
        .enumerate()
        .filter(|(_, row)| row.class() == class)
        .collect();
    let children: Vec<Class> = Class::ALL
        .iter()
        .copied()
        .filter(|child| child.parent() == Some(class))
        .collect();
    rsx! {
        section { id: DETAIL, class: "card rule-card",
            h2 { {class.name()} }
            ol { class: "lineage",
                for ancestor in lineage {
                    li {
                        button { class: "link", onclick: move |_| navigation.open_class(ancestor), {ancestor.name()} }
                    }
                }
            }
            p {
                ReferenceLinks { reference: class.reference() }
            }
            if rows.is_empty() {
                p { class: "hint", "No row files a structure under this class itself. It gathers the classes below it." }
            }
            for (position , row) in rows {
                h3 { "Row {position + 1} of {class_rules().len()}" }
                ul { class: "requirements",
                    for requirement in row.requirements() {
                        li {
                            {requirement.text().to_owned()}
                            if let Some(rule) = requirement.rule() {
                                button { class: "link", onclick: move |_| navigation.open_rule(rule), "Show the rule" }
                            }
                            if let Some(smarts) = requirement.smarts() {
                                code { class: "smarts", {smarts} }
                            }
                        }
                    }
                }
            }
            if !children.is_empty() {
                h3 { "Classes below it" }
                p {
                    for child in children {
                        button { class: "link", onclick: move |_| navigation.open_class(child), {child.name()} }
                    }
                }
            }
            p {
                a {
                    class: "button",
                    href: proposal_address(
                        &format!("Rule proposal: {class}"),
                        &[("subject", class.name())],
                    ),
                    target: "_blank",
                    rel: "noopener",
                    "Propose a change"
                }
            }
            {reference_compounds(class, cases, attributor)}
        }
    }
}

/// The compounds Dewick names under `class`, those the attribution files there drawn first and the others listed with the class they get.
fn reference_compounds(class: Class, cases: &[Case], attributor: &Attributor) -> Element {
    let named: Vec<&Case> = cases.iter().filter(|case| case.class == class).collect();
    let filed: Vec<&Case> = named.iter().copied().filter(|case| case.agrees).collect();
    let further: Vec<&str> = filed
        .iter()
        .skip(SHOWN_CASES)
        .map(|case| case.name)
        .collect();
    let elsewhere: Vec<(&str, String)> = named
        .iter()
        .filter(|case| !case.agrees)
        .map(|case| {
            let found = attributor
                .attribute(case.smiles)
                .map(|attribution| attribution.class_summary())
                .unwrap_or_default();
            (case.name, found)
        })
        .collect();
    rsx! {
        h3 { "Reference compounds" }
        if named.is_empty() {
            p { class: "hint", "The reference table holds no compound that Dewick names under this class." }
        } else {
            p { class: "hint",
                "Dewick names {named.len()} compounds of the reference table under this class, and {filed.len()} of them are filed here."
            }
            div { class: "gallery",
                for case in filed.iter().take(SHOWN_CASES) {
                    article { key: "{case.name}", class: "gallery-card",
                        StructureThumbnail { smiles: case.smiles.to_owned() }
                        span { class: "gallery-name", {case.name} }
                        span { class: "hint",
                            CitationText { text: case.reference }
                        }
                    }
                }
            }
            if !further.is_empty() {
                p { class: "hint", "Also {further.join(\", \")}." }
            }
            if !elsewhere.is_empty() {
                h3 { "Filed elsewhere" }
                ul { class: "requirements",
                    for (name , found) in elsewhere {
                        li {
                            "{name} "
                            span { class: "hint",
                                if found.is_empty() { "has no class" } else { "is filed under {found}" }
                            }
                        }
                    }
                }
            }
        }
    }
}
