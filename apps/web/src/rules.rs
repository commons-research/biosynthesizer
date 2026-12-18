//! The page that shows the building blocks and the rule table.

use std::rc::Rc;

use biosynthesizer::{Attributor, BuildingBlock, Rule, Source, Unit, rules};
use dioxus::prelude::*;

use crate::{
    Navigation,
    address::scroll_to,
    bar::pathway_class,
    proposal::proposal_address,
    reference::{CitationText, ReferenceLinks},
    structure::{BlockDrawing, RuleDrawing},
};

pub(crate) const CASES: &str = include_str!("../../../tests/cases.tsv");
const SHOWN_CASES: usize = 6;
const LIST: &str = "rule-list";
const DETAIL: &str = "rule-detail";
const SELECTED: &str = "rule-selected";

/// Elements to bring into view when a rule is selected, the row of the rule and then its card.
pub(crate) const REVEALED: [&str; 2] = [SELECTED, DETAIL];

/// A structure of the reference table, the work its carbon counts come from and the rules that locate a unit on it.
struct Case {
    name: &'static str,
    smiles: &'static str,
    reference: &'static str,
    rules: Vec<&'static str>,
}

/// Attributes each structure of the reference table once, keeping the first spelling of a name.
fn cases(attributor: &Attributor) -> Vec<Case> {
    let mut cases: Vec<Case> = Vec::new();
    for line in CASES.lines().skip(1) {
        let mut fields = line.split('\t');
        let (Some(name), Some(smiles), Some(reference)) =
            (fields.next(), fields.next(), fields.nth(1))
        else {
            continue;
        };
        if cases.iter().any(|case| case.name == name) {
            continue;
        }
        let Ok(attribution) = attributor.attribute(smiles) else {
            continue;
        };
        let mut rules: Vec<&'static str> = attribution.units().iter().map(Unit::rule).collect();
        rules.sort_unstable();
        rules.dedup();
        cases.push(Case {
            name,
            smiles,
            reference,
            rules,
        });
    }
    cases
}

/// Whether `rule` gives `block`, when one is asked for, and holds `words` in its name, its description or a block name.
fn matches(rule: &Rule, block: Option<BuildingBlock>, words: &str) -> bool {
    let blocks = rule.blocks();
    block.is_none_or(|block| blocks.contains(&block))
        && (rule.name().contains(words)
            || rule.description().to_lowercase().contains(words)
            || blocks
                .iter()
                .any(|block| block.name().to_lowercase().contains(words)))
}

/// A building block with the colour of its pathway.
fn block_tag(block: BuildingBlock) -> Element {
    rsx! {
        span { class: "tag",
            span { class: "swatch {pathway_class(block.pathway().name())}" }
            "{block}"
        }
    }
}

#[component]
pub(crate) fn Catalogue() -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let navigation = use_context::<Navigation>();
    let cases = use_hook(|| Rc::new(cases(&attributor)));
    let mut words = use_signal(String::new);
    let mut block_filter = use_signal(|| None::<BuildingBlock>);
    use_effect(move || {
        if navigation.rule().is_some() {
            for id in REVEALED {
                scroll_to(id);
            }
        }
    });

    let lowered = words.read().trim().to_lowercase();
    let listed: Vec<(usize, &'static Rule)> = rules()
        .iter()
        .enumerate()
        .filter(|(_, rule)| matches(rule, block_filter(), &lowered))
        .collect();
    let selected = navigation.rule().and_then(|name| {
        rules()
            .iter()
            .enumerate()
            .find(|(_, rule)| rule.name() == name)
    });

    rsx! {
        section { class: "card",
            h2 { "Building blocks" }
            p { class: "hint",
                "Every carbon of a structure is assigned to one of these {BuildingBlock::ALL.len()} units. "
                "Eight are the building blocks of "
                a {
                    href: Source::Dewick2009.url(Some(2)),
                    target: "_blank",
                    rel: "noopener",
                    "figure 2.2 of Dewick (2009)"
                }
                ", C6C2 and C6C1 are its shortened phenylpropyl units, "
                "and the others are units that chapters 5 to 8 of the book name. "
                "A unit found in a structure may be shorter, longer or rearranged."
            }
            div { class: "gallery",
                for block in BuildingBlock::ALL {
                    article { key: "{block}", class: "gallery-card block-card",
                        BlockDrawing { block }
                        span { class: "gallery-name", "{block}" }
                        span { class: "tag",
                            span { class: "swatch {pathway_class(block.pathway().name())}" }
                            "{block.pathway()}"
                        }
                        p { {block.description()} }
                        button {
                            class: "link",
                            onclick: move |_| {
                                block_filter.set(Some(block));
                                scroll_to(LIST);
                            },
                            {
                                match rules().iter().filter(|rule| rule.blocks().contains(&block)).count() {
                                    1 => "1 rule".to_owned(),
                                    count => format!("{count} rules"),
                                }
                            }
                        }
                        a {
                            href: proposal_address(
                                &format!("Rule proposal: {block}"),
                                &[("subject", block.name())],
                            ),
                            target: "_blank",
                            rel: "noopener",
                            "Propose a change"
                        }
                    }
                }
            }
        }
        div { class: "catalogue",
            section { id: LIST, class: "card",
                h2 { "Rules" }
                p { class: "hint",
                    "The {rules().len()} rules run in this order. An earlier rule takes its atoms first, so a later rule only sees what is left."
                }
                input {
                    r#type: "search",
                    placeholder: "Filter by rule, block or word",
                    value: "{words}",
                    oninput: move |event| words.set(event.value()),
                }
                if let Some(block) = block_filter() {
                    button { class: "chip", onclick: move |_| block_filter.set(None),
                        "Rules that give {block} ✕"
                    }
                }
                div { class: "rule-rows",
                    table { class: "results rule-table",
                        thead {
                            tr {
                                th { "#" }
                                th { "Rule and what it recognises" }
                                th { "Gives" }
                            }
                        }
                        tbody {
                            for (position , rule) in listed {
                                tr {
                                    key: "{rule.name()}",
                                    id: if navigation.rule() == Some(rule.name()) { SELECTED },
                                    class: if navigation.rule() == Some(rule.name()) { "selected" },
                                    onclick: move |_| navigation.open_rule(rule.name()),
                                    td { "{position + 1}" }
                                    td {
                                        span { class: "rule-name", {rule.name()} }
                                        span { class: "hint", {rule.description()} }
                                    }
                                    td {
                                        for block in rule.blocks() {
                                            {block_tag(block)}
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            match selected {
                Some((position, rule)) => rule_card(position, rule, &cases),
                None => rsx! {
                    section { class: "card",
                        h2 { "Rule" }
                        p { class: "hint", "Select a rule to see what it takes and where it applies." }
                    }
                },
            }
        }
    }
}

/// Everything the table says about one rule, drawn on its example and on the reference structures.
fn rule_card(position: usize, rule: &'static Rule, cases: &[Case]) -> Element {
    let located: Vec<&Case> = cases
        .iter()
        .filter(|case| case.rules.contains(&rule.name()))
        .collect();
    let further: Vec<&str> = located
        .iter()
        .skip(SHOWN_CASES)
        .map(|case| case.name)
        .collect();
    rsx! {
        section { id: DETAIL, class: "card rule-card",
            h2 { {rule.name()} }
            p { class: "hint", "Rule {position + 1} of {rules().len()}" }
            p { {rule.description()} }
            p {
                "Gives "
                for block in rule.blocks() {
                    {block_tag(block)}
                }
            }
            RuleDrawing { smiles: rule.example(), rule: rule.name(), thumbnail: false }
            p { class: "hint",
                "The atoms this rule takes on its example are shaded in the colour of their pathway. Atoms taken by other rules are grey."
            }
            p { class: "smiles", {rule.example()} }
            h3 { "How it decides" }
            p { {rule.mechanism()} }
            if let Some(smarts) = rule.smarts() {
                h3 { "Pattern" }
                code { class: "smarts", {smarts} }
                p { class: "hint",
                    "A SMARTS pattern. Atoms that carry the same number after a colon form one unit."
                }
            }
            h3 { "Source" }
            p {
                ReferenceLinks { reference: rule.reference() }
            }
            p {
                a {
                    class: "button",
                    href: proposal_address(
                        &format!("Rule proposal: {}", rule.name()),
                        &[("subject", rule.name())],
                    ),
                    target: "_blank",
                    rel: "noopener",
                    "Propose a change"
                }
            }
            h3 { "Reference structures" }
            if located.is_empty() {
                p { class: "hint",
                    "This rule locates no unit on the {cases.len()} reference structures of the test table."
                }
            } else {
                p { class: "hint",
                    "This rule locates a unit on {located.len()} of the {cases.len()} reference structures of the test table."
                }
                div { class: "gallery",
                    for case in located.iter().take(SHOWN_CASES) {
                        article { key: "{case.name}", class: "gallery-card",
                            RuleDrawing { smiles: case.smiles, rule: rule.name(), thumbnail: true }
                            span { class: "gallery-name", {case.name} }
                            span { class: "hint",
                                CitationText { text: case.reference }
                            }
                        }
                    }
                }
                if !further.is_empty() {
                    p { class: "hint", "Also on {further.join(\", \")}." }
                }
            }
        }
    }
}
