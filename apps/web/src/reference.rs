//! Links from a rule, a unit or a class to the works behind it.

use biosynthesizer::{Class, Reference, Source, rules};
use dioxus::prelude::*;

use crate::{classes, rules as rule_page};

/// Each citation of `reference` as a link that opens its work in a new tab.
#[component]
pub(crate) fn ReferenceLinks(reference: Reference) -> Element {
    rsx! {
        for (position , citation) in reference.citations().iter().enumerate() {
            if position > 0 {
                "; "
            }
            a {
                href: citation.url(),
                target: "_blank",
                rel: "noopener",
                title: "{citation.source().citation()}",
                "{citation}"
            }
        }
    }
}

/// Citations written as text, each linked when it names a known work.
#[component]
pub(crate) fn CitationText(text: &'static str) -> Element {
    rsx! {
        for (position , (citation , work)) in Source::each_cited_in(text).enumerate() {
            if position > 0 {
                "; "
            }
            if let Some((source, chapter)) = work {
                a {
                    href: source.url(chapter),
                    target: "_blank",
                    rel: "noopener",
                    title: "{source.citation()}",
                    {citation}
                }
            } else {
                {citation}
            }
        }
    }
}

/// Number of rules, of classes and of reference structures that cite `source`.
fn citing(source: Source) -> (usize, usize, usize) {
    let cites = |reference: Reference| {
        reference
            .citations()
            .iter()
            .any(|citation| citation.source() == source)
    };
    let rules = rules()
        .iter()
        .filter(|rule| cites(rule.reference()))
        .count();
    let classes = Class::ALL
        .iter()
        .filter(|class| cites(class.reference()))
        .count();
    let cases = [(rule_page::CASES, 3), (classes::CASES, 4)]
        .into_iter()
        .flat_map(|(table, column)| {
            table
                .lines()
                .skip(1)
                .filter_map(move |line| line.split('\t').nth(column))
        })
        .filter(|reference| {
            Source::each_cited_in(reference)
                .any(|(_, work)| work.map(|(work, _)| work) == Some(source))
        })
        .count();
    (rules, classes, cases)
}

fn counted(count: usize, singular: &str, plural: &str) -> String {
    match count {
        1 => format!("1 {singular}"),
        _ => format!("{count} {plural}"),
    }
}

/// Every work the rules, the classes and the reference structures cite, with a link and how often each is cited.
#[component]
pub(crate) fn Sources() -> Element {
    rsx! {
        section { class: "card",
            h2 { "Sources" }
            p { class: "hint",
                "The rules, the classes and the reference structures rest on these works. Each link opens the work, and a citation of a chapter of Dewick opens that chapter."
            }
            ul { class: "sources",
                for & source in Source::ALL {
                    li { key: "{source}",
                        a {
                            href: source.url(None),
                            target: "_blank",
                            rel: "noopener",
                            {source.citation()}
                        }
                        {
                            let (rules, classes, cases) = citing(source);
                            rsx! {
                                span { class: "hint",
                                    " Cited by {counted(rules, \"rule\", \"rules\")}, {counted(classes, \"class\", \"classes\")} and {counted(cases, \"reference structure\", \"reference structures\")}."
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
