//! The page of one structure, addressed by a fragment such as `#smiles=CCO&name=ethanol`.

use core::fmt::Write as _;
use std::rc::Rc;

use biosynthesizer::Attributor;
use biosynthesizer_atlas::wikidata_item_number;
use dioxus::prelude::*;

use crate::{
    Navigation,
    address::{escape, page_address, unescape},
    atlas::Organisms,
    bar::{Legend, pathway_class},
    classify::PathwayBar,
    proposal::proposal_address,
    reference::ReferenceLinks,
    structure::StructureDrawing,
};

/// A structure with the name and Wikidata item it was listed under.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Compound {
    pub(crate) smiles: String,
    /// Common name, empty without one.
    pub(crate) name: String,
    /// Wikidata identifier such as `Q2512`, empty without one.
    pub(crate) wikidata: String,
}

impl Compound {
    /// Writes the address fragment of the page of this compound, without its `#`.
    pub(crate) fn fragment(&self) -> String {
        page_fragment(&self.smiles, &self.name, &self.wikidata)
    }

    /// Reads a fragment such as `smiles=CCO&name=ethanol`, or returns `None` when it names no SMILES string.
    ///
    /// Keys may come in any order, unknown keys are ignored, and a Wikidata identifier that does not name an item is dropped.
    pub(crate) fn from_fragment(fragment: &str) -> Option<Self> {
        let mut compound = Self {
            smiles: String::new(),
            name: String::new(),
            wikidata: String::new(),
        };
        for pair in fragment.split('&') {
            let Some((key, value)) = pair.split_once('=') else {
                continue;
            };
            let value = unescape(value);
            match key {
                "smiles" => compound.smiles = value,
                "name" => compound.name = value,
                "wikidata" if wikidata_item_number(&value).is_some() => compound.wikidata = value,
                _ => {}
            }
        }
        (!compound.smiles.is_empty()).then_some(compound)
    }

    /// The name, else the Wikidata identifier, else `Structure`.
    pub(crate) fn title(&self) -> &str {
        [self.name.as_str(), self.wikidata.as_str()]
            .into_iter()
            .find(|title| !title.is_empty())
            .unwrap_or("Structure")
    }
}

/// Writes the address fragment of the page of a structure, without its `#`, leaving out an empty `name` or `wikidata` identifier.
///
/// The parentheses of the SMILES string stay as written. They are balanced, so an issue or a Markdown link keeps them in the address.
pub(crate) fn page_fragment(smiles: &str, name: &str, wikidata: &str) -> String {
    let mut fragment = format!("smiles={}", escape(smiles));
    for (key, value) in [("name", name), ("wikidata", wikidata)] {
        if !value.is_empty() {
            let _ = write!(fragment, "&{key}={}", escape(value));
        }
    }
    fragment
}

/// The title, Wikidata link and SMILES string of a compound, with a link that opens its page unless the page is on show.
#[component]
fn Heading(compound: Compound, standalone: bool) -> Element {
    rsx! {
        div { class: "table-header",
            h2 { {compound.title()} }
            if !standalone {
                a {
                    class: "button",
                    href: "#{compound.fragment()}",
                    target: "_blank",
                    title: "Open the page of this structure, whose address can be shared",
                    "Open as a page"
                }
            }
        }
        if !compound.wikidata.is_empty() {
            p {
                a {
                    href: "https://www.wikidata.org/wiki/{compound.wikidata}",
                    target: "_blank",
                    rel: "noopener",
                    "Wikidata {compound.wikidata}"
                }
            }
        }
        p { class: "smiles", {compound.smiles.clone()} }
    }
}

/// Pathways and units of one structure, as a card of the attribution tab or, when `standalone`, as the page of the structure.
#[component]
pub(crate) fn Detail(compound: Compound, standalone: bool) -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let navigation = use_context::<Navigation>();
    let attribution = match attributor.attribute(&compound.smiles) {
        Ok(attribution) => attribution,
        Err(error) => {
            return rsx! {
                section { class: "card",
                    Heading { compound, standalone }
                    p { class: "notice", "{error}" }
                }
            };
        }
    };
    let shares = attribution.pathways();
    let carbon_count = attribution.carbon_count();
    let unassigned = attribution.unassigned_carbons().len();
    let listed: Vec<&str> = [
        compound.smiles.as_str(),
        compound.name.as_str(),
        compound.wikidata.as_str(),
    ]
    .into_iter()
    .filter(|field| !field.is_empty())
    .collect();
    let mut reported = format!(
        "class: {}\npathways: {}\nunits: {}",
        attribution.class_summary(),
        attribution.pathway_summary(),
        attribution.block_summary()
    );
    if let Some(page) = page_address(&compound.fragment()) {
        let _ = write!(reported, "\npage: {page}");
    }
    let report = proposal_address(
        "Rule proposal: ",
        &[("structure", &listed.join(" ")), ("reported", &reported)],
    );
    rsx! {
        section { class: "card",
            Heading { compound: compound.clone(), standalone }
            StructureDrawing { smiles: compound.smiles }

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
                                span { class: "swatch {pathway_class(share.pathway.name())}" }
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
                                span { class: "swatch {pathway_class(unit.block().pathway().name())}" }
                                "{unit.block().pathway()}"
                            }
                            td { "{unit.carbons()}" }
                            td {
                                button {
                                    class: "link",
                                    title: "Show this rule",
                                    onclick: {
                                        let rule = unit.rule();
                                        move |_| navigation.open_rule(rule)
                                    },
                                    {unit.rule()}
                                }
                            }
                            td {
                                ReferenceLinks { reference: unit.reference() }
                            }
                            td { class: "atoms",
                                {unit.atoms().iter().map(ToString::to_string).collect::<Vec<_>>().join(" ")}
                            }
                        }
                    }
                }
            }
            p { class: "hint", "Atoms are numbered from zero in the order the SMILES string writes them." }
            p {
                "Is a unit wrong? "
                a { href: report, target: "_blank", rel: "noopener", "Report this attribution" }
                ", or select the rule of a unit to see what it takes."
            }
            if !compound.wikidata.is_empty() {
                Organisms { wikidata: compound.wikidata }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn compound(smiles: &str, name: &str, wikidata: &str) -> Compound {
        Compound {
            smiles: smiles.to_owned(),
            name: name.to_owned(),
            wikidata: wikidata.to_owned(),
        }
    }

    #[test]
    fn a_fragment_escapes_what_an_address_or_markdown_would_misread_and_keeps_parentheses() {
        assert_eq!(
            compound(
                "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12",
                "naringenin",
                "Q411346"
            )
            .fragment(),
            "smiles=O%3DC1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c12&name=naringenin&wikidata=Q411346"
        );
    }

    #[test]
    fn a_fragment_leaves_out_an_empty_name_and_wikidata_identifier() {
        assert_eq!(compound("CCO", "", "").fragment(), "smiles=CCO");
    }

    #[test]
    fn a_fragment_reads_back_as_the_compound_it_was_written_from() {
        let written = compound(
            "C[C@@H](N)C(=O)O.[Na+]#%&/\\ é",
            "α-alanine & sodium = salt",
            "Q218642",
        );
        assert_eq!(Compound::from_fragment(&written.fragment()), Some(written));
    }

    #[test]
    fn a_hand_written_fragment_reads_in_any_order_with_unknown_keys_ignored() {
        assert_eq!(
            Compound::from_fragment("name=acetic%20acid&tab=1&smiles=CC(=O)O"),
            Some(compound("CC(=O)O", "acetic acid", ""))
        );
    }

    #[test]
    fn a_wikidata_identifier_that_is_not_an_item_is_dropped() {
        for wikidata in ["P31", "Q", "Q12a", "javascript:alert(1)"] {
            assert_eq!(
                Compound::from_fragment(&format!("smiles=CCO&wikidata={wikidata}")),
                Some(compound("CCO", "", "")),
                "{wikidata}"
            );
        }
    }

    #[test]
    fn a_fragment_without_a_smiles_string_names_no_compound() {
        for fragment in [
            "",
            "rules",
            "rule=secologanin-unit",
            "smiles=",
            "name=ethanol",
        ] {
            assert_eq!(Compound::from_fragment(fragment), None, "{fragment}");
        }
    }
}
