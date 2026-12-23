//! Browser front end of the `biosynthesizer` library.

mod address;
mod atlas;
mod bar;
mod batch;
mod classes;
mod classify;
mod compound;
mod dendrogram;
mod download;
mod hierarchy;
mod lens;
mod listener;
mod outline;
mod proposal;
mod radial;
mod reference;
mod rules;
mod space;
mod structure;
mod summary;

use std::rc::Rc;

use biosynthesizer::{Attributor, Class, Rule};
use dioxus::prelude::*;

use crate::compound::Compound;

const STYLESHEET: Asset = asset!("/assets/main.css");

fn main() {
    dioxus::launch(App);
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    Classify,
    Atlas,
    Rules,
    Compound,
}

/// What an address fragment asks the page to show.
#[derive(Debug, PartialEq, Eq)]
enum Destination {
    Classify,
    /// The Rules tab, with the rule or the class of these names detailed.
    Rules {
        rule: Option<&'static str>,
        class: Option<Class>,
    },
    Compound(Compound),
    /// The LOTUS atlas, narrowed to the organism of this Wikidata item.
    Atlas {
        organism: String,
    },
}

impl Destination {
    /// Reads an escaped fragment such as `smiles=CCO&name=ethanol`, `rule=secologanin-unit`, `class=terpenoid%20indole%20alkaloids`, `taxon=Q156037` or `rules`.
    ///
    /// A rule or a class name the catalogue does not hold, like any other fragment, leads to the Classify tab.
    fn from_fragment(fragment: &str) -> Self {
        if let Some(compound) = Compound::from_fragment(fragment) {
            return Self::Compound(compound);
        }
        if fragment == "rules" {
            return Self::Rules {
                rule: None,
                class: None,
            };
        }
        if let Some(name) = fragment.strip_prefix("rule=") {
            let name = address::unescape(name);
            if let Some(rule) = biosynthesizer::rules()
                .iter()
                .map(Rule::name)
                .find(|known| *known == name)
            {
                return Self::Rules {
                    rule: Some(rule),
                    class: None,
                };
            }
        }
        if let Some(name) = fragment.strip_prefix("class=")
            && let Ok(class) = address::unescape(name).parse()
        {
            return Self::Rules {
                rule: None,
                class: Some(class),
            };
        }
        if let Some(item) = fragment.strip_prefix("taxon=")
            && biosynthesizer_atlas::wikidata_item_number(item).is_some()
        {
            return Self::Atlas {
                organism: item.to_owned(),
            };
        }
        Self::Classify
    }
}

/// The tab on show, the rule and the class the Rules tab details, the organism an address asked the atlas for and the structure of the page an address opened, shared so that a result can open them.
#[derive(Clone, Copy)]
pub(crate) struct Navigation {
    tab: Signal<Tab>,
    rule: Signal<Option<&'static str>>,
    class: Signal<Option<Class>>,
    /// Address fragment of the Rules tab, which names what was opened last.
    rules_fragment: Signal<String>,
    rules_opened: Signal<bool>,
    /// Address fragment of the atlas tab, which names the organism selected there.
    atlas_fragment: Signal<String>,
    atlas_opened: Signal<bool>,
    /// Wikidata item of the organism an address asked the atlas for last.
    organism: Signal<Option<String>>,
    compound: Signal<Option<Compound>>,
}

impl Navigation {
    /// Shows what the page address names, as in `#rule=secologanin-unit`, `#class=lignans`, `#rules`, `#taxon=Q156037` or `#smiles=CCO`.
    fn from_address() -> Self {
        let navigation = Self {
            tab: Signal::new(Tab::Classify),
            rule: Signal::new(None),
            class: Signal::new(None),
            rules_fragment: Signal::new("rules".to_owned()),
            rules_opened: Signal::new(false),
            atlas_fragment: Signal::new(String::new()),
            atlas_opened: Signal::new(false),
            organism: Signal::new(None),
            compound: Signal::new(None),
        };
        navigation.follow_address();
        navigation
    }

    /// Shows what the page address names, after the reader changed it.
    fn follow_address(mut self) {
        let fragment = address::fragment();
        match Destination::from_fragment(&fragment) {
            Destination::Classify => self.tab.set(Tab::Classify),
            Destination::Rules { rule, class } => {
                self.rule.set(rule);
                self.class.set(class);
                self.rules_fragment.set(fragment);
                self.rules_opened.set(true);
                self.tab.set(Tab::Rules);
            }
            Destination::Compound(compound) => {
                self.compound.set(Some(compound));
                self.tab.set(Tab::Compound);
            }
            Destination::Atlas { organism } => {
                self.organism.set(Some(organism));
                self.atlas_fragment.set(fragment);
                self.atlas_opened.set(true);
                self.tab.set(Tab::Atlas);
                address::scroll_to_top();
            }
        }
    }

    /// Wikidata item of the organism an address asked the atlas for last.
    pub(crate) fn organism(self) -> Option<String> {
        (self.organism)()
    }

    /// Records the address fragment that names the selection of the atlas tab, and writes it to the page address while that tab shows.
    pub(crate) fn set_atlas_fragment(mut self, fragment: String) {
        if *self.atlas_fragment.peek() == fragment {
            return;
        }
        if *self.tab.peek() == Tab::Atlas {
            address::set_fragment(&fragment);
        }
        self.atlas_fragment.set(fragment);
    }

    /// Name of the rule the Rules tab details.
    pub(crate) fn rule(self) -> Option<&'static str> {
        (self.rule)()
    }

    /// Class the Rules tab details.
    pub(crate) fn class(self) -> Option<Class> {
        (self.class)()
    }

    /// Shows the Rules tab with the rule of this name detailed.
    pub(crate) fn open_rule(mut self, name: &'static str) {
        self.rule.set(Some(name));
        self.rules_fragment.set(format!("rule={name}"));
        self.show(Tab::Rules);
    }

    /// Shows the Rules tab with this class detailed.
    pub(crate) fn open_class(mut self, class: Class) {
        self.class.set(Some(class));
        self.rules_fragment
            .set(format!("class={}", address::escape(class.name())));
        self.show(Tab::Rules);
    }

    /// Shows `tab` and writes it to the page address.
    fn show(mut self, tab: Tab) {
        self.tab.set(tab);
        match tab {
            Tab::Rules => {
                address::set_fragment(&self.rules_fragment.peek());
                self.rules_opened.set(true);
            }
            Tab::Compound => {
                if let Some(compound) = &*self.compound.peek() {
                    address::set_fragment(&compound.fragment());
                }
            }
            Tab::Atlas => {
                address::set_fragment(&self.atlas_fragment.peek());
                self.atlas_opened.set(true);
            }
            Tab::Classify => address::set_fragment(""),
        }
    }
}

#[component]
fn App() -> Element {
    use_context_provider(|| Rc::new(Attributor::new()));
    atlas::use_atlas_loader();
    let navigation = use_context_provider(Navigation::from_address);
    use_hook(|| {
        Rc::new(address::fragment_listener(move || {
            navigation.follow_address();
        }))
    });
    let tab = navigation.tab;
    let compound = navigation.compound.read().clone();
    let title = match (&compound, tab()) {
        (Some(compound), Tab::Compound) => format!("{} · biosynthesizer", compound.title()),
        _ => "biosynthesizer".to_owned(),
    };
    rsx! {
        document::Title { {title} }
        // A rule named in the address is laid out before the stylesheet arrives, so it is brought into view again after.
        document::Stylesheet {
            href: STYLESHEET,
            onload: address::scroll_script(&[rules::REVEALED, classes::REVEALED].concat()),
        }
        header { class: "site-header",
            h1 { "biosynthesizer" }
            p {
                "Attributes each carbon atom of a natural product to a biosynthetic building block, sums the carbons each pathway supplies and names the class of the compound. "
                "Each unit, rule and class links to the chapter of Dewick's "
                em { "Medicinal Natural Products" }
                " or to the paper it rests on."
            }
        }
        main {
            nav { class: "tabs",
                button {
                    class: if tab() == Tab::Classify { "active" },
                    onclick: move |_| navigation.show(Tab::Classify),
                    "Attribute structures"
                }
                button {
                    class: if tab() == Tab::Atlas { "active" },
                    onclick: move |_| navigation.show(Tab::Atlas),
                    "LOTUS atlas"
                }
                button {
                    class: if tab() == Tab::Rules { "active" },
                    onclick: move |_| navigation.show(Tab::Rules),
                    "Building blocks and rules"
                }
                if let Some(compound) = &compound {
                    button {
                        class: if tab() == Tab::Compound { "active" },
                        onclick: move |_| navigation.show(Tab::Compound),
                        {compound.title()}
                    }
                }
            }
            if let Some(compound) = compound {
                div { hidden: tab() != Tab::Compound,
                    compound::Detail { compound, standalone: true }
                }
            }
            div { hidden: tab() != Tab::Classify, classify::Classifier {} }
            if (navigation.atlas_opened)() {
                div { hidden: tab() != Tab::Atlas, atlas::Explorer {} }
            }
            if (navigation.rules_opened)() {
                div { hidden: tab() != Tab::Rules,
                    rules::Catalogue {}
                    classes::Catalogue {}
                    reference::Sources {}
                }
            }
        }
        footer { class: "site-footer",
            "Structures are attributed in this browser and are not sent anywhere. "
            a { href: "https://github.com/commons-research/biosynthesizer", "Source" }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_fragment_with_a_smiles_string_opens_the_page_of_its_compound() {
        assert_eq!(
            Destination::from_fragment("smiles=CCO&name=ethanol"),
            Destination::Compound(Compound {
                smiles: "CCO".to_owned(),
                name: "ethanol".to_owned(),
                wikidata: String::new(),
            })
        );
    }

    #[test]
    fn a_taxon_fragment_with_a_wikidata_item_opens_the_atlas_on_that_organism() {
        assert_eq!(
            Destination::from_fragment("taxon=Q156037"),
            Destination::Atlas {
                organism: "Q156037".to_owned()
            }
        );
    }

    #[test]
    fn rule_and_class_fragments_open_the_rules_tab_and_any_other_fragment_the_classify_tab() {
        let rule = biosynthesizer::rules()[0].name();
        assert_eq!(
            Destination::from_fragment(&format!("rule={rule}")),
            Destination::Rules {
                rule: Some(rule),
                class: None
            }
        );
        assert_eq!(
            Destination::from_fragment("rules"),
            Destination::Rules {
                rule: None,
                class: None
            }
        );
        for fragment in [
            "",
            "rule=no-such-rule",
            "class=no%20such%20class",
            "atlas",
            "smiles=",
            "taxon=",
            "taxon=Mentha%20piperita",
            "taxon=P31",
        ] {
            assert_eq!(
                Destination::from_fragment(fragment),
                Destination::Classify,
                "{fragment}"
            );
        }
    }

    #[test]
    fn a_class_fragment_written_by_the_page_reads_back_as_its_class() {
        let class = Class::TerpenoidIndoleAlkaloids;
        let fragment = format!("class={}", address::escape(class.name()));
        assert_eq!(fragment, "class=terpenoid%20indole%20alkaloids");
        assert_eq!(
            Destination::from_fragment(&fragment),
            Destination::Rules {
                rule: None,
                class: Some(class)
            }
        );
    }
}
