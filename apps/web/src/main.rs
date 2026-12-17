//! Browser front end of the `biosynthesizer` library.

mod address;
mod atlas;
mod bar;
mod batch;
mod classes;
mod classify;
mod dendrogram;
mod download;
mod proposal;
mod radial;
mod rules;
mod structure;

use std::rc::Rc;

use biosynthesizer::{Attributor, Class, Rule};
use dioxus::prelude::*;

const STYLESHEET: Asset = asset!("/assets/main.css");

fn main() {
    dioxus::launch(App);
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    Classify,
    Atlas,
    Rules,
}

/// The tab on show and the rule and the class the Rules tab details, shared so that a result can open them.
#[derive(Clone, Copy)]
pub(crate) struct Navigation {
    tab: Signal<Tab>,
    rule: Signal<Option<&'static str>>,
    class: Signal<Option<Class>>,
    /// Address fragment of the Rules tab, which names what was opened last.
    rules_fragment: Signal<String>,
    rules_opened: Signal<bool>,
}

impl Navigation {
    /// Reads the tab and what it details from the page address, as in `#rule=secologanin-unit`, `#class=lignans` or `#rules`.
    fn from_address() -> Self {
        let fragment = address::fragment();
        let rule = fragment.strip_prefix("rule=").and_then(|name| {
            biosynthesizer::rules()
                .iter()
                .map(Rule::name)
                .find(|known| *known == name)
        });
        let class = fragment
            .strip_prefix("class=")
            .and_then(|name| name.parse().ok());
        let on_rules = rule.is_some() || class.is_some() || fragment == "rules";
        Self {
            tab: Signal::new(if on_rules { Tab::Rules } else { Tab::Classify }),
            rule: Signal::new(rule),
            class: Signal::new(class),
            rules_fragment: Signal::new(if on_rules {
                fragment
            } else {
                "rules".to_owned()
            }),
            rules_opened: Signal::new(on_rules),
        }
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
        self.rules_fragment.set(format!("class={class}"));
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
            Tab::Classify | Tab::Atlas => address::set_fragment(""),
        }
    }
}

#[component]
fn App() -> Element {
    use_context_provider(|| Rc::new(Attributor::new()));
    let navigation = use_context_provider(Navigation::from_address);
    let tab = navigation.tab;
    let mut atlas_opened = use_signal(|| false);
    rsx! {
        // A rule named in the address is laid out before the stylesheet arrives, so it is brought into view again after.
        document::Stylesheet {
            href: STYLESHEET,
            onload: address::scroll_script(&[rules::REVEALED, classes::REVEALED].concat()),
        }
        header { class: "site-header",
            h1 { "biosynthesizer" }
            p {
                "Attributes each carbon atom of a natural product to a biosynthetic building block of Dewick's "
                em { "Medicinal Natural Products" }
                ", sums the carbons each pathway supplies and names the class the book files the compound under."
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
                    onclick: move |_| {
                        atlas_opened.set(true);
                        navigation.show(Tab::Atlas);
                    },
                    "LOTUS atlas"
                }
                button {
                    class: if tab() == Tab::Rules { "active" },
                    onclick: move |_| navigation.show(Tab::Rules),
                    "Building blocks and rules"
                }
            }
            div { hidden: tab() != Tab::Classify, classify::Classifier {} }
            if atlas_opened() {
                div { hidden: tab() != Tab::Atlas, atlas::Explorer {} }
            }
            if (navigation.rules_opened)() {
                div { hidden: tab() != Tab::Rules,
                    rules::Catalogue {}
                    classes::Catalogue {}
                }
            }
        }
        footer { class: "site-footer",
            "Structures are attributed in this browser and are not sent anywhere. "
            a { href: "https://github.com/commons-research/biosynthesizer", "Source" }
        }
    }
}
