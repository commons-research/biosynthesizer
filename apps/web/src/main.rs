//! Browser front end of the `biosynthesizer` library.

mod atlas;
mod bar;
mod batch;
mod classify;
mod dendrogram;
mod download;
mod radial;
mod structure;

use std::rc::Rc;

use biosynthesizer::Attributor;
use dioxus::prelude::*;

const STYLESHEET: Asset = asset!("/assets/main.css");

fn main() {
    dioxus::launch(App);
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    Classify,
    Atlas,
}

#[component]
fn App() -> Element {
    use_context_provider(|| Rc::new(Attributor::new()));
    let mut tab = use_signal(|| Tab::Classify);
    let mut atlas_opened = use_signal(|| false);
    rsx! {
        document::Stylesheet { href: STYLESHEET }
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
                    onclick: move |_| tab.set(Tab::Classify),
                    "Attribute structures"
                }
                button {
                    class: if tab() == Tab::Atlas { "active" },
                    onclick: move |_| {
                        atlas_opened.set(true);
                        tab.set(Tab::Atlas);
                    },
                    "LOTUS atlas"
                }
            }
            div { hidden: tab() != Tab::Classify, classify::Classifier {} }
            if atlas_opened() {
                div { hidden: tab() != Tab::Atlas, atlas::Explorer {} }
            }
        }
        footer { class: "site-footer",
            "Structures are attributed in this browser and are not sent anywhere. "
            a { href: "https://github.com/commons-research/biosynthesizer", "Source" }
        }
    }
}
