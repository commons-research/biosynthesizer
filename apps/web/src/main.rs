//! Browser front end of the `biosynthesizer` library.

mod batch;
mod classify;
mod download;

use std::rc::Rc;

use biosynthesizer::Attributor;
use dioxus::prelude::*;

const STYLESHEET: Asset = asset!("/assets/main.css");

fn main() {
    dioxus::launch(App);
}

#[component]
fn App() -> Element {
    use_context_provider(|| Rc::new(Attributor::new()));
    rsx! {
        document::Stylesheet { href: STYLESHEET }
        header { class: "site-header",
            h1 { "biosynthesizer" }
            p {
                "Attributes each carbon atom of a natural product to a biosynthetic building block of Dewick's "
                em { "Medicinal Natural Products" }
                " and sums the carbons each pathway supplies."
            }
        }
        main { classify::Classifier {} }
        footer { class: "site-footer",
            "Structures are attributed in this browser and are not sent anywhere. "
            a { href: "https://github.com/commons-research/biosynthesizer", "Source" }
        }
    }
}
