//! Skeletal formula of a structure with its building blocks shaded in their pathway colours.

use std::rc::Rc;

use biosynthesizer::{Attribution, Attributor, Class};
use biosynthesizer_depict::{DepictError, HighlightGroup, depict_molecule, render_svg};
use dioxus::prelude::*;

use crate::bar::pathway_class;

/// Draws `attribution` over the molecule it attributes, or says why it cannot.
fn drawing(attribution: &Attribution) -> Result<String, DepictError> {
    let depiction = depict_molecule(attribution.molecule())?;
    let classes: Vec<String> = attribution
        .units()
        .iter()
        .map(|unit| pathway_class(unit.block().pathway().name()))
        .collect();
    let groups: Vec<HighlightGroup<'_>> = attribution
        .units()
        .iter()
        .zip(&classes)
        .map(|(unit, class)| HighlightGroup {
            atoms: unit.atoms(),
            class,
            label: Some(unit.block().name()),
        })
        .collect();
    Ok(render_svg(&depiction, &groups))
}

/// The structure with every unit shaded, sized for a gallery.
#[component]
pub(crate) fn StructureThumbnail(smiles: String) -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let svg = attributor
        .attribute(&smiles)
        .map_err(|error| error.to_string())
        .and_then(|attribution| drawing(&attribution).map_err(|error| error.to_string()));
    match svg {
        Ok(svg) => rsx! {
            div { class: "structure-drawing thumbnail", dangerous_inner_html: svg }
        },
        Err(error) => rsx! {
            p { class: "notice thumbnail", title: error, "No drawing" }
        },
    }
}

/// The structure with every unit shaded, followed by the class Dewick files it under.
#[component]
pub(crate) fn StructureDrawing(smiles: String) -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let Ok(attribution) = attributor.attribute(&smiles) else {
        return rsx! {};
    };
    let lineage: Vec<&str> = attribution
        .class()
        .map(|class| class.lineage().into_iter().map(Class::name).collect())
        .unwrap_or_default();
    let reference = attribution.class().map(Class::reference);
    rsx! {
        div { class: "structure",
            match drawing(&attribution) {
                Ok(svg) => rsx! {
                    div { class: "structure-drawing", dangerous_inner_html: svg }
                },
                Err(error) => rsx! {
                    p { class: "notice", "The structure could not be drawn. {error}" }
                },
            }
            div { class: "structure-class",
                if lineage.is_empty() {
                    span { class: "hint", "No class of Dewick fits this structure." }
                } else {
                    ol { class: "lineage",
                        for name in lineage {
                            li { {name} }
                        }
                    }
                    if let Some(reference) = reference {
                        span { class: "hint", {reference} }
                    }
                }
            }
        }
    }
}
