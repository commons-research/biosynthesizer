//! Skeletal formula of a structure with its building blocks shaded in their pathway colours.

use std::rc::Rc;

use biosynthesizer::{Attribution, Attributor, BuildingBlock, Class, Unit, formula_text};
use biosynthesizer_depict::{DepictError, HighlightGroup, depict, depict_molecule, render_svg};
use dioxus::prelude::*;

use crate::{Navigation, bar::pathway_class, classify::PathwayBar, reference::ReferenceLinks};

/// Style class that shades a unit in the colour of its pathway.
fn pathway_shade(unit: &Unit) -> String {
    pathway_class(unit.block().pathway().name())
}

/// Draws `attribution` over the molecule it attributes, each unit shaded in the style class `shade` gives it, or says why it cannot.
fn drawing(
    attribution: &Attribution,
    shade: impl Fn(&Unit) -> String,
) -> Result<String, DepictError> {
    let depiction = depict_molecule(attribution.molecule())?;
    let classes: Vec<String> = attribution.units().iter().map(shade).collect();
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
        .and_then(|attribution| {
            drawing(&attribution, pathway_shade).map_err(|error| error.to_string())
        });
    match svg {
        Ok(svg) => rsx! {
            div { class: "structure-drawing thumbnail", dangerous_inner_html: svg }
        },
        Err(error) => rsx! {
            p { class: "notice thumbnail", title: error, "No drawing" }
        },
    }
}

/// The structure with the units `rule` located shaded in the colour of their pathway and every other unit in grey.
#[component]
pub(crate) fn RuleDrawing(smiles: &'static str, rule: &'static str, thumbnail: bool) -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let svg = attributor
        .attribute(smiles)
        .map_err(|error| error.to_string())
        .and_then(|attribution| {
            drawing(&attribution, |unit| {
                if unit.rule() == rule {
                    pathway_shade(unit)
                } else {
                    "other".to_owned()
                }
            })
            .map_err(|error| error.to_string())
        });
    match svg {
        Ok(svg) => rsx! {
            div {
                class: "structure-drawing",
                class: if thumbnail { "thumbnail" },
                dangerous_inner_html: svg,
            }
        },
        Err(error) => rsx! {
            p { class: "notice", title: error, "No drawing" }
        },
    }
}

/// The bare skeleton of a building block, shaded in the colour of its pathway.
#[component]
pub(crate) fn BlockDrawing(block: BuildingBlock) -> Element {
    match depict(block.skeleton()) {
        Ok(depiction) => {
            let atoms: Vec<usize> = (0..depiction.atoms().len()).collect();
            let class = pathway_class(block.pathway().name());
            let svg = render_svg(
                &depiction,
                &[HighlightGroup {
                    atoms: &atoms,
                    class: &class,
                    label: None,
                }],
            );
            rsx! {
                div { class: "structure-drawing thumbnail", dangerous_inner_html: svg }
            }
        }
        Err(error) => rsx! {
            p { class: "notice thumbnail", title: "{error}", "No drawing" }
        },
    }
}

/// The three lines that describe a structure wherever one is shown, in one order and under the same labels.
#[component]
pub(crate) fn Record(class: Element, blocks: Element, pathways: Element) -> Element {
    rsx! {
        dl { class: "record",
            dt { "Class" }
            dd { {class} }
            dt { "Building blocks" }
            dd { {blocks} }
            dt { "Pathways" }
            dd { {pathways} }
        }
    }
}

/// The structure with every unit shaded, followed by its class with the works behind it, its building blocks and its pathways.
#[component]
pub(crate) fn StructureDrawing(smiles: String) -> Element {
    let attributor = use_context::<Rc<Attributor>>();
    let Ok(attribution) = attributor.attribute(&smiles) else {
        return rsx! {};
    };
    let navigation = use_context::<Navigation>();
    let lineage = attribution.class().map(Class::lineage).unwrap_or_default();
    let reference = attribution.class().map(Class::reference);
    let formula = formula_text(&attribution.formula());
    rsx! {
        div { class: "structure",
            match drawing(&attribution, pathway_shade) {
                Ok(svg) => rsx! {
                    div { class: "structure-drawing", dangerous_inner_html: svg }
                },
                Err(error) => rsx! {
                    p { class: "notice", "The structure could not be drawn. {error}" }
                },
            }
            Record {
                class: rsx! {
                    if lineage.is_empty() {
                        span { class: "hint", "No class fits this structure." }
                    } else {
                        ol { class: "lineage",
                            for class in lineage {
                                li {
                                    button {
                                        class: "link",
                                        title: "Show this class",
                                        onclick: move |_| navigation.open_class(class),
                                        {class.name()}
                                    }
                                }
                            }
                        }
                        if let Some(reference) = reference {
                            span { class: "hint",
                                ReferenceLinks { reference }
                            }
                        }
                    }
                },
                blocks: rsx! {
                    if formula.is_empty() {
                        span { class: "hint", "No building block was found." }
                    } else {
                        span { class: "formula", {formula} }
                    }
                },
                pathways: rsx! {
                    PathwayBar { shares: attribution.pathways(), carbon_count: attribution.carbon_count() }
                },
            }
        }
    }
}
