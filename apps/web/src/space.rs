//! The chemical-space view of the atlas: every structure a point on the tree that joins each structure to those most like it.

mod canvas;
mod colour;
mod geometry;
mod situation;

use core::ops::Range;
use std::{collections::HashMap, rc::Rc};

use biosynthesizer_atlas::{Atlas, AtlasSpace, Detail};
use dioxus::{
    core::{Runtime, RuntimeGuard},
    html::{geometry::WheelDelta, input_data::MouseButton},
    prelude::*,
};
use gloo_timers::future::TimeoutFuture;
use wasm_bindgen::{JsCast as _, closure::Closure};
use web_sys::HtmlCanvasElement;

use self::{
    canvas::{Canvas, CanvasError},
    colour::{Rgb, group_of, paint, parse_hex},
    geometry::{Camera, Grid, Point},
    situation::{Effect, Event, Key as ViewKey, Pointer, Situation, step},
};
use crate::{
    atlas::{Listed, LoadError, View, compound_page, fetch_bytes, load_chunk},
    bar::pathway_class,
    dendrogram::Lead,
    lens::{Event as LensEvent, Lens},
    listener::Listener,
};

/// Pixels within which a structure counts as under the pointer.
const REACH: f64 = 6.0;
/// Milliseconds the pointer rests on a structure before its name is fetched.
const REST: u32 = 150;
/// Zoom per pixel the wheel turns, as an exponent.
const WHEEL_ZOOM: f64 = 0.0015;
/// Pixels one line of the wheel stands for.
const WHEEL_LINE: f64 = 16.0;
/// Pixels one page of the wheel stands for.
const WHEEL_PAGE: f64 = 400.0;
/// Where a structure without a position is drawn, far outside any view.
const OUTSIDE: [f32; 2] = [-1.0e6; 2];
/// Nodes of the origin hierarchy that take a colour of their own in the origin layer.
const LEVEL_COLOURS: usize = 9;
/// Colour of a structure whose pathway or node has none, when the stylesheet gives none.
const GREY: Rgb = [154, 160, 166];
/// Diameter of a structure in pixels at zoom one, and the limits it stays within.
const POINT: (f64, f64, f64) = (1.6, 1.5, 7.0);

/// The layout as the view draws and searches it.
struct Layout {
    /// Two little-endian `f32` per structure.
    positions: Vec<u8>,
    /// Two little-endian `u32` structure indices per branch.
    branches: Vec<u8>,
    grid: Grid,
    /// Number of structures without a position.
    unplaced: usize,
}

/// Fetches the position and branch files of an atlas of `count` structures.
async fn load_layout(count: usize) -> Result<Layout, LoadError> {
    let positions = fetch_bytes("atlas/space.bin").await?;
    let branches = fetch_bytes("atlas/tree.bin").await?;
    let space = AtlasSpace::new(count, &positions, &branches)?;
    let placed = || (0..count).map(|structure| space.position(structure));
    Ok(Layout {
        positions: placed()
            .flat_map(|position| position.unwrap_or(OUTSIDE))
            .flat_map(f32::to_le_bytes)
            .collect(),
        grid: Grid::new(placed()),
        unplaced: placed().filter(Option::is_none).count(),
        branches,
    })
}

/// What colours the structures.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Layer {
    /// The pathway that supplies most carbons of a structure.
    Pathway,
    /// The nodes below the selected node of the origin hierarchy.
    Origin,
}

/// What the card says in place of, or over, the drawing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Phase {
    Loading,
    Unavailable,
    Drawn,
    Lost,
}

/// The name of a structure, shown at its point.
#[derive(Debug, Clone, PartialEq)]
struct Tooltip {
    structure: usize,
    /// Pixel of the structure on the canvas.
    at: Point,
    /// Name, once its detail file has arrived.
    name: Option<String>,
}

/// The colours the stylesheet gives the pathways, the nodes of the origin layer and everything else.
struct Palette {
    pathways: Vec<Rgb>,
    levels: Vec<Rgb>,
    other: Rgb,
}

impl Palette {
    /// Reads the colours from the custom properties in force on `element`.
    fn read(element: &HtmlCanvasElement, pathways: &[String]) -> Self {
        let style = web_sys::window().and_then(|window| window.get_computed_style(element).ok()?);
        let colour = |property: String| {
            style
                .as_ref()
                .and_then(|style| style.get_property_value(&property).ok())
                .and_then(|value| parse_hex(&value))
        };
        let other = colour("--unassigned".to_owned()).unwrap_or(GREY);
        Self {
            pathways: pathways
                .iter()
                .map(|pathway| colour(format!("--{}", pathway_class(pathway))).unwrap_or(other))
                .collect(),
            levels: (1..=LEVEL_COLOURS)
                .map(|level| colour(format!("--level-{level}")).unwrap_or(other))
                .collect(),
            other,
        }
    }
}

/// Everything the view keeps between events that the page does not render from.
struct Scene {
    atlas: Rc<Atlas>,
    situation: Situation,
    camera: Camera,
    /// Size of the canvas in layout pixels.
    size: Point,
    /// Device pixels per layout pixel.
    ratio: f64,
    element: Option<HtmlCanvasElement>,
    layout: Option<Rc<Layout>>,
    palette: Option<Palette>,
    canvas: Option<Canvas>,
    /// Whether the view is the summary of a lens that does not lead, drawn whole and deaf to gestures.
    compact: bool,
    frame_pending: bool,
    frame: Option<Closure<dyn FnMut()>>,
    listeners: Vec<Listener>,
    /// Detail files fetched so far, by their number.
    chunks: HashMap<usize, Rc<Vec<Detail>>>,
}

/// The nodes of the origin hierarchy that colour the origin layer: those below `selected`, the node itself when none is below, or the top nodes without a selection.
fn level_nodes(atlas: &Atlas, selected: Option<usize>) -> Vec<usize> {
    let below = atlas.origin_children(selected);
    match selected {
        Some(node) if below.is_empty() => vec![node],
        _ => below.to_vec(),
    }
}

/// Handles on the state of the view, cheap to copy into event handlers.
#[derive(Clone, Copy)]
struct Stage {
    scene: CopyValue<Scene>,
    phase: Signal<Phase>,
    notice: Signal<Option<String>>,
    rectangle: Signal<Option<[Point; 2]>>,
    tooltip: Signal<Option<Tooltip>>,
    layer: Signal<Layer>,
    view: View,
    listed: Memo<Vec<usize>>,
}

impl Stage {
    /// Takes the view through one step of its table and does what the step asks.
    fn dispatch(mut self, event: Event) {
        let (next, effect) = {
            let mut scene = self.scene.write();
            let (next, effect) = step(scene.situation, event);
            scene.situation = next;
            (next, effect)
        };
        let phase = match next {
            Situation::Loading => Phase::Loading,
            Situation::Unavailable => Phase::Unavailable,
            Situation::Lost => Phase::Lost,
            Situation::Idle { .. } | Situation::Panning { .. } | Situation::Marking { .. } => {
                Phase::Drawn
            }
        };
        if *self.phase.peek() != phase {
            self.phase.set(phase);
        }
        let rectangle = match next {
            Situation::Marking { from, to, .. } => Some([from, to]),
            _ => None,
        };
        if *self.rectangle.peek() != rectangle {
            self.rectangle.set(rectangle);
        }
        if let Some(effect) = effect {
            self.run(effect);
        }
    }

    /// Takes a gesture of the reader through the table, unless the view is a summary.
    fn gesture(self, event: Event) {
        if !self.scene.read().compact {
            self.dispatch(event);
        }
    }

    /// Makes the view a summary or the leading lens, and draws it as such.
    fn set_compact(mut self, compact: bool) {
        if self.scene.read().compact == compact {
            return;
        }
        self.scene.write().compact = compact;
        self.drop_tooltip();
        self.request_frame();
    }

    /// Does what a step of the table asks.
    fn run(mut self, effect: Effect) {
        match effect {
            Effect::Build | Effect::Resize => {
                self.measure();
                self.request_frame();
            }
            Effect::Camera { by, factor, about } => {
                {
                    let mut scene = self.scene.write();
                    let size = scene.size;
                    let about = about.unwrap_or([size[0] / 2.0, size[1] / 2.0]);
                    scene.camera = scene.camera.moved(by, size).zoomed(factor, about, size);
                }
                self.drop_tooltip();
                self.request_frame();
            }
            Effect::Reset => {
                self.scene.write().camera = Camera::default();
                self.drop_tooltip();
                self.request_frame();
            }
            Effect::Hover(at) => self.hover(at),
            Effect::DropTooltip => self.drop_tooltip(),
            Effect::Open(at) => self.open(at),
            Effect::Select { from, to } => {
                let inside = {
                    let scene = self.scene.read();
                    let corner = |pixel| scene.camera.to_layout(pixel, scene.size);
                    scene
                        .layout
                        .as_ref()
                        .map(|layout| layout.grid.inside(corner(from), corner(to)))
                        .unwrap_or_default()
                };
                if inside.is_empty() {
                    self.view.clear_region();
                } else {
                    self.view.select_region(inside);
                }
            }
            Effect::ClearRegion => self.view.clear_region(),
            Effect::Recolour => {
                let colours = self.colours();
                if let Some(canvas) = &self.scene.read().canvas {
                    canvas.recolour(&colours);
                }
                self.request_frame();
            }
        }
    }

    /// Four colour bytes per structure for the layer and the selection of the moment.
    fn colours(self) -> Vec<u8> {
        let scene = self.scene.read();
        let atlas = &scene.atlas;
        let count = atlas.index().structure_count;
        let listed = self.listed.peek();
        let Some(palette) = &scene.palette else {
            return paint(count, &[], GREY, |_| None, &listed);
        };
        match *self.layer.peek() {
            Layer::Pathway => paint(
                count,
                &palette.pathways,
                palette.other,
                |structure| atlas.leading_pathway(structure),
                &listed,
            ),
            Layer::Origin => {
                let selected = self.view.peek_origin();
                let ranges: Vec<Range<usize>> = level_nodes(atlas, selected)
                    .into_iter()
                    .map(|node| atlas.index().origins[node].structures.clone())
                    .collect();
                paint(
                    count,
                    &palette.levels,
                    palette.other,
                    |structure| group_of(&ranges, structure),
                    &listed,
                )
            }
        }
    }

    /// Takes the size of the canvas on the page and gives the drawing as many pixels.
    fn measure(mut self) {
        let mut scene = self.scene.write();
        let Some(element) = &scene.element else {
            return;
        };
        let size = [
            f64::from(element.client_width()),
            f64::from(element.client_height()),
        ];
        let ratio = web_sys::window().map_or(1.0, |window| window.device_pixel_ratio());
        if let Some(canvas) = &scene.canvas {
            canvas.resize(size, ratio);
        }
        scene.size = size;
        scene.ratio = ratio;
    }

    /// Asks the browser for one frame, unless one is already on its way.
    fn request_frame(mut self) {
        let mut scene = self.scene.write();
        if scene.frame_pending {
            return;
        }
        let requested =
            web_sys::window()
                .zip(scene.frame.as_ref())
                .is_some_and(|(window, frame)| {
                    window
                        .request_animation_frame(frame.as_ref().unchecked_ref())
                        .is_ok()
                });
        scene.frame_pending = requested;
    }

    /// Draws the frame the browser was asked for.
    fn draw(mut self) {
        let mut scene = self.scene.write();
        scene.frame_pending = false;
        if let Some(canvas) = &scene.canvas {
            let (base, smallest, largest) = POINT;
            let camera = if scene.compact {
                Camera::default()
            } else {
                scene.camera
            };
            let diameter = (base * camera.zoom().sqrt()).clamp(smallest, largest);
            canvas.draw(camera.clip(scene.size), diameter * scene.ratio);
        }
    }

    /// Uploads the layout to the graphics context of the canvas, with the colours of the moment.
    fn upload(mut self) -> Result<(), CanvasError> {
        let colours = self.colours();
        let mut scene = self.scene.write();
        let (Some(element), Some(layout)) = (&scene.element, &scene.layout) else {
            return Ok(());
        };
        let canvas = Canvas::new(element, &layout.positions, &layout.branches, &colours)?;
        scene.canvas = Some(canvas);
        Ok(())
    }

    /// Builds the drawing once the canvas is on the page and the layout has arrived, or makes the view unavailable when the graphics card refuses.
    fn start(mut self) {
        {
            let mut scene = self.scene.write();
            let (Situation::Loading, Some(element), Some(_)) =
                (scene.situation, &scene.element, &scene.layout)
            else {
                return;
            };
            let palette = Palette::read(element, &scene.atlas.index().pathways);
            scene.palette = Some(palette);
        }
        match self.upload() {
            Ok(()) => self.dispatch(Event::Loaded),
            Err(error) => self.fail(error.to_string()),
        }
    }

    /// Makes a loading view unavailable for this `reason`.
    fn fail(mut self, reason: String) {
        self.notice.set(Some(reason));
        self.dispatch(Event::Failed);
    }

    /// Takes the tooltip away.
    fn drop_tooltip(mut self) {
        if self.tooltip.peek().is_some() {
            self.tooltip.set(None);
        }
    }

    /// The structure under the pixel `at` and the pixel of its point.
    fn under(self, at: Point) -> Option<(usize, Point)> {
        let scene = self.scene.read();
        let (structure, point) = scene.layout.as_ref()?.grid.nearest(
            scene.camera.to_layout(at, scene.size),
            scene.camera.reach(REACH, scene.size),
        )?;
        Some((structure, scene.camera.to_screen(point, scene.size)))
    }

    /// The detail of `structure` when its file has been fetched.
    fn fetched(self, structure: usize) -> Option<Detail> {
        let scene = self.scene.read();
        let chunk_size = scene.atlas.index().chunk_size.max(1);
        scene
            .chunks
            .get(&(structure / chunk_size))?
            .get(structure % chunk_size)
            .cloned()
    }

    /// The detail of `structure`, fetching its file when it has not been fetched, or `None` when the file cannot be had.
    async fn detail(mut self, structure: usize) -> Option<Detail> {
        if let Some(detail) = self.fetched(structure) {
            return Some(detail);
        }
        let chunk = structure / self.scene.read().atlas.index().chunk_size.max(1);
        let details = load_chunk(chunk).await.ok()?;
        self.scene.write().chunks.insert(chunk, Rc::new(details));
        self.fetched(structure)
    }

    /// Names the structure under the pixel `at`, once the pointer has rested on it for a structure whose file is still to fetch.
    fn hover(mut self, at: Point) {
        let Some((structure, point)) = self.under(at) else {
            self.drop_tooltip();
            return;
        };
        if self
            .tooltip
            .peek()
            .as_ref()
            .is_some_and(|tooltip| tooltip.structure == structure)
        {
            return;
        }
        let name = self.fetched(structure).map(|detail| display_name(&detail));
        let waiting = name.is_none();
        self.tooltip.set(Some(Tooltip {
            structure,
            at: point,
            name,
        }));
        if waiting {
            spawn(async move {
                TimeoutFuture::new(REST).await;
                let rested = |stage: Self| {
                    stage
                        .tooltip
                        .peek()
                        .as_ref()
                        .is_some_and(|tooltip| tooltip.structure == structure)
                };
                if !rested(self) {
                    return;
                }
                let name = self.detail(structure).await.map_or_else(
                    || "The name could not be fetched.".to_owned(),
                    |detail| display_name(&detail),
                );
                if rested(self) {
                    self.tooltip.set(Some(Tooltip {
                        structure,
                        at: point,
                        name: Some(name),
                    }));
                }
            });
        }
    }

    /// Opens the page of the structure under the pixel `at`, if there is one.
    fn open(self, at: Point) {
        let Some((structure, _)) = self.under(at) else {
            return;
        };
        if let Some(detail) = self.fetched(structure) {
            open_page(&detail);
        } else {
            spawn(async move {
                if let Some(detail) = self.detail(structure).await {
                    open_page(&detail);
                }
            });
        }
    }

    /// Keeps the canvas, listens for what Dioxus does not report and builds the drawing if the layout has arrived.
    fn mount(mut self, element: HtmlCanvasElement) {
        let runtime = Runtime::current();
        let frame = Closure::<dyn FnMut()>::new(move || {
            let _guard = RuntimeGuard::new(runtime.clone());
            self.draw();
        });
        let lost = Listener::new(&element, "webglcontextlost", move |event| {
            event.prevent_default();
            self.scene.write().canvas = None;
            self.dispatch(Event::ContextLost);
        });
        let restored = Listener::new(&element, "webglcontextrestored", move |_| {
            match self.upload() {
                Ok(()) => self.dispatch(Event::ContextRestored),
                Err(error) => self.notice.set(Some(error.to_string())),
            }
        });
        let hidden = web_sys::window()
            .and_then(|window| window.document())
            .and_then(|document| {
                Listener::new(&document.clone(), "visibilitychange", move |_| {
                    if document.hidden() {
                        self.dispatch(Event::Hidden);
                    }
                })
            });
        {
            let mut scene = self.scene.write();
            scene.element = Some(element);
            scene.frame = Some(frame);
            scene.listeners = [lost, restored, hidden].into_iter().flatten().collect();
        }
        self.start();
    }
}

/// The name of a structure, or its Wikidata identifier when the source names none.
fn display_name(detail: &Detail) -> String {
    if detail.name.is_empty() {
        detail.wikidata.clone()
    } else {
        detail.name.clone()
    }
}

/// Opens the page of a structure in another tab, or in this one when the browser refuses a new tab.
fn open_page(detail: &Detail) {
    let Some(window) = web_sys::window() else {
        return;
    };
    let address = compound_page(detail);
    if !matches!(
        window.open_with_url_and_target(&address, "_blank"),
        Ok(Some(_))
    ) {
        // A browser that refuses this too leaves the reader on the atlas.
        let _ = window.location().set_hash(&address);
    }
}

/// The pointer of a Dioxus pointer event, relative to the canvas.
fn pointer_of(event: &PointerEvent) -> Pointer {
    let at = event.element_coordinates();
    Pointer {
        id: event.pointer_id(),
        at: [at.x, at.y],
    }
}

/// The key of the view a keyboard key stands for.
fn view_key(key: &Key) -> Option<ViewKey> {
    match key {
        Key::ArrowLeft => Some(ViewKey::Left),
        Key::ArrowRight => Some(ViewKey::Right),
        Key::ArrowUp => Some(ViewKey::Up),
        Key::ArrowDown => Some(ViewKey::Down),
        Key::Escape => Some(ViewKey::Escape),
        Key::Character(character) => match character.as_str() {
            "+" | "=" => Some(ViewKey::Closer),
            "-" => Some(ViewKey::Further),
            "0" => Some(ViewKey::Reset),
            _ => None,
        },
        _ => None,
    }
}

/// The swatches of the origin layer: the nodes that have a colour of their own, and one entry for the rest.
#[component]
fn LevelLegend() -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let index = atlas.index();
    let nodes = level_nodes(&atlas, view.selected_origin());
    let others = nodes.len().saturating_sub(LEVEL_COLOURS);
    rsx! {
        ul { class: "legend",
            for (place , node) in nodes.into_iter().take(LEVEL_COLOURS).enumerate() {
                li { key: "{node}",
                    span { class: "swatch", style: "background: var(--level-{place + 1})" }
                    {index.origins[node].label.clone()}
                }
            }
            if others > 0 {
                li {
                    span { class: "swatch unassigned" }
                    "{others} others"
                }
            }
        }
    }
}

/// The card that shows every structure of the atlas on the tree of its nearest neighbours. A `compact` card is the summary of the lens while another lens leads: the whole drawing with the selection lit, without gestures.
#[component]
pub(crate) fn SpaceView(compact: bool) -> Element {
    let atlas = use_context::<Rc<Atlas>>();
    let view = use_context::<View>();
    let lead = use_context::<Lead>();
    let Listed(listed) = use_context();
    let scene = use_hook({
        let atlas = atlas.clone();
        move || {
            CopyValue::new(Scene {
                atlas,
                situation: Situation::Loading,
                camera: Camera::default(),
                size: [0.0, 0.0],
                ratio: 1.0,
                element: None,
                layout: None,
                palette: None,
                canvas: None,
                compact,
                frame_pending: false,
                frame: None,
                listeners: Vec::new(),
                chunks: HashMap::new(),
            })
        }
    });
    let mut stage = Stage {
        scene,
        phase: use_signal(|| Phase::Loading),
        notice: use_signal(|| None),
        rectangle: use_signal(|| None),
        tooltip: use_signal(|| None),
        layer: use_signal(|| Layer::Pathway),
        view,
        listed,
    };
    stage.set_compact(compact);
    let count = atlas.index().structure_count;
    let layout =
        use_resource(move || async move { load_layout(count).await.map(Rc::new).map_err(Rc::new) });
    use_effect(move || match &*layout.read() {
        None => {}
        Some(Ok(arrived)) => {
            stage.scene.write().layout = Some(Rc::clone(arrived));
            stage.start();
        }
        Some(Err(error)) => stage.fail(error.to_string()),
    });
    use_effect(move || {
        listed.read();
        view.selected_origin();
        stage.layer.read();
        stage.dispatch(Event::Recolour);
    });
    let unplaced = match &*layout.read() {
        Some(Ok(arrived)) => arrived.unplaced,
        _ => 0,
    };
    let layer = (stage.layer)();
    let phase = (stage.phase)();
    let rectangle = (stage.rectangle)().map(|[from, to]| {
        (
            from[0].min(to[0]),
            from[1].min(to[1]),
            (from[0] - to[0]).abs(),
            (from[1] - to[1]).abs(),
        )
    });
    let tooltip = stage
        .tooltip
        .read()
        .as_ref()
        .and_then(|tooltip| Some((tooltip.at, tooltip.name.clone()?)));
    rsx! {
        section { class: "card space",
            div { class: "table-header",
                h2 { "Chemical space" }
                if compact {
                    button { onclick: move |_| lead.send(LensEvent::Switch(Lens::Similarity)), "Lead" }
                }
            }
            p { class: "hint",
                if compact {
                    "Each point is a structure, joined to the structures most like it."
                } else {
                    "Each point is a structure, joined to the structures most like it. Drag to move, turn the wheel to zoom, and press a point to open its page. Hold shift and drag to select the structures of a region, and press Escape to drop it."
                }
            }
            div { class: "controls",
                span { class: "hint", "Colour by" }
                button {
                    aria_pressed: layer == Layer::Pathway,
                    onclick: move |_| stage.layer.set(Layer::Pathway),
                    "Pathway"
                }
                button {
                    aria_pressed: layer == Layer::Origin,
                    onclick: move |_| stage.layer.set(Layer::Origin),
                    "Building blocks"
                }
                if unplaced > 0 {
                    span { class: "hint", "{unplaced} structures have no position and are not drawn." }
                }
            }
            if layer == Layer::Origin {
                LevelLegend {}
            }
            div { class: if compact { "space-frame compact" } else { "space-frame" },
                canvas {
                    class: "space-canvas",
                    tabindex: "0",
                    aria_label: "Structures of the atlas placed by structural similarity",
                    onmounted: move |event| {
                        let canvas = event
                            .data()
                            .downcast::<web_sys::Element>()
                            .and_then(|element| element.clone().dyn_into::<HtmlCanvasElement>().ok());
                        if let Some(canvas) = canvas {
                            stage.mount(canvas);
                        }
                    },
                    onresize: move |_| stage.dispatch(Event::Resized),
                    onpointerdown: move |event: PointerEvent| {
                        if event.trigger_button() != Some(MouseButton::Primary) {
                            return;
                        }
                        let pointer = pointer_of(&event);
                        if let Some(element) = &stage.scene.read().element {
                            // Without capture the drag still works while the pointer stays over the canvas.
                            let _ = element.set_pointer_capture(pointer.id);
                        }
                        stage
                            .gesture(Event::Down {
                                pointer,
                                shift: event.modifiers().shift(),
                            });
                    },
                    onpointermove: move |event: PointerEvent| stage.gesture(Event::Move(pointer_of(&event))),
                    onpointerup: move |event: PointerEvent| stage.gesture(Event::Up(pointer_of(&event))),
                    onpointerleave: move |_| stage.gesture(Event::Gone),
                    onpointercancel: move |_| stage.gesture(Event::Gone),
                    onwheel: move |event: WheelEvent| {
                        if compact {
                            return;
                        }
                        event.prevent_default();
                        let turned = match event.delta() {
                            WheelDelta::Pixels(delta) => delta.y,
                            WheelDelta::Lines(delta) => delta.y * WHEEL_LINE,
                            WheelDelta::Pages(delta) => delta.y * WHEEL_PAGE,
                        };
                        let at = event.element_coordinates();
                        stage
                            .dispatch(Event::Wheel {
                                at: [at.x, at.y],
                                factor: (-turned * WHEEL_ZOOM).exp(),
                            });
                    },
                    onkeydown: move |event: KeyboardEvent| {
                        if let Some(key) = view_key(&event.key()).filter(|_| !compact) {
                            event.prevent_default();
                            stage.dispatch(Event::Key(key));
                        }
                    },
                }
                if let Some((left , top , width , height)) = rectangle {
                    div {
                        class: "space-rectangle",
                        style: "left: {left}px; top: {top}px; width: {width}px; height: {height}px",
                    }
                }
                if let Some((at , name)) = tooltip {
                    div { class: "space-tooltip", style: "left: {at[0]}px; top: {at[1]}px", {name} }
                }
                match phase {
                    Phase::Loading => rsx! {
                        p { class: "hint space-status", "Loading the positions of the structures." }
                    },
                    Phase::Unavailable => rsx! {
                        p { class: "notice space-status",
                            "The chemical space cannot be shown. "
                            {(stage.notice)().unwrap_or_default()}
                        }
                    },
                    Phase::Lost => rsx! {
                        p { class: "hint space-status", "The browser took the drawing away. It comes back by itself." }
                    },
                    Phase::Drawn => rsx! {},
                }
            }
        }
    }
}
