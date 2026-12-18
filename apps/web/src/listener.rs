//! Browser events the page listens to on targets Dioxus does not render or for kinds it does not name.

use dioxus::core::{Runtime, RuntimeGuard};
use wasm_bindgen::{JsCast as _, closure::Closure};
use web_sys::{Event, EventTarget};

/// A function the browser calls for each event of one kind on one target, until it is dropped.
pub(crate) struct Listener {
    target: EventTarget,
    kind: &'static str,
    callback: Closure<dyn FnMut(Event)>,
}

impl Listener {
    /// Listens for events of this `kind` on `target` on behalf of the Dioxus runtime of the calling component, or returns `None` when the browser refuses.
    pub(crate) fn new(
        target: &EventTarget,
        kind: &'static str,
        mut on_event: impl FnMut(&Event) + 'static,
    ) -> Option<Self> {
        let runtime = Runtime::current();
        let callback = Closure::<dyn FnMut(Event)>::new(move |event: Event| {
            let _guard = RuntimeGuard::new(runtime.clone());
            on_event(&event);
        });
        target
            .add_event_listener_with_callback(kind, callback.as_ref().unchecked_ref())
            .ok()?;
        Some(Self {
            target: target.clone(),
            kind,
            callback,
        })
    }
}

impl Drop for Listener {
    fn drop(&mut self) {
        let _ = self
            .target
            .remove_event_listener_with_callback(self.kind, self.callback.as_ref().unchecked_ref());
    }
}
