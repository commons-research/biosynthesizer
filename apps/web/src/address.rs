//! The part of the page address after `#`, which names the rule, the class or the structure on show, and scrolling within the page.
//!
//! A fragment keeps its values escaped, as in `class=terpenoid%20indole%20alkaloids`, so that an escaped `&` or `=` inside a value stays apart from the ones that separate values.

use dioxus::core::{Runtime, RuntimeGuard};
use percent_encoding::{
    AsciiSet, NON_ALPHANUMERIC, PercentEncode, percent_decode_str, utf8_percent_encode,
};
use wasm_bindgen::{JsCast as _, JsValue, closure::Closure};
use web_sys::{ScrollIntoViewOptions, ScrollLogicalPosition, Window};

const ESCAPED: &AsciiSet = &NON_ALPHANUMERIC
    .remove(b'-')
    .remove(b'_')
    .remove(b'.')
    .remove(b'~')
    .remove(b'(')
    .remove(b')');

/// Escapes `value` for a fragment, keeping parentheses as written, since those of a SMILES string are balanced and an issue or a Markdown link keeps balanced ones in an address.
pub(crate) fn escape(value: &str) -> PercentEncode<'_> {
    utf8_percent_encode(value, ESCAPED)
}

/// Restores the characters of an escaped fragment value.
pub(crate) fn unescape(value: &str) -> String {
    percent_decode_str(value).decode_utf8_lossy().into_owned()
}

/// Returns the address fragment without its `#`, with its values still escaped.
pub(crate) fn fragment() -> String {
    web_sys::window()
        .and_then(|window| window.location().hash().ok())
        .map(|hash| hash.trim_start_matches('#').to_owned())
        .unwrap_or_default()
}

/// Returns the address of this page with `fragment` in place of its own, as a path from the host or, with `origin`, in full.
fn address_with(window: &Window, fragment: &str, origin: bool) -> Option<String> {
    let location = window.location();
    let mut address = if origin {
        location.origin().ok()?
    } else {
        String::new()
    };
    address.push_str(&location.pathname().ok()?);
    address.push_str(&location.search().ok()?);
    if !fragment.is_empty() {
        address.push('#');
        address.push_str(fragment);
    }
    Some(address)
}

/// Returns the full address of this page with `fragment` in place of its own, to be quoted outside the page.
pub(crate) fn page_address(fragment: &str) -> Option<String> {
    address_with(&web_sys::window()?, fragment, true)
}

/// Replaces the address fragment, whose values are escaped, without adding a step to the browser history.
pub(crate) fn set_fragment(fragment: &str) {
    let Some(window) = web_sys::window() else {
        return;
    };
    let (Some(address), Ok(history)) = (address_with(&window, fragment, false), window.history())
    else {
        return;
    };
    // A browser that refuses leaves the address as it was, and the page works without it.
    let _ = history.replace_state_with_url(&JsValue::NULL, "", Some(&address));
}

/// Calls a function each time the reader changes the address fragment, until it is dropped.
///
/// The browser keeps the page when only the fragment changes, so an address typed or pasted over the one on show reaches the page through this listener.
pub(crate) struct FragmentListener {
    window: Window,
    callback: Closure<dyn FnMut()>,
}

impl FragmentListener {
    /// Listens on behalf of the Dioxus runtime of the calling component, or returns `None` without a browser window.
    pub(crate) fn new(mut on_change: impl FnMut() + 'static) -> Option<Self> {
        let window = web_sys::window()?;
        let runtime = Runtime::current();
        let callback = Closure::<dyn FnMut()>::new(move || {
            let _guard = RuntimeGuard::new(runtime.clone());
            on_change();
        });
        window
            .add_event_listener_with_callback("hashchange", callback.as_ref().unchecked_ref())
            .ok()?;
        Some(Self { window, callback })
    }
}

impl Drop for FragmentListener {
    fn drop(&mut self) {
        let _ = self.window.remove_event_listener_with_callback(
            "hashchange",
            self.callback.as_ref().unchecked_ref(),
        );
    }
}

/// JavaScript that brings the elements with these `ids` into view, for a moment only the page itself can catch.
pub(crate) fn scroll_script(ids: &[&str]) -> String {
    format!(
        "for (const id of {ids:?}) document.getElementById(id)?.scrollIntoView({{ block: 'nearest' }})"
    )
}

/// Brings the element with this `id` into view, without moving the page when it already shows.
pub(crate) fn scroll_to(id: &str) {
    let element = web_sys::window()
        .and_then(|window| window.document())
        .and_then(|document| document.get_element_by_id(id));
    if let Some(element) = element {
        let options = ScrollIntoViewOptions::new();
        options.set_block(ScrollLogicalPosition::Nearest);
        element.scroll_into_view_with_scroll_into_view_options(&options);
    }
}
