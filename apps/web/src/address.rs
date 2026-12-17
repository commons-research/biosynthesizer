//! The part of the page address after `#`, which names the rule or the class on show, and scrolling within the page.

use wasm_bindgen::JsValue;
use web_sys::{ScrollIntoViewOptions, ScrollLogicalPosition};

/// Returns the address fragment without its `#`, with escaped characters such as spaces restored.
pub(crate) fn fragment() -> String {
    web_sys::window()
        .and_then(|window| window.location().hash().ok())
        .and_then(|hash| js_sys::decode_uri_component(hash.trim_start_matches('#')).ok())
        .map(String::from)
        .unwrap_or_default()
}

/// Replaces the address fragment without adding a step to the browser history.
pub(crate) fn set_fragment(fragment: &str) {
    let Some(window) = web_sys::window() else {
        return;
    };
    let location = window.location();
    let (Ok(path), Ok(query), Ok(history)) =
        (location.pathname(), location.search(), window.history())
    else {
        return;
    };
    let mut address = format!("{path}{query}");
    if !fragment.is_empty() {
        address.push('#');
        address.push_str(&String::from(js_sys::encode_uri(fragment)));
    }
    // A browser that refuses leaves the address as it was, and the page works without it.
    let _ = history.replace_state_with_url(&JsValue::NULL, "", Some(&address));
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
