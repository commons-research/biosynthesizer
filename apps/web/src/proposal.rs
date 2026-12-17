//! Addresses that open the rule proposal form of the repository with fields filled in.

use core::fmt::Write as _;

const FORM: &str = concat!(
    env!("CARGO_PKG_REPOSITORY"),
    "/issues/new?template=rule-proposal.yml"
);

/// GitHub answers a longer address with an error page, so a longer text is left for the reader to paste.
const LONGEST_FIELD: usize = 1500;

/// Returns the address of the form with its title and the fields named by their `id` filled in.
pub(crate) fn proposal_address(title: &str, fields: &[(&str, &str)]) -> String {
    let mut address = format!("{FORM}&title={}", js_sys::encode_uri_component(title));
    for (id, text) in fields {
        if text.len() <= LONGEST_FIELD {
            let _ = write!(address, "&{id}={}", js_sys::encode_uri_component(text));
        }
    }
    address
}
