//! Colours of the structures in the chemical-space view.

use core::ops::Range;

/// Red, green and blue.
pub(crate) type Rgb = [u8; 3];

/// Colour and opacity of a structure outside the selection.
const PALE: [u8; 4] = [128, 128, 128, 44];

/// Reads a colour written as `#e69f00`, or as `#8ce` the way a minified stylesheet shortens `#88ccee`, blanks around it allowed.
pub(crate) fn parse_hex(text: &str) -> Option<Rgb> {
    let digits = text.trim().strip_prefix('#')?;
    if !digits.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return None;
    }
    let channel = |digits: &str| u8::from_str_radix(digits, 16).ok();
    match digits.len() {
        6 => Some([0, 2, 4].map(|start| channel(&digits[start..start + 2]))),
        3 => Some([0, 1, 2].map(|start| channel(&digits[start..=start]).map(|digit| digit * 17))),
        _ => None,
    }
    .and_then(|[red, green, blue]| Some([red?, green?, blue?]))
}

/// Which of `ranges`, ascending and apart, holds `structure`.
pub(crate) fn group_of(ranges: &[Range<usize>], structure: usize) -> Option<usize> {
    let place = ranges.partition_point(|range| range.end <= structure);
    ranges
        .get(place)
        .is_some_and(|range| range.contains(&structure))
        .then_some(place)
}

/// Four colour bytes for each of `count` structures.
///
/// A structure listed in `chosen`, which is ascending, takes the colour of `palette` at the place `group` gives it, or `other` without a group or beyond the palette. Every other structure is pale.
pub(crate) fn paint(
    count: usize,
    palette: &[Rgb],
    other: Rgb,
    group: impl Fn(usize) -> Option<usize>,
    chosen: &[usize],
) -> Vec<u8> {
    let mut bytes = PALE.repeat(count);
    let (cells, _) = bytes.as_chunks_mut::<4>();
    for &structure in chosen {
        if let Some(cell) = cells.get_mut(structure) {
            let [red, green, blue] = group(structure)
                .and_then(|place| palette.get(place))
                .copied()
                .unwrap_or(other);
            *cell = [red, green, blue, u8::MAX];
        }
    }
    bytes
}

#[cfg(test)]
mod tests {
    use super::{group_of, paint, parse_hex};

    #[test]
    fn a_hexadecimal_colour_is_read_with_blanks_around_it_and_anything_else_refused() {
        assert_eq!(parse_hex("#e69f00"), Some([230, 159, 0]));
        assert_eq!(parse_hex(" #0072B2\n"), Some([0, 114, 178]));
        assert_eq!(parse_hex("#8ce"), Some([136, 204, 238]));
        for text in [
            "", "e69f00", "#e69f0", "#e69f000", "#e69g00", "#é9f00", "#é9", "red",
        ] {
            assert_eq!(parse_hex(text), None, "{text}");
        }
    }

    #[test]
    fn a_structure_belongs_to_the_range_that_holds_it() {
        let ranges = [2..5, 5..6, 9..12];
        assert_eq!(
            [0, 2, 4, 5, 6, 9, 11, 12].map(|structure| group_of(&ranges, structure)),
            [
                None,
                Some(0),
                Some(0),
                Some(1),
                None,
                Some(2),
                Some(2),
                None
            ]
        );
        assert_eq!(group_of(&[], 3), None);
    }

    #[test]
    fn chosen_structures_take_the_colour_of_their_group_and_the_others_turn_pale() {
        let palette = [[10, 20, 30], [40, 50, 60]];
        let other = [7, 8, 9];
        let group = |structure: usize| [Some(1), Some(0), None, Some(2), Some(0)][structure];
        assert_eq!(
            paint(5, &palette, other, group, &[0, 2, 3, 4]),
            [
                [40, 50, 60, 255],
                [128, 128, 128, 44],
                [7, 8, 9, 255],
                [7, 8, 9, 255],
                [10, 20, 30, 255],
            ]
            .concat()
        );
        assert_eq!(
            paint(2, &palette, other, group, &[]),
            [128, 128, 128, 44].repeat(2)
        );
    }
}
