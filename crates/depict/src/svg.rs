use core::fmt::{Arguments, Write as _};

use crate::{Atom, Bond, BondOrder, Depiction, Point, RingSide, StereoStyle};

const VIEW_MARGIN: f64 = 0.45;
const BOND_WIDTH: f64 = 0.043;
const BOND_OFFSET: f64 = 0.15;
const INNER_LINE_TRIM: f64 = 0.13;
const AROMATIC_DASH: f64 = 0.13;
const AROMATIC_GAP: f64 = 0.09;
const WEDGE_HALF_WIDTH: f64 = 0.13;
const HASH_COUNT: u8 = 6;
const HALO_WIDTH: f64 = 0.44;
const HALO_RADIUS: f64 = HALO_WIDTH / 2.0;
const HALO_OPACITY: f64 = 0.26;
const LABEL_SIZE: f64 = 0.36;
const LABEL_ADVANCE: f64 = LABEL_SIZE * 0.61;
const SCRIPT_SCALE: f64 = 0.7;
const LABEL_PADDING: f64 = 0.055;
const LABEL_HALF_HEIGHT: f64 = 0.26;

/// Atoms sharing a halo and an optional label for a caller's tooltip.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HighlightGroup<'group> {
    /// Atom indices in the depiction. Duplicate and out-of-range indices are ignored.
    pub atoms: &'group [usize],
    /// CSS class added after `halo` on each stroke and disc.
    pub class: &'group str,
    /// Text for the caller to display outside the drawing.
    pub label: Option<&'group str>,
}

/// Returns the mean position of the group's distinct atoms.
///
/// Returns `None` if the group contains no atom in the depiction.
#[must_use]
pub fn centroid(depiction: &Depiction, group: &HighlightGroup<'_>) -> Option<Point> {
    let mut center = Point::default();
    let mut count = 0.0;
    for (_, atom) in group_atoms(depiction, group) {
        center.x += atom.position.x;
        center.y += atom.position.y;
        count += 1.0;
    }
    (count > 0.0).then(|| Point {
        x: center.x / count,
        y: center.y / count,
    })
}

/// Renders an SVG sized by its `viewBox` with halos below the skeleton.
///
/// The page can set the `--depict-background` CSS variable to its drawing
/// background and set the `color` of each highlight class.
#[must_use]
pub fn render_svg(depiction: &Depiction, groups: &[HighlightGroup<'_>]) -> String {
    let [left, top, width, height] = view_box(depiction);
    let mut svg = String::new();
    emit(
        &mut svg,
        format_args!(
            r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{left:.4} {top:.4} {width:.4} {height:.4}">"#
        ),
    );
    for group in groups {
        halos(&mut svg, depiction, group);
    }
    emit(
        &mut svg,
        format_args!(
            r#"<g stroke-width="{BOND_WIDTH}" stroke-linecap="round" pointer-events="none">"#
        ),
    );
    for bond in depiction.bonds() {
        skeleton_bond(&mut svg, depiction, *bond);
    }
    svg.push_str("</g>");
    for atom in depiction.atoms().iter().filter(|atom| atom.draw_label) {
        Label::new(atom).write(&mut svg, atom);
    }
    svg.push_str("</svg>");
    svg
}

fn group_atoms<'draw>(
    depiction: &'draw Depiction,
    group: &'draw HighlightGroup<'_>,
) -> impl Iterator<Item = (usize, &'draw Atom)> {
    depiction
        .atoms()
        .iter()
        .enumerate()
        .filter(|(index, _)| group.atoms.contains(index))
}

fn view_box(depiction: &Depiction) -> [f64; 4] {
    let mut left = f64::INFINITY;
    let mut top = f64::INFINITY;
    let mut right = f64::NEG_INFINITY;
    let mut bottom = f64::NEG_INFINITY;
    for atom in depiction.atoms() {
        let Point { x, y } = atom.position;
        let (atom_left, atom_right, half_height) = if atom.draw_label {
            let label = Label::new(atom);
            (
                label.start - LABEL_PADDING,
                label.start + label.width + LABEL_PADDING,
                LABEL_HALF_HEIGHT,
            )
        } else {
            (x, x, 0.0)
        };
        left = left.min(atom_left);
        right = right.max(atom_right);
        top = top.min(y - half_height);
        bottom = bottom.max(y + half_height);
    }
    [
        left - VIEW_MARGIN,
        top - VIEW_MARGIN,
        right - left + 2.0 * VIEW_MARGIN,
        bottom - top + 2.0 * VIEW_MARGIN,
    ]
}

fn halos(svg: &mut String, depiction: &Depiction, group: &HighlightGroup<'_>) {
    emit(
        svg,
        format_args!(
            r#"<g opacity="{HALO_OPACITY}" stroke-width="{HALO_WIDTH}" stroke-linecap="round">"#
        ),
    );
    for bond in depiction
        .bonds()
        .iter()
        .filter(|bond| bond.atoms.iter().all(|atom| group.atoms.contains(atom)))
    {
        let [start, end] = bond.atoms.map(|index| depiction.atoms()[index].position);
        svg.push_str(r#"<line class="halo "#);
        escape_xml(svg, group.class);
        emit(
            svg,
            format_args!(
                r#"" stroke="currentColor" pointer-events="none" x1="{:.4}" y1="{:.4}" x2="{:.4}" y2="{:.4}"/>"#,
                start.x, start.y, end.x, end.y
            ),
        );
    }
    for (index, atom) in group_atoms(depiction, group) {
        svg.push_str(r#"<circle class="halo "#);
        escape_xml(svg, group.class);
        emit(
            svg,
            format_args!(
                r#"" fill="currentColor" cx="{:.4}" cy="{:.4}" r="{HALO_RADIUS}" data-atom="{index}"/>"#,
                atom.position.x, atom.position.y
            ),
        );
    }
    svg.push_str("</g>");
}

/// Escapes attribute text and omits characters outside the XML 1.0 text range.
fn escape_xml(svg: &mut String, text: &str) {
    for character in text.chars() {
        match character {
            '&' => svg.push_str("&amp;"),
            '<' => svg.push_str("&lt;"),
            '>' => svg.push_str("&gt;"),
            '"' => svg.push_str("&quot;"),
            '\t' => svg.push_str("&#9;"),
            '\n' => svg.push_str("&#10;"),
            '\r' => svg.push_str("&#13;"),
            '\u{20}'..='\u{d7ff}' | '\u{e000}'..='\u{fffd}' | '\u{10000}'..='\u{10ffff}' => {
                svg.push(character);
            }
            _ => (),
        }
    }
}

fn skeleton_bond(svg: &mut String, depiction: &Depiction, bond: Bond) {
    let [start, end] = bond.atoms.map(|index| depiction.atoms()[index].position);
    let horizontal = end.x - start.x;
    let vertical = end.y - start.y;
    let length = horizontal.hypot(vertical);
    if length == 0.0 || (bond.order == BondOrder::Single && bond.stereo.is_none()) {
        line(svg, start, end, false);
        return;
    }
    let tangent = Point {
        x: horizontal / length,
        y: vertical / length,
    };
    let normal = Point {
        x: -tangent.y,
        y: tangent.x,
    };
    match bond.order {
        BondOrder::Single => {
            if let Some(stereo) = bond.stereo {
                let center = match stereo {
                    StereoStyle::Wedge { center } | StereoStyle::Hash { center } => center,
                };
                let (narrow, wide) = if center == bond.atoms[0] {
                    (start, end)
                } else {
                    (end, start)
                };
                wedge(
                    svg,
                    narrow,
                    wide,
                    normal,
                    matches!(stereo, StereoStyle::Hash { .. }),
                );
            }
        }
        BondOrder::Double if bond.ring_side.is_none() => {
            for offset in [-BOND_OFFSET / 2.0, BOND_OFFSET / 2.0] {
                line(
                    svg,
                    translated(start, normal, offset),
                    translated(end, normal, offset),
                    false,
                );
            }
        }
        BondOrder::Triple => {
            for offset in [-BOND_OFFSET, 0.0, BOND_OFFSET] {
                line(
                    svg,
                    translated(start, normal, offset),
                    translated(end, normal, offset),
                    false,
                );
            }
        }
        BondOrder::Double | BondOrder::Aromatic => {
            line(svg, start, end, false);
            let offset = if bond.ring_side == Some(RingSide::Negative) {
                -BOND_OFFSET
            } else {
                BOND_OFFSET
            };
            let trim = INNER_LINE_TRIM.min(length / 4.0);
            let inside_start = translated(translated(start, normal, offset), tangent, trim);
            let inside_end = translated(translated(end, normal, offset), tangent, -trim);
            line(
                svg,
                inside_start,
                inside_end,
                bond.order == BondOrder::Aromatic,
            );
        }
    }
}

fn translated(position: Point, direction: Point, distance: f64) -> Point {
    Point {
        x: direction.x.mul_add(distance, position.x),
        y: direction.y.mul_add(distance, position.y),
    }
}

fn line(svg: &mut String, start: Point, end: Point, dashed: bool) {
    emit(
        svg,
        format_args!(
            r#"<line class="bond" stroke="currentColor" x1="{:.4}" y1="{:.4}" x2="{:.4}" y2="{:.4}""#,
            start.x, start.y, end.x, end.y
        ),
    );
    if dashed {
        emit(
            svg,
            format_args!(r#" stroke-dasharray="{AROMATIC_DASH} {AROMATIC_GAP}""#),
        );
    }
    svg.push_str("/>");
}

fn wedge(svg: &mut String, narrow: Point, wide: Point, normal: Point, hashed: bool) {
    if hashed {
        let offset = Point {
            x: wide.x - narrow.x,
            y: wide.y - narrow.y,
        };
        for index in 1..=HASH_COUNT {
            let fraction = f64::from(index) / f64::from(HASH_COUNT + 1);
            let center = translated(narrow, offset, fraction);
            let width = WEDGE_HALF_WIDTH * fraction;
            line(
                svg,
                translated(center, normal, -width),
                translated(center, normal, width),
                false,
            );
        }
    } else {
        let left = translated(wide, normal, -WEDGE_HALF_WIDTH);
        let right = translated(wide, normal, WEDGE_HALF_WIDTH);
        emit(
            svg,
            format_args!(
                r#"<polygon class="bond" fill="currentColor" points="{:.4},{:.4} {:.4},{:.4} {:.4},{:.4}"/>"#,
                narrow.x, narrow.y, left.x, left.y, right.x, right.y
            ),
        );
    }
}

struct Label {
    start: f64,
    width: f64,
    hydrogens: u16,
}

impl Label {
    fn new(atom: &Atom) -> Self {
        let hydrogens = u16::from(atom.implicit_hydrogens) + u16::from(atom.bracket_hydrogens);
        let hydrogen_width = if hydrogens == 0 {
            0.0
        } else {
            LABEL_ADVANCE + script_width(hydrogens)
        };
        let element_width = if atom.element.len() == 1 {
            LABEL_ADVANCE
        } else {
            2.0 * LABEL_ADVANCE
        };
        let charge_width = if atom.formal_charge == 0 {
            0.0
        } else {
            LABEL_ADVANCE * SCRIPT_SCALE
                + script_width(u16::from(atom.formal_charge.unsigned_abs()))
        };
        let isotope_width = atom.isotope.map_or(0.0, script_digits_width);
        let left_hydrogen_width = if atom.hydrogen_left {
            hydrogen_width
        } else {
            0.0
        };
        Self {
            start: atom.position.x - element_width / 2.0 - isotope_width - left_hydrogen_width,
            width: hydrogen_width + element_width + isotope_width + charge_width,
            hydrogens,
        }
    }

    fn write(&self, svg: &mut String, atom: &Atom) {
        let y = atom.position.y;
        let left = self.start - LABEL_PADDING;
        let top = y - LABEL_HALF_HEIGHT;
        let width = self.width + 2.0 * LABEL_PADDING;
        let height = 2.0 * LABEL_HALF_HEIGHT;
        let script_size = LABEL_SIZE * SCRIPT_SCALE;
        emit(
            svg,
            format_args!(
                r#"<rect class="atom-knockout" x="{left:.4}" y="{top:.4}" width="{width:.4}" height="{height:.4}" rx="{LABEL_PADDING}" fill="var(--depict-background, Canvas)" pointer-events="none"/><text class="atom-label" x="{:.4}" y="{y:.4}" dominant-baseline="central" font-family="monospace" font-size="{LABEL_SIZE}" fill="currentColor" pointer-events="none">"#,
                self.start
            ),
        );
        if atom.hydrogen_left {
            self.write_hydrogens(svg, script_size);
        }
        if let Some(isotope) = atom.isotope {
            emit(
                svg,
                format_args!(
                    r#"<tspan baseline-shift="super" font-size="{script_size}">{isotope}</tspan>"#
                ),
            );
        }
        svg.push_str(atom.element);
        if !atom.hydrogen_left {
            self.write_hydrogens(svg, script_size);
        }
        if atom.formal_charge != 0 {
            emit(
                svg,
                format_args!(r#"<tspan baseline-shift="super" font-size="{script_size}">"#),
            );
            let magnitude = atom.formal_charge.unsigned_abs();
            if magnitude > 1 {
                emit(svg, format_args!("{magnitude}"));
            }
            svg.push(if atom.formal_charge > 0 { '+' } else { '−' });
            svg.push_str("</tspan>");
        }
        svg.push_str("</text>");
    }

    fn write_hydrogens(&self, svg: &mut String, script_size: f64) {
        if self.hydrogens > 0 {
            svg.push('H');
            if self.hydrogens > 1 {
                emit(
                    svg,
                    format_args!(
                        r#"<tspan baseline-shift="sub" font-size="{script_size}">{}</tspan>"#,
                        self.hydrogens
                    ),
                );
            }
        }
    }
}

fn script_width(number: u16) -> f64 {
    if number > 1 {
        script_digits_width(number)
    } else {
        0.0
    }
}

fn script_digits_width(number: u16) -> f64 {
    LABEL_ADVANCE * SCRIPT_SCALE * f64::from(number.checked_ilog10().unwrap_or(0) + 1)
}

fn emit(svg: &mut String, arguments: Arguments<'_>) {
    svg.write_fmt(arguments)
        .expect("writing to a String cannot fail");
}
