//! Geometry of the chemical-space view in plain numbers: what the canvas shows of the layout, which structure is under a pixel and which lie in a rectangle.

/// A point, horizontal then vertical, in canvas pixels or in layout units.
pub(crate) type Point = [f64; 2];

/// Distance from the centre of the layout to each of its sides. `biosynthesizer_atlas::space::Space` places the structures inside the square that spans -0.5 to 0.5 on both axes.
const HALF: f64 = 0.5;

/// Share of the shorter side of the canvas the layout fills at zoom one.
const FILL: f64 = 0.94;
/// Zoom at which the layout is half its fitted size.
const WIDEST: f64 = 0.5;
/// Zoom beyond which neighbouring structures are already far apart.
const CLOSEST: f64 = 4000.0;
/// Cells along one side of the picking grid.
const CELLS: u16 = 256;

/// What part of the layout the canvas shows.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Camera {
    centre: Point,
    zoom: f64,
}

impl Default for Camera {
    /// The whole layout, centred.
    fn default() -> Self {
        Self {
            centre: [0.0, 0.0],
            zoom: 1.0,
        }
    }
}

impl Camera {
    /// Canvas pixels per layout unit on a canvas of `size` pixels.
    fn scale(self, size: Point) -> f64 {
        (self.zoom * FILL * size[0].min(size[1])).max(f64::MIN_POSITIVE)
    }

    /// How many times larger than fitted the layout is drawn.
    pub(crate) const fn zoom(self) -> f64 {
        self.zoom
    }

    /// Pixel of the layout point `point` on a canvas of `size` pixels.
    pub(crate) fn to_screen(self, point: Point, size: Point) -> Point {
        let scale = self.scale(size);
        [0, 1].map(|axis| size[axis] / 2.0 + (point[axis] - self.centre[axis]) * scale)
    }

    /// Layout point under the pixel `pixel` of a canvas of `size` pixels.
    pub(crate) fn to_layout(self, pixel: Point, size: Point) -> Point {
        let scale = self.scale(size);
        [0, 1].map(|axis| self.centre[axis] + (pixel[axis] - size[axis] / 2.0) / scale)
    }

    /// Length in layout units of `pixels` canvas pixels.
    pub(crate) fn reach(self, pixels: f64, size: Point) -> f64 {
        pixels / self.scale(size)
    }

    /// The camera after the drawing moved by `by` pixels, its centre kept inside the layout.
    #[must_use]
    pub(crate) fn moved(self, by: Point, size: Point) -> Self {
        let scale = self.scale(size);
        Self {
            centre: [0, 1].map(|axis| (self.centre[axis] - by[axis] / scale).clamp(-HALF, HALF)),
            zoom: self.zoom,
        }
    }

    /// The camera after zooming by `factor` with the layout point under `about` kept under it, the zoom kept within its limits.
    #[must_use]
    pub(crate) fn zoomed(self, factor: f64, about: Point, size: Point) -> Self {
        let under = self.to_layout(about, size);
        let closer = Self {
            centre: self.centre,
            zoom: (self.zoom * factor).clamp(WIDEST, CLOSEST),
        };
        let drifted = closer.to_screen(under, size);
        closer.moved([about[0] - drifted[0], about[1] - drifted[1]], size)
    }

    /// Factors and offsets that take a layout point to clip space, horizontal factor, vertical factor, horizontal offset, vertical offset.
    pub(crate) fn clip(self, size: Point) -> [f64; 4] {
        let scale = self.scale(size);
        let across = 2.0 * scale / size[0].max(1.0);
        let down = -2.0 * scale / size[1].max(1.0);
        [
            across,
            down,
            -self.centre[0] * across,
            -self.centre[1] * down,
        ]
    }
}

/// The placed structures sorted into the cells of a square grid over the layout, to find those near a point without visiting all of them.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Grid {
    /// Coordinates at which a cell ends and the next begins.
    edges: Vec<f64>,
    /// Where the members of each cell begin in `members`, row by row, with one closing entry.
    starts: Vec<usize>,
    /// Structure index and position, cell by cell.
    members: Vec<(usize, Point)>,
}

impl Grid {
    /// Sorts the structures into cells, the structure index being the place in `positions`. A structure without a position is left out.
    pub(crate) fn new(positions: impl Iterator<Item = Option<[f32; 2]>>) -> Self {
        let side = usize::from(CELLS);
        let edges: Vec<f64> = (1..CELLS)
            .map(|edge| f64::from(edge) / f64::from(CELLS) - HALF)
            .collect();
        let placed: Vec<(usize, Point)> = positions
            .enumerate()
            .filter_map(|(structure, position)| Some((structure, position?.map(f64::from))))
            .collect();
        let cell =
            |point: Point| cell_along(&edges, point[1]) * side + cell_along(&edges, point[0]);
        let mut starts = vec![0; side * side + 1];
        for &(_, point) in &placed {
            starts[cell(point) + 1] += 1;
        }
        for cell in 0..side * side {
            starts[cell + 1] += starts[cell];
        }
        let mut next = starts.clone();
        let mut members = vec![(0, [0.0; 2]); placed.len()];
        for &(structure, point) in &placed {
            let slot = &mut next[cell(point)];
            members[*slot] = (structure, point);
            *slot += 1;
        }
        Self {
            edges,
            starts,
            members,
        }
    }

    /// The members of the cells that touch the rectangle from `low` to `high`.
    fn members_between(
        &self,
        low: Point,
        high: Point,
    ) -> impl Iterator<Item = (usize, Point)> + '_ {
        let side = usize::from(CELLS);
        let columns = cell_along(&self.edges, low[0])..=cell_along(&self.edges, high[0]);
        (cell_along(&self.edges, low[1])..=cell_along(&self.edges, high[1])).flat_map(move |row| {
            let first = self.starts[row * side + columns.start()];
            let last = self.starts[row * side + columns.end() + 1];
            self.members[first..last].iter().copied()
        })
    }

    /// The structure nearest to `point` within `radius` and where it lies, the lower index of two at the same distance.
    pub(crate) fn nearest(&self, point: Point, radius: f64) -> Option<(usize, Point)> {
        let low = [point[0] - radius, point[1] - radius];
        let high = [point[0] + radius, point[1] + radius];
        self.members_between(low, high)
            .map(|(structure, at)| {
                let across = at[0] - point[0];
                let down = at[1] - point[1];
                (across * across + down * down, structure, at)
            })
            .filter(|&(distance, _, _)| distance <= radius * radius)
            .min_by(|left, right| left.0.total_cmp(&right.0).then(left.1.cmp(&right.1)))
            .map(|(_, structure, at)| (structure, at))
    }

    /// The structures inside the rectangle between two opposite corners, its sides included, in ascending order.
    pub(crate) fn inside(&self, corner: Point, opposite: Point) -> Vec<usize> {
        let low = [0, 1].map(|axis| corner[axis].min(opposite[axis]));
        let high = [0, 1].map(|axis| corner[axis].max(opposite[axis]));
        let mut structures: Vec<usize> = self
            .members_between(low, high)
            .filter(|&(_, at)| {
                (low[0]..=high[0]).contains(&at[0]) && (low[1]..=high[1]).contains(&at[1])
            })
            .map(|(structure, _)| structure)
            .collect();
        structures.sort_unstable();
        structures
    }
}

/// The cell along one side that holds `coordinate`, the first or the last cell for a coordinate outside the layout.
fn cell_along(edges: &[f64], coordinate: f64) -> usize {
    edges.partition_point(|&edge| edge <= coordinate)
}

#[cfg(test)]
mod tests {
    use super::{Camera, Grid, Point};

    const CANVAS: Point = [800.0, 600.0];

    /// Checks that two points agree to a thousandth of a pixel or of a layout unit.
    fn assert_close(found: Point, expected: Point) {
        assert!(
            (found[0] - expected[0]).abs() < 1e-3 && (found[1] - expected[1]).abs() < 1e-3,
            "{found:?} is not {expected:?}"
        );
    }

    #[test]
    fn the_opening_camera_centres_the_layout_and_shows_all_of_it() {
        let camera = Camera::default();
        assert_close(camera.to_screen([0.0, 0.0], CANVAS), [400.0, 300.0]);
        assert_close(camera.to_screen([-0.5, -0.5], CANVAS), [118.0, 18.0]);
        assert_close(camera.to_screen([0.5, 0.5], CANVAS), [682.0, 582.0]);
    }

    #[test]
    fn a_pixel_goes_to_the_layout_and_back() {
        let camera = Camera::default()
            .zoomed(3.0, [200.0, 500.0], CANVAS)
            .moved([-31.0, 12.0], CANVAS);
        let point = camera.to_layout([640.0, 120.0], CANVAS);
        assert_close(camera.to_screen(point, CANVAS), [640.0, 120.0]);
        assert_close([camera.reach(564.0 * 3.0, CANVAS), 0.0], [1.0, 0.0]);
    }

    #[test]
    fn zooming_keeps_the_point_under_the_pointer_still() {
        let camera = Camera::default();
        let about = [650.0, 140.0];
        let under = camera.to_layout(about, CANVAS);
        let closer = camera.zoomed(2.5, about, CANVAS);
        assert!((closer.zoom() - 2.5).abs() < 1e-9);
        assert_close(closer.to_screen(under, CANVAS), about);
    }

    #[test]
    fn moving_shifts_every_point_by_the_same_pixels() {
        let camera = Camera::default().zoomed(4.0, [400.0, 300.0], CANVAS);
        let before = camera.to_screen([0.45, 0.55], CANVAS);
        let after = camera
            .moved([25.0, -40.0], CANVAS)
            .to_screen([0.45, 0.55], CANVAS);
        assert_close(after, [before[0] + 25.0, before[1] - 40.0]);
    }

    #[test]
    fn the_camera_stays_over_the_layout_and_within_its_zoom_limits() {
        let far = Camera::default().moved([-1.0e6, 1.0e6], CANVAS);
        assert_close(far.to_layout([400.0, 300.0], CANVAS), [0.5, -0.5]);
        let widest = Camera::default().zoomed(1.0e-9, [400.0, 300.0], CANVAS);
        assert!((widest.zoom() - 0.5).abs() < 1e-9);
        let closest = Camera::default().zoomed(1.0e9, [400.0, 300.0], CANVAS);
        assert!((closest.zoom() - 4000.0).abs() < 1e-9);
    }

    #[test]
    fn a_resized_canvas_keeps_the_centre_and_the_zoom() {
        let camera = Camera::default().zoomed(2.0, [100.0, 100.0], CANVAS);
        let centre = camera.to_layout([400.0, 300.0], CANVAS);
        assert_close(camera.to_screen(centre, [1000.0, 400.0]), [500.0, 200.0]);
        assert!((camera.zoom() - 2.0).abs() < 1e-9);
    }

    #[test]
    fn clip_space_has_the_centre_at_zero_and_the_canvas_sides_at_one() {
        let camera = Camera::default()
            .zoomed(2.0, [400.0, 300.0], CANVAS)
            .moved([37.0, -21.0], CANVAS);
        let [across, down, right, up] = camera.clip(CANVAS);
        let clip = |point: Point| [point[0] * across + right, point[1] * down + up];
        assert_close(clip(camera.to_layout([400.0, 300.0], CANVAS)), [0.0, 0.0]);
        assert_close(clip(camera.to_layout([800.0, 0.0], CANVAS)), [1.0, 1.0]);
        assert_close(clip(camera.to_layout([0.0, 600.0], CANVAS)), [-1.0, -1.0]);
    }

    fn grid() -> Grid {
        Grid::new(
            [
                Some([-0.40, -0.40]),
                Some([-0.39, -0.40]),
                None,
                Some([0.40, 0.40]),
                Some([0.0, 0.02]),
                Some([0.0, -0.02]),
                Some([0.5, -0.5]),
            ]
            .into_iter(),
        )
    }

    #[test]
    fn the_nearest_structure_is_found_within_the_radius_and_none_beyond() {
        let grid = grid();
        let nearest = |grid: &Grid, point, radius| grid.nearest(point, radius).map(|found| found.0);
        assert_eq!(nearest(&grid, [-0.396, -0.4], 0.01), Some(0));
        assert_eq!(nearest(&grid, [-0.393, -0.4], 0.01), Some(1));
        assert_eq!(nearest(&grid, [-0.3, -0.3], 0.05), None);
        assert_eq!(nearest(&grid, [0.0, 0.01], 0.3), Some(4));
        assert_eq!(nearest(&grid, [0.49, -0.49], 0.02), Some(6));
        assert_eq!(nearest(&grid, [0.3, 0.3], 5.0), Some(3));
        let pair = Grid::new([Some([0.25, 0.0]), Some([-0.25, 0.0])].into_iter());
        assert_eq!(pair.nearest([0.0, 0.0], 0.3), Some((0, [0.25, 0.0])));
    }

    #[test]
    fn a_rectangle_holds_exactly_the_structures_inside_it_whichever_corners_are_given() {
        let grid = grid();
        assert_eq!(grid.inside([-0.5, -0.5], [-0.3, -0.3]), [0, 1]);
        assert_eq!(grid.inside([0.1, 0.1], [-0.45, -0.45]), [0, 1, 4, 5]);
        assert_eq!(grid.inside([-0.395, -0.5], [0.1, 0.0]), [1, 5]);
        assert_eq!(grid.inside([-0.3, -0.3], [-0.1, -0.1]), Vec::<usize>::new());
        assert_eq!(grid.inside([-1.5, -1.5], [1.5, 1.5]), [0, 1, 3, 4, 5, 6]);
        assert_eq!(grid.inside([0.0, -0.1], [0.0, 0.1]), [4, 5]);
    }
}
