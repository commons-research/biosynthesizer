//! Geometry of a circular dendrogram measured in SVG user units and radians.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

/// One node of the visible tree in preorder.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct LayoutNode {
    pub(crate) parent: Option<usize>,
    pub(crate) depth: usize,
    pub(crate) leaf: bool,
}

/// A point relative to the center of the drawing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Polar {
    pub(crate) angle: f64,
    pub(crate) radius: f64,
}

impl Polar {
    /// Projects the point into SVG coordinates with the origin at the center.
    pub(crate) fn cartesian(self) -> (f64, f64) {
        let (sine, cosine) = self.angle.sin_cos();
        (self.radius * cosine, self.radius * sine)
    }
}

/// An arc at the parent's radius followed by a segment at the child's angle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Link {
    parent: Polar,
    child: Polar,
}

impl Link {
    /// SVG path data for the elbow, preserving the direction and length of the arc.
    pub(crate) fn path(self) -> String {
        let (start_horizontal, start_vertical) = self.parent.cartesian();
        let (end_horizontal, end_vertical) = self.child.cartesian();
        let sweep_angle = self.child.angle - self.parent.angle;
        let radius = self.parent.radius;
        if radius == 0.0 || sweep_angle == 0.0 {
            return format!(
                "M {start_horizontal:.3} {start_vertical:.3} L {end_horizontal:.3} {end_vertical:.3}"
            );
        }
        let (elbow_horizontal, elbow_vertical) = Polar {
            angle: self.child.angle,
            radius,
        }
        .cartesian();
        let large = u8::from(sweep_angle.abs() > PI);
        let sweep = u8::from(sweep_angle > 0.0);
        format!(
            "M {start_horizontal:.3} {start_vertical:.3} A {radius:.3} {radius:.3} 0 {large} {sweep} \
             {elbow_horizontal:.3} {elbow_vertical:.3} L {end_horizontal:.3} {end_vertical:.3}"
        )
    }
}

/// Position of a node and the geometry of its incoming link.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Placement {
    pub(crate) position: Polar,
    pub(crate) link: Option<Link>,
}

/// Expresses an SVG count as a scalar within the supported atlas index range.
pub(crate) fn scalar(count: usize) -> f64 {
    f64::from(u32::try_from(count).unwrap_or(u32::MAX))
}

/// Places the leaves of a preorder tree around the circle with `gap` radians at the top.
///
/// Parents are centered between their first and last descendant leaves. Inner nodes are placed
/// by depth, scaled linearly from the center, and every leaf sits on `outer_radius` so the tips align.
pub(crate) fn layout(tree: &[LayoutNode], outer_radius: f64, gap: f64) -> Vec<Placement> {
    let leaf_count = tree.iter().filter(|node| node.leaf).count();
    let deepest = tree.iter().map(|node| node.depth).max().unwrap_or(0);
    let radius_step = outer_radius / scalar(deepest.max(1));
    let (first_angle, angle_step) = if leaf_count > 1 {
        (-FRAC_PI_2 + gap / 2.0, (TAU - gap) / scalar(leaf_count - 1))
    } else {
        (0.0, 0.0)
    };

    let mut placements = Vec::<Placement>::with_capacity(tree.len());
    let mut ancestors = Vec::<(usize, usize)>::with_capacity(deepest);
    let mut leaves_placed = 0;
    let mut last_leaf_angle = first_angle;
    for (index, node) in tree.iter().enumerate() {
        while ancestors
            .last()
            .is_some_and(|&(_, depth)| depth >= node.depth)
        {
            let (ancestor, _) = ancestors.pop().expect("an open ancestor exists");
            let angle = &mut placements[ancestor].position.angle;
            *angle = f64::midpoint(*angle, last_leaf_angle);
        }

        let angle = first_angle + angle_step * scalar(leaves_placed);
        placements.push(Placement {
            position: Polar {
                angle,
                radius: if node.leaf && node.depth > 0 {
                    outer_radius
                } else {
                    radius_step * scalar(node.depth)
                },
            },
            link: None,
        });
        if node.leaf {
            leaves_placed += 1;
            last_leaf_angle = angle;
        } else {
            ancestors.push((index, node.depth));
        }
    }
    for (ancestor, _) in ancestors {
        let angle = &mut placements[ancestor].position.angle;
        *angle = f64::midpoint(*angle, last_leaf_angle);
    }
    for (index, node) in tree.iter().enumerate() {
        if let Some(parent) = node.parent {
            let link = Link {
                parent: placements[parent].position,
                child: placements[index].position,
            };
            placements[index].link = Some(link);
        }
    }
    placements
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};

    use super::{LayoutNode, Link, Polar, layout};

    const OUTER_RADIUS: f64 = 90.0;
    const GAP: f64 = PI / 3.0;

    fn tree_node(parent: Option<usize>, depth: usize, leaf: bool) -> LayoutNode {
        LayoutNode {
            parent,
            depth,
            leaf,
        }
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < 1e-10,
            "{actual} differs from {expected}"
        );
    }

    #[test]
    fn leaves_share_the_circle_in_preorder_with_a_gap_at_the_top() {
        let nodes = [
            tree_node(None, 0, false),
            tree_node(Some(0), 1, false),
            tree_node(Some(1), 2, true),
            tree_node(Some(1), 2, true),
            tree_node(Some(0), 1, true),
        ];
        let drawing = layout(&nodes, OUTER_RADIUS, GAP);
        let [first, second, third] = [2, 3, 4].map(|index| drawing[index].position.angle);
        close(first, -PI / 3.0);
        close(second, FRAC_PI_2);
        close(third, 4.0 * PI / 3.0);
        close(TAU - (third - first), GAP);
    }

    #[test]
    fn parents_center_on_their_descendant_leaves_and_links_join_the_depth_rings() {
        let nodes = [
            tree_node(None, 0, false),
            tree_node(Some(0), 1, false),
            tree_node(Some(1), 2, true),
            tree_node(Some(1), 2, true),
            tree_node(Some(0), 1, true),
        ];
        let drawing = layout(&nodes, OUTER_RADIUS, GAP);
        let root = drawing[0].position;
        let parent = drawing[1].position;
        let child = drawing[2].position;
        close(root.angle, FRAC_PI_2);
        close(parent.angle, PI / 12.0);
        close(root.radius, 0.0);
        close(parent.radius, 45.0);
        close(child.radius, 90.0);
        let link = drawing[2].link.expect("non-root links have geometry");
        assert_eq!(link.parent, parent);
        assert_eq!(link.child, child);
    }

    #[test]
    fn one_leaf_keeps_a_finite_angle_at_every_depth() {
        let singleton = [tree_node(None, 0, true)];
        let drawing = layout(&singleton, OUTER_RADIUS, GAP);
        close(drawing[0].position.radius, 0.0);
        assert!(drawing[0].position.angle.is_finite());
        assert!(drawing[0].link.is_none());
        assert_eq!(layout(&[], OUTER_RADIUS, GAP), Vec::new());

        let chain = [
            tree_node(None, 0, false),
            tree_node(Some(0), 1, false),
            tree_node(Some(1), 2, true),
        ];
        let drawing = layout(&chain, OUTER_RADIUS, GAP);
        for node in &drawing {
            close(node.position.angle, 0.0);
        }
        close(drawing[2].position.radius, 90.0);
        assert_eq!(
            drawing[2].link.expect("leaf has a link").path(),
            "M 45.000 0.000 L 90.000 0.000"
        );
    }

    #[test]
    fn elbow_paths_flag_long_arcs_and_their_direction() {
        let parent = Polar {
            angle: 0.0,
            radius: 10.0,
        };
        let clockwise = Link {
            parent,
            child: Polar {
                angle: 3.0 * FRAC_PI_2,
                radius: 30.0,
            },
        };
        let counterclockwise = Link {
            parent,
            child: Polar {
                angle: -3.0 * FRAC_PI_2,
                radius: 30.0,
            },
        };
        for (link, sweep, elbow_vertical, end_vertical) in [
            (clockwise, "1", -10.0, -30.0),
            (counterclockwise, "0", 10.0, 30.0),
        ] {
            let path = link.path();
            let parts: Vec<_> = path.split_whitespace().collect();
            assert_eq!(
                &parts[..9],
                [
                    "M", "10.000", "0.000", "A", "10.000", "10.000", "0", "1", sweep
                ]
            );
            close(parts[9].parse().expect("elbow horizontal coordinate"), 0.0);
            close(
                parts[10].parse().expect("elbow vertical coordinate"),
                elbow_vertical,
            );
            assert_eq!(parts[11], "L");
            close(parts[12].parse().expect("end horizontal coordinate"), 0.0);
            close(
                parts[13].parse().expect("end vertical coordinate"),
                end_vertical,
            );
        }
    }
}
