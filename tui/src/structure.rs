//! Drawing two backbone traces in a terminal.
//!
//! A protein is three-dimensional and a terminal is a grid of characters, so this projects the
//! alpha-carbon trace onto the screen and draws it with braille dots, which give a 2x4 subgrid
//! inside every cell. Both traces arrive already superposed, so what is drawn is the comparison
//! itself: where the candidate follows the native and where it departs.
//!
//! Depth is dropped rather than faked. There is no perspective and no shading, because at this
//! resolution either would read as noise; rotation is what conveys the third dimension, so the
//! view can be turned.

use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Default)]
pub struct View {
    /// Rotation about the vertical screen axis, radians.
    pub yaw: f64,
    /// Rotation about the horizontal screen axis, radians.
    pub pitch: f64,
    pub spinning: bool,
}

impl View {
    pub fn turn(&mut self, yaw: f64, pitch: f64) {
        self.yaw = (self.yaw + yaw).rem_euclid(2.0 * PI);
        // Clamped rather than wrapped: past vertical the structure appears upside down, which
        // reads as a different molecule rather than the same one from above.
        self.pitch = (self.pitch + pitch).clamp(-PI / 2.0, PI / 2.0);
    }

    pub fn step(&mut self) {
        if self.spinning {
            self.turn(0.04, 0.0);
        }
    }
}

/// Rotate a point and drop its depth.
fn project(point: [f64; 3], view: &View) -> (f64, f64) {
    let (sy, cy) = view.yaw.sin_cos();
    let (sp, cp) = view.pitch.sin_cos();
    let [x, y, z] = point;
    let x1 = x * cy + z * sy;
    let z1 = -x * sy + z * cy;
    let y1 = y * cp - z1 * sp;
    (x1, y1)
}

/// The two traces projected into one frame, plus the bounds that hold both.
///
/// Both are scaled by the same factor and centred on the same point, because scaling them
/// separately would hide exactly the difference the picture exists to show: a candidate that is
/// too compact or too extended would be drawn the same size as the native.
pub struct Projection {
    pub native: Vec<(f64, f64)>,
    pub candidate: Vec<(f64, f64)>,
    /// Half-extents of everything drawn, each axis measured on its own.
    pub span: (f64, f64),
}

impl Projection {
    /// The data window to draw into an area of `pixels_x` by `pixels_y` dots.
    ///
    /// One scale serves both axes, chosen by whichever runs out of room first, so the molecule
    /// is drawn in proportion and still fills the space it has. Scaling each axis to its own
    /// extent would fit the area perfectly and show a different shape at every rotation.
    pub fn window(&self, pixels_x: f64, pixels_y: f64) -> (f64, f64, f64, f64) {
        let (span_x, span_y) = self.span;
        if pixels_x <= 0.0 || pixels_y <= 0.0 {
            return (-1.0, 1.0, -1.0, 1.0);
        }
        let scale = (span_x / pixels_x).max(span_y / pixels_y).max(f64::EPSILON);
        let (half_x, half_y) = (scale * pixels_x, scale * pixels_y);
        (-half_x, half_x, -half_y, half_y)
    }
}

pub fn project_pair(native: &[[f64; 3]], candidate: &[[f64; 3]], view: &View) -> Projection {
    let mut native: Vec<_> = native.iter().map(|p| project(*p, view)).collect();
    let mut candidate: Vec<_> = candidate.iter().map(|p| project(*p, view)).collect();

    // Centre on the middle of what is drawn, not on the centre of mass. A fold whose mass sits
    // to one side would otherwise be pinned against one edge with empty space at the other.
    let (mut min_x, mut max_x) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut min_y, mut max_y) = (f64::INFINITY, f64::NEG_INFINITY);
    for &(x, y) in native.iter().chain(candidate.iter()) {
        min_x = min_x.min(x);
        max_x = max_x.max(x);
        min_y = min_y.min(y);
        max_y = max_y.max(y);
    }
    if !min_x.is_finite() {
        return Projection {
            native,
            candidate,
            span: (1.0, 1.0),
        };
    }
    let (mid_x, mid_y) = ((min_x + max_x) / 2.0, (min_y + max_y) / 2.0);
    for point in native.iter_mut().chain(candidate.iter_mut()) {
        point.0 -= mid_x;
        point.1 -= mid_y;
    }
    // A little air, so the extreme residue is not drawn on the border.
    Projection {
        native,
        candidate,
        span: (
            ((max_x - min_x) / 2.0).max(f64::EPSILON) * 1.05,
            ((max_y - min_y) / 2.0).max(f64::EPSILON) * 1.05,
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn helix(n: usize, radius: f64) -> Vec<[f64; 3]> {
        (0..n)
            .map(|i| {
                let t = i as f64 * 1.75;
                [radius * t.cos(), radius * t.sin(), i as f64 * 1.5]
            })
            .collect()
    }

    #[test]
    fn a_quarter_turn_swaps_the_axes_it_should() {
        let view = View {
            yaw: PI / 2.0,
            pitch: 0.0,
            spinning: false,
        };
        // Looking from the side, what was depth becomes width.
        let (x, y) = project([0.0, 0.0, 1.0], &view);
        assert!((x - 1.0).abs() < 1e-9, "depth should have become width");
        assert!(y.abs() < 1e-9);
    }

    #[test]
    fn pitch_stops_at_vertical_instead_of_turning_the_molecule_over() {
        let mut view = View::default();
        for _ in 0..100 {
            view.turn(0.0, 0.2);
        }
        assert!((view.pitch - PI / 2.0).abs() < 1e-9);
        for _ in 0..200 {
            view.turn(0.0, -0.2);
        }
        assert!((view.pitch + PI / 2.0).abs() < 1e-9);
    }

    #[test]
    fn yaw_wraps_rather_than_growing_without_bound() {
        let mut view = View::default();
        for _ in 0..1000 {
            view.turn(0.5, 0.0);
        }
        assert!(view.yaw >= 0.0 && view.yaw < 2.0 * PI);
    }

    #[test]
    fn both_traces_share_one_scale_so_a_size_difference_still_shows() {
        let native = helix(20, 5.0);
        let shrunken: Vec<[f64; 3]> = native
            .iter()
            .map(|p| [p[0] * 0.5, p[1] * 0.5, p[2] * 0.5])
            .collect();
        let projection = project_pair(&native, &shrunken, &View::default());

        let extent = |points: &[(f64, f64)]| {
            points.iter().fold(0.0_f64, |acc, &(x, y)| {
                acc.max(x.abs()).max(y.abs())
            })
        };
        let native_extent = extent(&projection.native);
        let candidate_extent = extent(&projection.candidate);
        assert!(
            candidate_extent < native_extent * 0.8,
            "a compact candidate must be drawn smaller, not rescaled to fit"
        );
    }

    #[test]
    fn an_empty_trace_yields_usable_bounds_rather_than_a_degenerate_frame() {
        let projection = project_pair(&[], &[], &View::default());
        let (x0, x1, y0, y1) = projection.window(100.0, 60.0);
        assert!(x1 > x0 && y1 > y0, "a canvas needs a non-empty window");
    }

    #[test]
    fn one_scale_serves_both_axes_so_rotation_does_not_reshape_the_molecule() {
        // A trace twice as wide as it is tall, drawn into a square dot grid.
        let points = vec![[-20.0, -10.0, 0.0], [20.0, 10.0, 0.0]];
        let projection = project_pair(&points, &[], &View::default());
        let (x0, x1, y0, y1) = projection.window(100.0, 100.0);
        assert!(
            ((x1 - x0) - (y1 - y0)).abs() < 1e-9,
            "equal pixel counts must give an equal data window"
        );
        // And the wider axis is the one that fills its half of the window.
        assert!((20.0..22.0).contains(&x1), "width should bind, got {x1}");
    }

    #[test]
    fn a_lopsided_fold_is_centred_on_what_is_drawn() {
        // Most residues bunched at one end, one reaching far out: the centre of mass is nowhere
        // near the middle of the picture.
        let mut points = vec![[0.0, 0.0, 0.0]; 19];
        points.push([100.0, 0.0, 0.0]);
        let projection = project_pair(&points, &[], &View::default());
        let xs: Vec<f64> = projection.native.iter().map(|p| p.0).collect();
        let (lo, hi) = (
            xs.iter().cloned().fold(f64::INFINITY, f64::min),
            xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        );
        assert!(
            (lo + hi).abs() < 1e-9,
            "the drawn extent should straddle zero, got {lo}..{hi}"
        );
    }

    #[test]
    fn a_non_square_grid_gets_a_window_in_the_same_proportion() {
        let points = vec![[-10.0, -10.0, 0.0], [10.0, 10.0, 0.0]];
        let projection = project_pair(&points, &[], &View::default());
        let (x0, x1, y0, y1) = projection.window(200.0, 50.0);
        let ratio = (x1 - x0) / (y1 - y0);
        assert!((ratio - 4.0).abs() < 1e-9, "expected 4:1, got {ratio}");
    }

    #[test]
    fn spinning_only_moves_the_view_when_it_is_on() {
        let mut still = View::default();
        still.step();
        assert_eq!(still.yaw, 0.0);

        let mut spinning = View {
            spinning: true,
            ..View::default()
        };
        spinning.step();
        assert!(spinning.yaw > 0.0);
    }
}
