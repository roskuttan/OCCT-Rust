//! Countersinks and drilled holes in a thin round wall, straight or leaning, all the way round. The loop where the
//! two round surfaces meet is made of two branches which end where the loop turns back. They ended up to 6e-5
//! apart, and at some angles one half of the loop was lost: the cut took what lies before the wall as well, and
//! counted as valid.

use occt_bop::{Common, Cut};
use occt_check::analyzer::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::MakeOneAxis;
use occt_topo::topods::Shape;

const R: f64 = 91.;
const T: f64 = 1.8;
const H: f64 = 80.;

fn round(axes: Ax2, r1: f64, r2: f64, h: f64) -> Shape {
    let mut m = if r1 == r2 { MakeOneAxis::cylinder_axes(axes, r1, h) } else { MakeOneAxis::cone_axes(axes, r1, r2, h).unwrap() };
    m.solid().unwrap().clone().into_shape()
}

/// What the tool (radius `r1` at `x0`, `r2` two further out, its axis at the height `z`) shares with the wall whose
/// radius grows by `lean` for each unit of height.
fn shared(lean: f64, x0: f64, r1: f64, r2: f64, z: f64) -> f64 {
    let n = 1000;
    let (dx, mut sum) = (2. / n as f64, 0.);
    for i in 0..n {
        let x = x0 + (i as f64 + 0.5) * dx;
        let r = r1 + (r2 - r1) * (x - x0) / 2.;
        for j in 0..n {
            // y = r sin t: even steps in t.
            let t = std::f64::consts::PI * ((j as f64 + 0.5) / n as f64 - 0.5);
            let (y, half) = (r * t.sin(), r * t.cos());
            let s = x.hypot(y);
            let (mut lo, mut hi) = (z - half, z + half);
            if lean > 0. {
                (lo, hi) = (lo.max((s - R - T) / lean), hi.min((s - R) / lean));
            } else if s < R || s > R + T {
                continue;
            }
            sum += (hi - lo).max(0.) * half * std::f64::consts::PI / n as f64 * dx;
        }
    }
    sum
}

#[test]
fn a_countersink_in_a_thin_wall() {
    let up = Dir::new(0., 0., 1.).unwrap();
    for lean in [0.07, 0.] {
        let body = |r: f64| {
            let axes = Ax2::new(Pnt::new(0., 0., -H), up, Dir::new(1., 0., 0.).unwrap()).unwrap();
            round(axes, r - lean * H, r + lean * H, 2. * H)
        };
        let wall = Cut::new(body(R + T), body(R)).shape().clone();
        for (z, off, r1, r2) in [(-22., 0., 3.6, 1.6), (22., 0.3, 3.6, 1.6), (-22., 0.02, 2.5, 2.5)] {
            let x0 = R + lean * z - off;
            let want = shared(lean, x0, r1, r2, z);
            for a in (-180..180).step_by(28) {
                let (s, c) = (a as f64).to_radians().sin_cos();
                let axes = Ax2::new(Pnt::new(x0 * c, x0 * s, z), Dir::new(c, s, 0.).unwrap(), up.reversed()).unwrap();
                let out = Common::new(wall.clone(), round(axes, r1, r2, 2.)).shape().clone();
                let name = format!("lean {lean}, radius {r1} at height {z}, turned by {a}");
                assert!(Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap(), "{name}: not valid");
                let got = volume_properties_full(&out, 1e-9, false).unwrap().0.mass();
                assert!((got - want).abs() < 1e-3, "{name}: {got} instead of {want}");
            }
        }
    }
}
