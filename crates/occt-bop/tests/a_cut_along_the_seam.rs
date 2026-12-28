//! A plane cuts a ball just beside its seam and its poles: along the seam within the tolerance, across it at a
//! hair's angle, or touching it in one point. Half the ball was lost, or came back, without a word: a loop
//! turned back along the edge it came by, or a section cut in two at the touch stayed open.

use std::f64::consts::PI;

use occt_bop::{Common, Cut, Fuse};
use occt_check::analyzer::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::topods::Shape;

#[test]
fn a_cut_along_the_seam() {
    let (r, a) = (10.0_f64, 24.0_f64);
    // The seam's middle is `off · (1 − k)` from the plane, the poles are `off` from it.
    for k in [0.5, 0.9999, 1. - 1e-6, 1., 1. + 1e-9, 1. + 1e-6, 1.0001, 1.5] {
        for off in [1e-6, -1e-6, 1e-5, 1e-3, -1e-3, 0.1_f64] {
            let axis = Dir::new(0.8, 0.6, 0.).unwrap();
            let axes = Ax2::new(Pnt::new(0., 0., off), axis, Dir::new(-0.6, 0.8, -k * off / r).unwrap()).unwrap();
            let ball: Shape = MakeOneAxis::sphere_axes(axes, r).solid().unwrap().clone().into_shape();
            let mut block = MakeBox::from_corners(&Pnt::new(-a / 2., -a / 2., -12.), &Pnt::new(a / 2., a / 2., 0.));
            let block: Shape = block.solid().unwrap().into();
            let above = PI * (2. * r.powi(3) / 3. + r * r * off - off.powi(3) / 3.);
            let whole = 4. / 3. * PI * r.powi(3);
            for (name, out, want) in [
                ("fuse", Fuse::new(ball.clone(), block.clone()).shape().clone(), a * a * 12. + above),
                ("cut", Cut::new(ball.clone(), block.clone()).shape().clone(), above),
                ("common", Common::new(ball.clone(), block.clone()).shape().clone(), whole - above),
            ] {
                assert!(Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap(), "{name} {k} {off}: not valid");
                let got = volume_properties_full(&out, 1e-9, false).unwrap().0.mass();
                // A tolerance's thickness over the cut.
                assert!((got - want).abs() < 1e-7 * PI * r * r, "{name} {k} {off}: {got} instead of {want}");
            }
        }
    }
}
