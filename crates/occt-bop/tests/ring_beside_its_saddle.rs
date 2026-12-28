//! A ring cut by a flat side parallel to its axis, a hair to either side of the saddle on its inner rim. The
//! section is one loop pinched in the middle or two loops that nearly touch, never something in between.

use occt_bop::{Common, Cut, Fuse};
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop::volume_properties_eps;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Explorer, Shape, ShapeEnum};

fn volume(name: &str, s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{name}: not valid");
    volume_properties_eps(s, 1e-9, false, false).unwrap().0.mass()
}

fn faces(s: &Shape) -> usize {
    let (mut n, mut f) = (0, Explorer::find(s, ShapeEnum::Face));
    while f.more() {
        n += 1;
        f.next();
    }
    n
}

#[test]
fn a_hair_to_either_side() {
    let (major, minor) = (6., 2.);
    // Standing askew: along the axes rounding never gets in the way.
    let (at, axis, out) = (
        Pnt::new(1.7093390003891953, 0.9640503027471281, -0.20719236794968232),
        Dir::new(-0.7228725376338393, -0.1792437823271054, -0.6673282257119704).unwrap(),
        Dir::new(0.6129458644065964, -0.6121800956634369, -0.4995326793918048).unwrap(),
    );
    let frame = Ax2::new(at, axis, out).unwrap();
    let out = *frame.x_direction();
    let ring = MakeOneAxis::torus_axes(frame, major, minor).solid().unwrap().clone().into_shape();
    let whole = volume("ring", &ring);
    for beside in [0., 2e-7, 5e-7, 9e-7, 1e-6, 1e-5, 1e-3] {
        for side in [-1., 1.] {
            let from = major - minor + side * beside;
            let side_on = Ax2::new(at.translated(&Vec3::from_dir(&out).scaled(from)), out, axis).unwrap();
            let y = Vec3::from_dir(side_on.y_direction());
            let corner = side_on.location().translated(&Vec3::from_dir(&axis).scaled(-10.)).translated(&y.scaled(-10.));
            let block = MakeBox::from_axes(Ax2::new(corner, out, axis).unwrap(), 20., 20., 6.).solid().unwrap().clone().into_shape();
            let name = format!("{from:.7}");
            let both = Common::new(ring.clone(), block.clone()).shape().clone();
            let shared = volume(&name, &both);
            let rest = volume(&name, Cut::new(ring.clone(), block.clone()).shape());
            let bored = volume(&name, Cut::new(block.clone(), ring.clone()).shape());
            let joined = volume(&name, Fuse::new(ring.clone(), block.clone()).shape());
            for off in [shared + rest - whole, shared + bored - 2400., joined + shared - whole - 2400.] {
                assert!(off.abs() < 1e-6, "{name}: {off:e}");
            }
            if beside > 3e-7 && side < 0. {
                // Two flat ends, and the ring's skin in two halves along its seam.
                assert_eq!(faces(&both), 4, "{name}");
            }
        }
    }
}
