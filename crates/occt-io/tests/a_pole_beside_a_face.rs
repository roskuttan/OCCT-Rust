//! A ball whose poles and seam stand a millionth of a millimetre off a box's face, joined with the box after both have
//! been through a file: as far off as before, they do not touch the face.

use std::f64::consts::PI;

use occt_bop::Fuse;
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_io::{read_step, write_step};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::Shape;

#[test]
fn a_pole_beside_a_face() {
    let (r, a) = (10., 24.);
    let through = |s: Shape| read_step(write_step(&s, "part").unwrap().as_bytes()).unwrap().shape;
    for off in [1e-6, -1e-6, 3e-6, 1e-3] {
        let axes = Ax2::new(Pnt::new(0., 0., off), Dir::new(0.8, 0.6, 0.).unwrap(), Dir::new(-0.6, 0.8, 0.).unwrap()).unwrap();
        let ball = through(MakeOneAxis::sphere_axes(axes, r).solid().unwrap().clone().into_shape());
        let mut block = MakeBox::from_corners(&Pnt::new(-a / 2., -a / 2., -12.), &Pnt::new(a / 2., a / 2., 0.));
        let block = through(block.solid().unwrap().into());
        let out = Fuse::new(ball, block).shape().clone();
        assert!(Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap(), "{off}: not valid");
        let want = a * a * 12. + PI * (2. * r.powi(3) / 3. + r * r * off - off.powi(3) / 3.);
        let got = volume_properties_full(&out, 1e-9, false).unwrap().0.mass();
        assert!((got - want).abs() < 1e-5, "{off}: {got} instead of {want}");
    }
}
