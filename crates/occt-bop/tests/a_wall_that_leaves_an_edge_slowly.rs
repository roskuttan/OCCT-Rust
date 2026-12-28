//! A round wall touches the end circle of a chamfered rod and leaves it by a few 1e-6 only, all the way round. The
//! contact is an arc of millimetres, no point: a vertex took all of it in (tolerance 1.3 at a thread's end), and
//! the piece beside it stayed on. The body counted as valid. The seams of the wall and of the chamfer also cross the
//! section a few 1e-6 apart, and the short piece between them has to stay, or the faces are not split at all.

use occt_bop::{Common, Cut};
use occt_check::analyzer::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::MakeOneAxis;
use occt_topo::topods::Shape;
use occt_topo::{Explorer, ShapeEnum, Vertex};

fn at(x: f64, y: f64, z: f64) -> Ax2 {
    Ax2::new(Pnt::new(x, y, z), Dir::new(0., 0., 1.).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap()
}

fn loosest(s: &Shape) -> f64 {
    let mut ex = Explorer::find(s, ShapeEnum::Vertex);
    let mut out = 0f64;
    while ex.more() {
        out = out.max(occt_topo::brep::tool::tolerance_vertex(&Vertex::from_shape_unchecked(ex.current().clone())));
        ex.next();
    }
    out
}

#[test]
fn a_wall_that_leaves_an_edge_slowly() {
    // The chamfer goes from 8 to 6.8 over the last 1.2 of the rod.
    let (big, small, end) = (8., 6.8, 25.);
    let mut bad = vec![];
    for off in [5e-6, 1e-5, 2e-5, 1e-4, 1e-3_f64] {
        for turn in [0., 0.5, 1., 1.7, 2.5, 3.5, 4.4, 5.9_f64] {
            let rod: Shape = MakeOneAxis::cylinder(big, end - 1.2).solid().unwrap().clone().into_shape();
            let tip: Shape = MakeOneAxis::cone_axes(at(0., 0., end - 1.2), big, small, 1.2).unwrap().solid().unwrap().clone().into_shape();
            let rod = occt_bop::Fuse::new(rod, tip).shape().clone();
            let core: Shape = MakeOneAxis::cylinder_axes(at(off * turn.cos(), off * turn.sin(), -1.), small + off, end + 2.).solid().unwrap().clone().into_shape();
            let pi = std::f64::consts::PI;
            let whole = pi * (big * big * (end - 1.2) + 1.2 / 3. * (big * big + big * small + small * small));
            let inner = pi * small * small * end;
            for (name, out, want) in [("common", Common::new(rod.clone(), core.clone()).shape().clone(), inner), ("cut", Cut::new(rod, core).shape().clone(), whole - inner)] {
                let valid = Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap();
                let got = volume_properties_full(&out, 1e-9, false).unwrap().0.mass();
                if !valid || (got - want).abs() > 2. * pi * small * end * off + 1e-3 || loosest(&out) > 0.01 {
                    bad.push(format!("{name}, {off:e} off towards {turn}: {got} instead of {want}, valid {valid}, vertex tolerance {:e}", loosest(&out)));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}\n{}", bad.len(), bad.join("\n"));
}
