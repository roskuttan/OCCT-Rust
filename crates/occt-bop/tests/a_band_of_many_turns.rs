//! The land of a thread: one face that goes round its cylinder several times. A block cuts it on every turn, and
//! each piece of the cut has to be drawn on the turn it lies on.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::analyzer::Analyzer;
use occt_geom::geom2d::{Curve2d, Line2d};
use occt_geom::{CylindricalSurface, HSurface, Surface};
use occt_gp::{Ax3, Dir, Dir2d, Pnt, Pnt2d};
use occt_gprop::brep_gprop::surface_properties;
use occt_prim::api::MakeBox;
use occt_topo::topods::Shape;
use occt_topo::{Builder, Vertex};

const R: f64 = 5.;
const PITCH: f64 = 2.;
const WIDE: f64 = 1.2;

fn band(turns: f64) -> Shape {
    let axes = Ax3::new(Pnt::new(0., 0., 0.), Dir::new(0., 0., 1.).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap();
    let s: HSurface = Arc::new(Surface::Cylinder(CylindricalSurface::new(axes, R).unwrap()));
    let end = turns * TAU;
    let corners = [(0., 0.), (end, turns * PITCH), (end, turns * PITCH + WIDE), (0., WIDE)];
    let v: Vec<Vertex> = corners
        .iter()
        .map(|&(u, z): &(f64, f64)| Builder.make_vertex(&Pnt::new(R * u.cos(), R * u.sin(), z), 1e-7))
        .collect();
    let mut w = MakeWire::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let way = Dir2d::new(b.0 - a.0, b.1 - a.1).unwrap();
        let c = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(a.0, a.1), way)));
        let long = (b.0 - a.0).hypot(b.1 - a.1);
        let mut e = MakeEdge::pcurve_vertices_params(&c, &s, &v[i], &v[(i + 1) % 4], 0., long).unwrap();
        w.add_edge(e.edge().unwrap()).unwrap();
    }
    let f = MakeFace::surface_wire(&s, w.wire().unwrap(), true).unwrap().face_result().unwrap().clone().into_shape();
    occt_brepbuilder2::brep_lib::build_curves3d(&f, 1e-7, occt_geom::Shape::C1, 14, 200).unwrap();
    f
}

#[test]
fn a_band_of_many_turns() {
    for turns in [2.6, 4.3, 7.] {
        let band = band(turns);
        let whole = turns * TAU * WIDE * R;
        for (name, lo, hi) in [
            ("a flat end", [-9., -9., -1.], [9., 9., 3.3]),
            ("a middle piece", [-9., -9., 2.1], [9., 9., 4.7]),
            ("one side", [1.3, -9., -1.], [9., 9., 30.]),
            ("a slot", [-1., -9., 0.5], [1., 9., 4.1]),
        ] {
            let block: Shape = MakeBox::from_corners(&Pnt::new(lo[0], lo[1], lo[2]), &Pnt::new(hi[0], hi[1], hi[2])).solid().unwrap().into();
            let n = 200_000;
            let mut want = 0.;
            for i in 0..n {
                let u = (i as f64 + 0.5) / n as f64 * turns * TAU;
                let (x, y, z) = (R * u.cos(), R * u.sin(), u / TAU * PITCH);
                if x > lo[0] && x < hi[0] && y > lo[1] && y < hi[1] {
                    want += ((z + WIDE).min(hi[2]) - z.max(lo[2])).max(0.) * R * turns * TAU / n as f64;
                }
            }
            for (out, want) in [(Common::new(band.clone(), block.clone()).shape().clone(), want), (Cut::new(band.clone(), block).shape().clone(), whole - want)] {
                assert!(Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap(), "{name}, {turns} turns: not valid");
                let got = surface_properties(&out, false).unwrap().mass();
                assert!((got - want).abs() < 2e-3, "{name}, {turns} turns: {got} instead of {want}");
            }
        }
    }
}
