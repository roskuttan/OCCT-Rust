// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Rims of a block rounded with the radius of its upright edges, so that every corner becomes an eighth of a ball.

use occt_brepadaptor::BRepAdaptorCurve;
use occt_check::Analyzer;
use occt_fillet::MakeFillet;
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};
use std::f64::consts::PI;

const SIZE: [f64; 3] = [30., 20., 10.];

/// The edges from height `lo` to height `hi`, without repeats.
fn edges(s: &Shape, lo: f64, hi: f64) -> Vec<Edge> {
    let mut found: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        let c = BRepAdaptorCurve::new(&e).unwrap();
        let (a, b) = (c.d0(c.first_parameter()).unwrap().z(), c.d0(c.last_parameter()).unwrap().z());
        let here = (a.min(b) - lo).abs() < 1e-9 && (a.max(b) - hi).abs() < 1e-9;
        if here && !found.iter().any(|f| f.as_shape().is_same(e.as_shape())) {
            found.push(e);
        }
    }
    found
}

fn rounded(s: &Shape, r: f64, edges: &[Edge]) -> Shape {
    let mut op = MakeFillet::new(s.clone());
    for e in edges {
        op.add_radius(r, e);
    }
    op.build();
    op.shape().expect("rounded").clone()
}

#[test]
fn rims_as_tight_as_the_corners() {
    let [a, b, c] = SIZE;
    for r in [0.5, 3., 4.9] {
        let block = MakeBox::new(a, b, c).solid().unwrap().into_shape();
        let upright = edges(&block, 0., c);
        assert_eq!(upright.len(), 4);
        let block = rounded(&block, r, &upright);
        let layer = (a - 2. * r) * (b - 2. * r) * r + (a + b - 4. * r) * PI * r * r / 2. + 2. / 3. * PI * r * r * r;
        for rims in [&[c][..], &[0.], &[0., c]] {
            let rim: Vec<Edge> = rims.iter().flat_map(|z| edges(&block, *z, *z)).collect();
            assert_eq!(rim.len(), 8 * rims.len());
            let s = rounded(&block, r, &rim);
            let n = rims.len() as f64;
            let volume = (a * b - (4. - PI) * r * r) * (c - n * r) + n * layer;
            assert!(Analyzer::new(&s, true).unwrap().is_valid(&s).unwrap(), "r={r}, rims {rims:?}: not valid");
            let got = brep_gprop::volume_properties(&s, false, false).unwrap().mass();
            assert!((got - volume).abs() < 1e-6 * volume, "r={r}, rims {rims:?}: volume {got}, not {volume}");
        }
    }
}
