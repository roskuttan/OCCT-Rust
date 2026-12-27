// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Rounds along whole circles beside spheres and toruses, against volumes integrated from the exact profiles.

use occt_bop::{Common, Cut, Fuse};
use occt_brepadaptor::BRepAdaptorCurve;
use occt_check::Analyzer;
use occt_fillet::MakeFillet;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, MapOfShape, Shape, ShapeEnum};
use std::f64::consts::PI;

fn explore(s: &Shape, t: ShapeEnum) -> Vec<Shape> {
    let mut found = Vec::new();
    let mut ex = Explorer::find(s, t);
    while ex.more() {
        found.push(ex.current().clone());
        ex.next();
    }
    found
}

fn at(z: f64) -> Ax2 {
    Ax2::from_pnt_dir(Pnt::new(0., 0., z), Dir::DZ)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    let [lo, hi] = [lo, hi].map(|p| Pnt::new(p[0], p[1], p[2]));
    MakeBox::from_corners(&lo, &hi).solid().unwrap().into_shape()
}

fn cylinder(z: f64, r: f64, h: f64) -> Shape {
    MakeOneAxis::cylinder_axes(at(z), r, h).solid().unwrap().into_shape()
}

fn ball(z: f64, r: f64) -> Shape {
    MakeOneAxis::sphere_center(Pnt::new(0., 0., z), r).solid().unwrap().into_shape()
}

fn ring(r1: f64, r2: f64) -> Shape {
    MakeOneAxis::torus_axes(at(0.), r1, r2).solid().unwrap().into_shape()
}

fn cut(a: &Shape, b: &Shape) -> Shape {
    let mut op = Cut::new(a.clone(), b.clone());
    op.build();
    assert!(op.is_done());
    op.shape().clone()
}

fn fuse(a: &Shape, b: &Shape) -> Shape {
    let mut op = Fuse::new(a.clone(), b.clone());
    op.build();
    assert!(op.is_done());
    op.shape().clone()
}

fn common(a: &Shape, b: &Shape) -> Shape {
    let mut op = Common::new(a.clone(), b.clone());
    op.build();
    assert!(op.is_done());
    op.shape().clone()
}

/// Asserts that `s` is valid, with the given volume and number of faces.
#[track_caller]
fn check(s: &Shape, volume: f64, faces: usize) {
    assert!(Analyzer::new(s, true).unwrap().is_valid(s).unwrap(), "not valid");
    let v = brep_gprop::volume_properties(s, false, false).unwrap().mass();
    assert!((v - volume).abs() < 1e-6 * volume, "volume {v}, not {volume}");
    assert_eq!(explore(s, ShapeEnum::Face).len(), faces, "faces");
}

/// `s` with the edges rounded that have a middle point at the height `z` and one of the distances `rho` from the
/// z axis.
fn rounded(s: &Shape, r: f64, z: f64, rho: &[f64]) -> Shape {
    let mut op = MakeFillet::new(s.clone());
    let mut seen = MapOfShape::new();
    for e in explore(s, ShapeEnum::Edge) {
        let edge = Edge::try_from(e.clone()).unwrap();
        if bt::degenerated(&edge) || !seen.add(&e) {
            continue;
        }
        let c = BRepAdaptorCurve::new(&edge).unwrap();
        let m = c.d0((c.first_parameter() + c.last_parameter()) / 2.).unwrap();
        if (m.z() - z).abs() < 1e-7 && rho.iter().any(|r| (m.x().hypot(m.y()) - r).abs() < 1e-7) {
            op.add_radius(r, &edge);
        }
    }
    op.build();
    assert!(op.is_done(), "{:?}", op.last_error());
    op.shape().unwrap().clone()
}

/// Simpson's rule.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n).map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4. } else { 2. }).sum();
    (f(a) + inner + f(b)) * h / 3.
}

/// The integral over the height of `g` of the half-width of a half disc of radius `big` whose corners are rounded
/// to the radius `r`.
fn over_rounded_half_disc(big: f64, r: f64, g: impl Fn(f64) -> f64) -> f64 {
    let center = ((big - r).powi(2) - r * r).sqrt();
    let contact = r * big / (big - r);
    let round = |t: f64| g(center + r * t.sin()) * r * t.sin();
    // Both heights by an angle, so that nothing has a vertical tangent.
    let disc = |t: f64| g(big * t.cos()) * big * t.cos();
    integral(round, 0., (1. - contact / r).acos()) + integral(disc, (contact / big).asin(), PI / 2.)
}

#[test]
fn rim_of_a_hemisphere() {
    let s = cut(&ball(0., 5.), &block([-6., -6., -6.], [6., 6., 0.]));
    check(&rounded(&s, 1., 0., &[5.]), over_rounded_half_disc(5., 1., |x| PI * x * x), 3);
}

#[test]
fn rims_of_a_half_torus() {
    let s = common(&ring(6., 2.), &block([-10., -10., 0.], [10., 10., 5.]));
    let both = over_rounded_half_disc(2., 0.5, |x| 24. * PI * x);
    check(&rounded(&s, 0.5, 0., &[4., 8.]), both, 4);
}

/// A round that fills: the angle between a plate and the ball on it.
#[test]
fn root_of_a_ball_on_a_plate() {
    let s = fuse(&cylinder(-2., 6., 2.), &cut(&ball(3., 4.), &block([-9., -9., -9.], [9., 9., 0.])));
    let r = 0.5_f64;
    // The round's center is r above the plate and 4 + r from the ball's.
    let center = ((4. + r) * (4. + r) - (3. - r) * (3. - r)).sqrt();
    let contact = r + (3. - r) * r / (4. + r);
    let below = (1. - contact / r).acos();
    let filled = integral(
        |t| {
            let z = r - r * t.cos();
            PI * ((center - r * t.sin()).powi(2) - (16. - (z - 3.).powi(2))) * r * t.sin()
        },
        0.,
        below,
    );
    let cap = PI * 4. / 3. * 64. - PI * (12. - 1.) / 3.;
    check(&rounded(&s, r, 0., &[7f64.sqrt()]), 72. * PI + cap + filled, 5);
}

/// A face of revolution in the half-plane through the axis, as (distance from the axis, height).
#[derive(Clone, Copy)]
enum Profile {
    Plane(f64),
    Cylinder(f64),
    /// Of a sphere or torus: the center and the radius.
    Arc([f64; 2], f64),
}

impl Profile {
    /// The nearest point of the profile, and the distance: positive above, farther out, or outside the arc.
    fn foot(self, p: [f64; 2]) -> ([f64; 2], f64) {
        match self {
            Profile::Plane(z) => ([p[0], z], p[1] - z),
            Profile::Cylinder(r) => ([r, p[1]], p[0] - r),
            Profile::Arc(c, r) => {
                let away = [p[0] - c[0], p[1] - c[1]];
                let l = away[0].hypot(away[1]);
                ([c[0] + away[0] * r / l, c[1] + away[1] * r / l], l - r)
            }
        }
    }

    /// Points on the way from `a` to `b`.
    fn way(self, a: [f64; 2], b: [f64; 2]) -> Vec<[f64; 2]> {
        let n = 20_000;
        let on = |t: f64| match self {
            Profile::Arc(c, r) => {
                let [from, to] = [a, b].map(|p| (p[1] - c[1]).atan2(p[0] - c[0]));
                let turn = (to - from + 3. * PI).rem_euclid(2. * PI) - PI;
                [c[0] + r * (from + turn * t).cos(), c[1] + r * (from + turn * t).sin()]
            }
            _ => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t],
        };
        (0..n).map(|k| on(k as f64 / n as f64)).collect()
    }
}

/// The volume between the ring `p`, where two faces meet, and the round of radius `r` beside it. The ball rolls on the
/// positive or the negative `sides` of the faces.
fn between(p: [f64; 2], faces: [Profile; 2], sides: [f64; 2], r: f64) -> f64 {
    let off = |q: [f64; 2]| [0, 1].map(|i| faces[i].foot(q).1 - sides[i] * r);
    let ball = (0..16).map(|k| k as f64 * PI / 8.).find_map(|a| {
        let mut c = [p[0] + r * a.cos(), p[1] + r * a.sin()];
        for _ in 0..50 {
            let (h, f) = (1e-6, off(c));
            let [x, y] = [off([c[0] + h, c[1]]), off([c[0], c[1] + h])].map(|g| [(g[0] - f[0]) / h, (g[1] - f[1]) / h]);
            let d = x[0] * y[1] - y[0] * x[1];
            c = [c[0] - (f[0] * y[1] - f[1] * y[0]) / d, c[1] - (f[1] * x[0] - f[0] * x[1]) / d];
        }
        let near = (c[0] - p[0]).hypot(c[1] - p[1]) < 6. * r;
        (near && off(c).iter().all(|f| f.abs() < 1e-10)).then_some(c)
    });
    let ball = ball.expect("no ball touches both faces");
    let [a, b] = faces.map(|f| f.foot(ball).0);
    let outline = [faces[0].way(p, a), Profile::Arc(ball, r).way(a, b), faces[1].way(b, p)].concat();
    let turned = |k: usize| {
        let (p, q) = (outline[k], outline[(k + 1) % outline.len()]);
        (p[0] * q[1] - q[0] * p[1]) * (p[0] + q[0]) * PI / 3.
    };
    (0..outline.len()).map(turned).sum::<f64>().abs()
}

/// Rounds the ring of `s` at `p` with every radius. A round where the solid sticks out takes something away (-1),
/// one in an inner corner adds something (1).
#[track_caller]
fn rounds(s: &Shape, p: [f64; 2], faces: [Profile; 2], sides: [f64; 2], change: f64, radii: &[f64]) {
    let volume = |s: &Shape| brep_gprop::volume_properties_eps(s, 1e-10, false, false).unwrap().0.mass();
    let count = explore(s, ShapeEnum::Face).len() + 1;
    for &r in radii {
        let round = rounded(s, r, p[1], &[p[0]]);
        assert!(Analyzer::new(&round, true).unwrap().is_valid(&round).unwrap(), "radius {r}: not valid");
        let (got, wanted) = (volume(&round) - volume(s), change * between(p, faces, sides, r));
        assert!((got - wanted).abs() < 1e-6 * wanted.abs(), "radius {r}: the volume changes by {got}, not {wanted}");
        assert_eq!(explore(&round, ShapeEnum::Face).len(), count, "radius {r}: faces");
    }
}

fn plate() -> Shape {
    cylinder(-4., 12., 4.)
}

#[test]
fn rim_of_a_dimple() {
    let s = cut(&plate(), &ball(2., 3.));
    rounds(&s, [5f64.sqrt(), 0.], [Profile::Plane(0.), Profile::Arc([0., 2.], 3.)], [-1., 1.], -1., &[0.1, 0.5, 1.]);
}

#[test]
fn neck_of_a_ball_on_a_post() {
    let s = fuse(&cylinder(-8., 2., 8.), &ball(3., 4.));
    let z = 3. - 12f64.sqrt();
    rounds(&s, [2., z], [Profile::Cylinder(2.), Profile::Arc([0., 3.], 4.)], [1., 1.], 1., &[0.2, 0.5, 1.]);
}

#[test]
fn shoulder_of_a_dome() {
    let s = common(&cylinder(-4., 3., 20.), &ball(0., 5.));
    rounds(&s, [3., 4.], [Profile::Cylinder(3.), Profile::Arc([0., 0.], 5.)], [-1., -1.], -1., &[0.2, 0.5, 1.]);
}

#[test]
fn both_sides_of_a_torus_on_a_plate() {
    let upper = common(&ring(6., 2.), &block([-10., -10., 0.], [10., 10., 5.]));
    let s = fuse(&plate(), &upper);
    for rho in [4., 8.] {
        rounds(&s, [rho, 0.], [Profile::Plane(0.), Profile::Arc([6., 0.], 2.)], [1., 1.], 1., &[0.2, 0.5, 1.]);
    }
}

#[test]
fn both_sides_of_a_groove() {
    let s = cut(&plate(), &ring(6., 2.));
    for rho in [4., 8.] {
        rounds(&s, [rho, 0.], [Profile::Plane(0.), Profile::Arc([6., 0.], 2.)], [-1., 1.], -1., &[0.2, 0.5, 1.]);
    }
}

#[test]
fn rim_of_a_groove_round_a_shaft() {
    let s = cut(&cylinder(-6., 5., 12.), &ring(5., 1.));
    rounds(&s, [5., 1.], [Profile::Cylinder(5.), Profile::Arc([5., 0.], 1.)], [-1., 1.], -1., &[0.1, 0.3]);
}
