//! A house under a slab that stands out over it: the round under the eaves and the round of the slab's lower
//! rim, one after the other, so close that the second ball rolls over onto the first round.

use std::f64::consts::PI;

use occt_bop::Fuse;
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeFillet};
use occt_geom::GeomCurve;
use occt_gp::Pnt;
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::MakeBox;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    let p = |c: [f64; 3]| Pnt::new(c[0], c[1], c[2]);
    MakeBox::from_corners(&p(lo), &p(hi)).solid().unwrap().into()
}

fn edge_through(s: &Shape, p: Pnt) -> Edge {
    let mut x = Explorer::find(s, ShapeEnum::Edge);
    let mut best = (f64::MAX, None);
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        let (c, a, b) = bt::curve_transformed(&e).unwrap();
        if let Some(c) = c {
            for i in 1..500 {
                let d = c.value(a + (b - a) * i as f64 / 500.).unwrap().distance(&p);
                if d < best.0 {
                    best = (d, Some(e.clone()));
                }
            }
        }
        x.next();
    }
    assert!(best.0 < 0.05, "{}", best.0);
    best.1.unwrap()
}

fn round(s: &Shape, r: f64, on: &[Pnt]) -> Result<Shape, String> {
    let mut mk = MakeFillet::with_shape(s.clone(), FilletShape::Rational);
    for p in on {
        mk.add_radius(r, &edge_through(s, *p));
    }
    mk.build();
    let out = mk.shape().ok().cloned().ok_or(format!("{:?}", mk.last_error()))?;
    if !Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap() {
        return Err("not valid".into());
    }
    Ok(out)
}

fn part(w: f64, d: f64, rho: f64, g: f64, corners_last: bool) -> Shape {
    let up = |s: &Shape, lo: f64, w: f64, d: f64, z: f64, r: f64| {
        let c = [[lo, lo], [w - lo, lo], [w - lo, d - lo], [lo, d - lo]];
        round(s, r, &c.map(|c| Pnt::new(c[0], c[1], z))).unwrap()
    };
    let house = boxed([0., 0., -3.], [w, d, 0.]);
    let slab = up(&boxed([-g, -g, 0.], [w + g, d + g, 2.]), -g, w, d, 1., rho + g);
    let corners = |s: &Shape| up(s, 0., w, d, -1.5, rho);
    if corners_last {
        corners(Fuse::new(house, slab).shape())
    } else {
        Fuse::new(corners(&house), slab).shape().clone()
    }
}

/// What the rounds add to the house and take from the slab, by the outline's distance `u` from the house's
/// wall at each height: the first round as it is alone, the second ball touching it from the other side.
fn volume([w, d, rho, g]: [f64; 4], r1: f64, r2: f64, eaves_first: bool) -> f64 {
    let area = |u: f64| (w - 2. * rho) * (d - 2. * rho) + 2. * (rho + u) * (w + d - 4. * rho) + PI * (rho + u).powi(2);
    let across = g - r2 - r1;
    let up = ((r1 + r2).powi(2) - across.powi(2)).sqrt();
    let (eave, rim) = if eaves_first { (-r1, up - r1) } else { (r2 - up, r2) };
    let touch = eave + r1 * up / (r1 + r2);
    let simpson = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let n = 2000;
        let h = (b - a) / n as f64;
        (0..=n).map(|i| f(a + h * i as f64) * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. }).sum::<f64>() * h / 3.
    };
    area(0.) * (eave + 3.)
        + simpson(eave, touch, &|z| area(r1 - (r1 * r1 - (z - eave).powi(2)).sqrt()))
        + simpson(touch, rim, &|z| area(g - r2 + (r2 * r2 - (z - rim).powi(2)).sqrt()))
        + area(g) * (2. - rim)
}

/// The house's upright corners rounded before the slab lies on it or after: afterwards the corners' tools leave
/// their outline in the slab's underside, and the first round what it does not cover of that.
#[test]
fn one_round_onto_the_other() {
    let (w, d) = (11.9, 7.);
    let mut wrong = vec![];
    for (rho, r1, r2) in [(1.1, 0.64, 0.36), (1.4, 0.8, 0.4)] {
        for part_of in [0.2, 0.5, 0.9] {
            let g = r1 + r2 * part_of;
            for corners_last in [false, true] {
                let s = part(w, d, rho, g, corners_last);
                let eaves = (Pnt::new(w / 2., 0., 0.), r1);
                let rim = (Pnt::new(w / 2., -g, 0.), r2);
                for eaves_first in [true, false] {
                    let [a, b] = if eaves_first { [eaves, rim] } else { [rim, eaves] };
                    let want = volume([w, d, rho, g], r1, r2, eaves_first);
                    let got = round(&s, a.1, &[a.0])
                        .and_then(|one| round(&one, b.1, &[b.0]))
                        .map(|two| volume_properties_full(&two, 1e-9, false).unwrap().0.mass());
                    if !got.as_ref().is_ok_and(|v| (v - want).abs() < 1e-6 * want) {
                        wrong.push(format!("rho {rho} gap {g} corners last {corners_last} eaves first {eaves_first}: {got:?} against {want}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
