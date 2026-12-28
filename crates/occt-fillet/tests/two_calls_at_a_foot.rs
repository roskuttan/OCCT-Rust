//! Two blends one after the other, at a corner of a boss's foot or of a pocket's rim: the second
//! runs on past the corner to the surface of the first.

use std::f64::consts::FRAC_PI_4;

use occt_bop::{Cut, Fuse};
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeChamfer, MakeFillet};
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
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        let (c, a, b) = bt::curve_transformed(&e).unwrap();
        if let Some(c) = c {
            for i in 0..=2000 {
                let q = c.value(a + (b - a) * i as f64 / 2000.).unwrap();
                if q.distance(&p) < 0.02 {
                    return e;
                }
            }
        }
        x.next();
    }
    panic!("no edge there");
}

#[derive(Clone, Copy, Debug)]
enum Blend {
    Round(f64),
    Flat(f64),
}
use Blend::*;

impl Blend {
    fn on(self, s: &Shape, p: Pnt) -> Result<Shape, String> {
        let e = edge_through(s, p);
        let done = match self {
            Round(r) => {
                let mut mk = MakeFillet::with_shape(s.clone(), FilletShape::Rational);
                mk.add_radius(r, &e);
                mk.build();
                mk.shape().ok().cloned().ok_or(format!("{:?}", mk.last_error()))
            }
            Flat(d) => {
                let mut mk = MakeChamfer::new(s.clone());
                mk.add_sym(d, &e);
                mk.build();
                mk.shape().ok().cloned().ok_or(format!("{:?}", mk.last_error()))
            }
        };
        done
    }

    /// How far the material reaches from one face at a distance `t` from the other.
    fn reach(self, t: f64) -> f64 {
        match self {
            Round(r) => r - (2. * r * t - t * t).max(0.).sqrt(),
            Flat(d) => d - t,
        }
    }

    fn size(self) -> f64 {
        match self {
            Round(s) | Flat(s) => s,
        }
    }

    fn section(self) -> f64 {
        match self {
            Round(r) => r * r * (1. - FRAC_PI_4),
            Flat(d) => d * d / 2.,
        }
    }
}

/// Volume the second blend adds or takes past the corner, up to the surface of the first.
fn past(a: Blend, b: Blend) -> f64 {
    let n = 20000;
    let top = b.size().min(a.size());
    // t = top s^2, smooth where both start with a square root.
    (0..n)
        .map(|i| {
            let s = (i as f64 + 0.5) / n as f64;
            let t = top * s * s;
            a.reach(t) * b.reach(t) * 2. * top * s / n as f64
        })
        .sum()
}

fn try_corner(boss: bool, a: f64, first: Blend, second: Blend) -> String {
    let (lo, hi) = (20. - a / 2., 20. + a / 2.);
    let block = boxed([0., 0., 0.], [40., 40., 12.]);
    let (base, sign) = if boss {
        (Fuse::new(block, boxed([lo, lo, 12.], [hi, hi, 16.])).shape().clone(), 1.)
    } else {
        (Cut::new(block, boxed([lo, lo, 6.], [hi, hi, 13.])).shape().clone(), -1.)
    };
    let v0 = 40. * 40. * 12. + if boss { a * a * 4. } else { -a * a * 6. };
    let one = match first.on(&base, Pnt::new(lo + 0.4 * a, lo, 12.)) {
        Ok(s) => s,
        Err(e) => return format!("first: {e}"),
    };
    let two = match second.on(&one, Pnt::new(hi, lo + 0.6 * a, 12.)) {
        Ok(s) => s,
        Err(e) => return format!("second: {e}"),
    };
    if !Analyzer::new(&two, true).unwrap().is_valid_shape().unwrap() {
        return "not valid".into();
    }
    let got = volume_properties_full(&two, 1e-9, false).unwrap().0.mass();
    let want = v0 + sign * (a * (first.section() + second.section()) + past(first, second));
    if (got - want).abs() < 1e-6 { "ok".into() } else { format!("off by {:.3e}", got - want) }
}

/// However little the second is smaller than the first, down to no difference at all.
#[test]
fn the_second_ends_on_the_first() {
    let shrunk = [0., 1e-7, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 1e-2, 0.1, 0.2, 0.3, 0.5];
    let mut wrong = vec![];
    for boss in [true, false] {
        for (a, s) in [(11.470541881079512, 0.84782765366804), (13.647004824767677, 1.8226243773517503)] {
            for less in shrunk {
                let t = s * (1. - less);
                for (x, y) in [(Round(s), Round(t)), (Round(s), Flat(t)), (Flat(s), Round(t)), (Flat(s), Flat(t))] {
                    let what = try_corner(boss, a, x, y);
                    if what != "ok" {
                        wrong.push(format!("boss {boss}, {x:?} then {y:?}: {what}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
