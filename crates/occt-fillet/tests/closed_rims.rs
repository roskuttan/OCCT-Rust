//! Rims that close: a chamfer as wide as the rim is round, a rim whose edges part at the seam of its wall, and
//! the floor of a niche.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeChamfer, MakeFillet};
use occt_geom::{Curve, Ellipse, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::slab::MakeSlab;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, IndexedMapOfShape, Shape, ShapeEnum};

fn volume(name: &str, s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{name}: not valid");
    volume_properties_full(s, 1e-9, false).unwrap().0.mass()
}

fn edges(s: &Shape, wanted: impl Fn(&Edge) -> bool) -> Vec<Edge> {
    let mut seen = IndexedMapOfShape::new();
    let mut found = vec![];
    let mut x = Explorer::find(s, ShapeEnum::Edge);
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        if seen.find_index(e.as_shape()) == 0 {
            seen.add(e.as_shape());
            if !bt::degenerated(&e) && wanted(&e) {
                found.push(e);
            }
        }
        x.next();
    }
    found
}

fn chamfer(s: &Shape, d: f64, on: &[Edge]) -> Option<Shape> {
    let mut mk = MakeChamfer::new(s.clone());
    for e in on {
        mk.add_sym(d, e);
    }
    mk.build();
    mk.shape().ok().cloned()
}

fn middle(e: &Edge) -> Pnt {
    let (c, a, b) = bt::curve_transformed(e).unwrap();
    c.unwrap().value((a + b) / 2.).unwrap()
}

/// Inside the tightest bend of an ellipse a chamfer runs into itself, however little it is too wide.
#[test]
fn an_oval_rim_up_to_its_curvature() {
    let (a, b, h) = (10., 5., 6.);
    let tightest = b * b / a;
    let oval: HCurve = Arc::new(Curve::Ellipse(Ellipse::new(Ax2::new(Pnt::new(0., 0., 0.), Dir::DZ, Dir::DX).unwrap(), a, b).unwrap()));
    let wire = MakeWire::from_edges(&[MakeEdge::curve(&oval).unwrap().edge().unwrap().clone()]).unwrap().wire().unwrap().clone();
    let floor: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0., 0., 0.), Dir::DZ)));
    let face = MakeFace::planar_profile(&floor, &wire, &[]).unwrap();
    let drum = MakePrism::new(face.as_shape(), &Vec3::new(0., 0., h), false, true).unwrap().shape;
    let top = edges(&drum, |e| (middle(e).z() - h).abs() < 1e-9);
    assert_eq!(top.len(), 1);
    let round = (0..720).map(|i| (a * (i as f64 * PI / 360.).sin()).hypot(b * (i as f64 * PI / 360.).cos())).sum::<f64>() * PI / 360.;
    for d in [0.5, 2.0, 0.99 * tightest] {
        // Each slice is smaller by a strip `w` wide along the rim.
        let want = PI * a * b * h - (round * d * d / 2. - PI * d * d * d / 3.);
        let got = volume("oval", &chamfer(&drum, d, &top).unwrap_or_else(|| panic!("{d} refused")));
        assert!((got - want).abs() < 1e-6 * want, "chamfer {d}: {got} instead of {want}");
    }
    for past in [1e-5, 1e-3, 0.1] {
        assert!(chamfer(&drum, tightest * (1. + past), &top).is_none(), "{past} past the curvature");
    }
}

/// The rim of a hole in a crowned slab is of two edges that part at the hole's seam.
#[test]
fn a_hole_through_a_crown() {
    let frame = Ax2::new(Pnt::new(0., 0., 0.), Dir::DZ, Dir::DX).unwrap();
    let bezier = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let heights = vec![vec![5., 6.5, 7., 6.5], vec![5., 6.5, 7., 6.5], vec![6., 7.5, 7., 6.], vec![6., 7.5, 7., 6.]];
    let slab = MakeSlab::from_axes(frame, 20., 20., bezier.clone(), bezier, heights).unwrap().solid().unwrap().into_shape();
    for (x, y, r) in [(14.5, 9., 3.), (6., 13., 2.5), (13., 7.5, 3.5)] {
        let drill = MakeOneAxis::cylinder_axes(Ax2::new(Pnt::new(x, y, -1.), Dir::DZ, Dir::DX).unwrap(), r, 11.).solid().unwrap().clone().into_shape();
        let part = Cut::new(slab.clone(), drill).shape().clone();
        let rim = edges(&part, |e| {
            let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else { return false };
            let on = |f: f64| {
                let p = c.value(a + f * (b - a)).unwrap();
                p.z() > 1. && ((p.x() - x).hypot(p.y() - y) - r).abs() < 1e-5
            };
            [0.2, 0.5, 0.8].iter().all(|&f| on(f)) && !matches!(c.as_ref(), Curve::Line(_))
        });
        for d in [0.3, 0.7] {
            let cut = chamfer(&part, d, &rim).unwrap_or_else(|| panic!("{} edges, chamfer {d}: refused", rim.len()));
            let gone = volume("before", &part) - volume("after", &cut);
            // About the chamfer of a level rim; the slope under this one changes it by a few per cent.
            let level = PI * d * d * (r + d / 3.);
            let widest = edges(&cut, |_| true).iter().map(bt::tolerance_edge).fold(0., f64::max);
            assert!(widest < 1e-6, "chamfer {d}: an edge of tolerance {widest:.1e}");
            assert!((gone / level - 1.).abs() < 0.05, "chamfer {d} took {gone}, a level one takes {level}");
        }
    }
}

/// The two rounds at the foot of a niche's walls are cylinders that end on one another, and stay so.
#[test]
fn the_floor_of_a_niche() {
    let block = |lo: [f64; 3], hi: [f64; 3]| {
        MakeBox::from_corners(&Pnt::new(lo[0], lo[1], lo[2]), &Pnt::new(hi[0], hi[1], hi[2])).solid().unwrap().clone().into_shape()
    };
    let (x, y, r) = (20., 16., 2.);
    let niche = Cut::new(block([-4., -4., -4.], [x, y, 10.]), block([0., 0., 0.], [x + 4., y + 4., 14.])).shape().clone();
    let foot = edges(&niche, |e| {
        let m = middle(e);
        m.z().abs() < 1e-9 && m.x() * m.y() < 1e-9 && m.x() < x - 1e-3 && m.y() < y - 1e-3
    });
    assert_eq!(foot.len(), 2);
    let mut mk = MakeFillet::with_shape(niche.clone(), FilletShape::Rational);
    for e in &foot {
        mk.add_radius(r, e);
    }
    mk.build();
    let out = mk.shape().unwrap().clone();
    // The two fills, less what they share.
    let fill = r * r * (1. - PI / 4.) * (x + y) - r * r * r * (5. / 3. - PI / 2.);
    let got = volume("rounded", &out) - volume("niche", &niche);
    assert!((got - fill).abs() < 1e-6, "{got} instead of {fill}");
    assert!(edges(&out, |e| !matches!(bt::curve(e).0.as_deref(), Some(Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)))).is_empty());
}

fn ball(at: f64, r: f64) -> Shape {
    let axes = Ax2::new(Pnt::new(0., 0., at), Dir::DZ, Dir::DX).unwrap();
    MakeOneAxis::sphere_axes(axes, r).solid().unwrap().clone().into_shape()
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    let p = |c: [f64; 3]| Pnt::new(c[0], c[1], c[2]);
    MakeBox::from_corners(&p(lo), &p(hi)).solid().unwrap().clone().into_shape()
}

fn round(s: &Shape, r: f64, e: &Edge) -> Shape {
    let mut mk = MakeFillet::new(s.clone());
    mk.add_radius(r, e);
    mk.build();
    mk.shape().unwrap_or_else(|e| panic!("{e:?}")).clone()
}

/// The volume between two radii about the z axis, from `a` up to `b`.
fn between(a: f64, b: f64, inner: impl Fn(f64) -> f64, outer: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000;
    // (Closer together towards both ends, where the round runs level.)
    let z = |i: usize| a + (b - a) * 0.5 * (1. - (PI * i as f64 / n as f64).cos());
    let area = |z: f64| PI * (outer(z).powi(2) - inner(z).powi(2));
    (0..n).map(|i| area(0.5 * (z(i) + z(i + 1))) * (z(i + 1) - z(i))).sum()
}

/// The rim of a round hollow in a block's top: the ball rolls in the block beside the hollow, not in it, whether
/// the hollow is deeper than half a ball or shallower.
#[test]
fn the_rim_of_a_round_hollow() {
    let (big, r) = (3.7, 0.7);
    for depth in [-1.7, 0., 1.2] {
        let s = Cut::new(block([-10., -10., -10.], [10., 10., 0.]), ball(depth, big)).shape().clone();
        let rim = edges(&s, |e| {
            let m = middle(e);
            m.z().abs() < 1e-9 && m.x().hypot(m.y()) < 5.
        });
        assert_eq!(rim.len(), 1);
        let out = round(&s, r, &rim[0]);
        let around = ((big + r).powi(2) - (r + depth).powi(2)).sqrt();
        let low = depth - (r + depth) * big / (big + r);
        let gone = between(
            low,
            0.,
            |z| (big * big - (z - depth).powi(2)).sqrt(),
            |z| around - (r * r - (z + r).powi(2)).max(0.).sqrt(),
        );
        let got = volume("hollow", &s) - volume("round", &out);
        assert!((got - gone).abs() < 1e-6, "depth {depth}: {got} taken away against {gone}");
    }
}

/// The floor of a domed room inside a block: the ball rolls in the room and the round fills its corner.
#[test]
fn the_floor_of_a_dome() {
    let (big, r) = (3.7, 0.7);
    for up in [-1.2, 0., 1.7] {
        let room = Common::new(block([-5., -5., 0.], [5., 5., 8.]), ball(up, big)).shape().clone();
        let s = Cut::new(block([-10., -10., -10.], [10., 10., 10.]), room).shape().clone();
        let rim = edges(&s, |e| {
            let m = middle(e);
            m.z().abs() < 1e-9 && m.x().hypot(m.y()) < 5.
        });
        assert_eq!(rim.len(), 1);
        let out = round(&s, r, &rim[0]);
        let around = ((big - r).powi(2) - (r - up).powi(2)).sqrt();
        let high = up + (r - up) * big / (big - r);
        let filled = between(
            0.,
            high,
            |z| around + (r * r - (z - r).powi(2)).max(0.).sqrt(),
            |z| (big * big - (z - up).powi(2)).sqrt(),
        );
        let got = volume("round", &out) - volume("dome", &s);
        assert!((got - filled).abs() < 1e-6, "up {up}: {got} filled against {filled}");
        let mut shells = Explorer::find(&out, ShapeEnum::Shell);
        assert!(shells.more());
        shells.next();
        assert!(shells.more(), "up {up}: the room is no shell of its own");
    }
}

/// A round of the block's own edge that would open the room beneath it is refused.
#[test]
fn a_round_that_opens_a_room() {
    let s = Cut::new(block([0., 0., 0.], [10., 10., 10.]), block([0.5, 3., 0.5], [5., 7., 5.])).shape().clone();
    let rim = edges(&s, |e| {
        let m = middle(e);
        m.x().abs() < 1e-9 && m.z().abs() < 1e-9
    });
    assert_eq!(rim.len(), 1);
    let on = |r: f64| {
        let mut mk = MakeFillet::new(s.clone());
        mk.add_radius(r, &rim[0]);
        mk.build();
        mk.shape().ok().cloned()
    };
    let (r, whole) = (1., volume("room", &s));
    let gone = whole - volume("round", &on(r).unwrap());
    assert!((gone - 10. * r * r * (1. - PI / 4.)).abs() < 1e-9, "{gone}");
    assert!(on(3.).is_none(), "the round runs through the room");

    // A room that lies whole in what the blend takes away goes with it.
    let s = Cut::new(block([0., 0., 0.], [10., 10., 10.]), block([0.2, 3., 0.2], [0.5, 7., 0.6])).shape().clone();
    let rim = edges(&s, |e| {
        let m = middle(e);
        m.x().abs() < 1e-9 && m.z().abs() < 1e-9
    });
    let r = 5.;
    let mut mk = MakeFillet::new(s.clone());
    mk.add_radius(r, &rim[0]);
    mk.build();
    let got = volume("round", mk.shape().unwrap());
    assert!((got - 1000. + 10. * r * r * (1. - PI / 4.)).abs() < 1e-9, "{got}");
    let got = volume("chamfer", &chamfer(&s, r, &rim).unwrap());
    assert!((got - 1000. + 10. * r * r / 2.).abs() < 1e-9, "{got}");
}

/// Every edge of a prism with two sharp upright edges rounded, up to a ball that hardly has room between them:
/// a ball sits in each corner, and what is left is all that a ball of that radius reaches inside.
#[test]
fn balls_in_the_corners_of_a_thin_prism() {
    let (big, h) = (8.3, 22.7);
    let rod = |x: f64| {
        // Its seam on the side that is cut away.
        let axes = Ax2::new(Pnt::new(x, 0., 0.), Dir::DZ, Dir::new(x, 0., 0.).unwrap()).unwrap();
        MakeOneAxis::cylinder_axes(axes, big, h).solid().unwrap().clone().into_shape()
    };
    let off = 2.4;
    // The ball's centre keeps to a prism smaller by the radius all around: its section's area and outline.
    let lens = |r: f64| {
        let (b, f) = (big - r, (off / (big - r)).acos());
        (2. * b * b * (f - f.sin() * f.cos()), 4. * b * f)
    };
    let half = |r: f64| {
        let (b, f) = (big - r, ((r - off) / (big - r)).acos());
        (b * b * (f - f.sin() * f.cos()), 2. * b * (f + f.sin()))
    };
    let both = Common::new(rod(-off), rod(off)).shape().clone();
    let flat = Common::new(rod(-off), block([-2. * off, -9., -1.], [9., 9., 30.])).shape().clone();
    let cases: [(&str, Shape, &dyn Fn(f64) -> (f64, f64), &[f64]); 2] = [
        ("two arcs", both, &lens, &[1., 4., 4.7, 5.25, 5.6]),
        ("an arc and a flat side", flat, &half, &[1., 3., 4.5, 5.]),
    ];
    for (name, s, inner, radii) in cases {
        let all = edges(&s, |_| true);
        assert_eq!(all.len(), 6, "{name}");
        for &r in radii {
            let mut mk = MakeFillet::new(s.clone());
            for e in &all {
                mk.add_radius(r, e);
            }
            mk.build();
            let out = mk.shape().unwrap_or_else(|e| panic!("{name}, {r}: {e:?}")).clone();
            let ((a, p), k) = (inner(r), h - 2. * r);
            let want = a * k + r * (2. * a + p * k) + r * r * PI * (k + p / 2.) + 4. / 3. * PI * r * r * r;
            let got = volume(name, &out);
            assert!((got - want).abs() < 1e-5, "{name}, {r}: {got} instead of {want}");
        }
    }
}
