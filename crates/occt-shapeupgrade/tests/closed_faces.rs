// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Faces round closed surfaces, united with their seams.

use occt_bop::{Common, Cut, Fuse};
use occt_check::Analyzer;
use occt_brepbuilder2::modifier::Transform;
use occt_gp::{Ax2, Dir, Pnt, Trsf};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_shapeupgrade::UnifySameDomain;
use occt_topo::{Explorer, Shape, ShapeEnum};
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

fn cone(z: f64, r1: f64, r2: f64, h: f64) -> Shape {
    MakeOneAxis::cone_axes(at(z), r1, r2, h).unwrap().solid().unwrap().into_shape()
}

fn ball(z: f64, r: f64) -> Shape {
    MakeOneAxis::sphere_center(Pnt::new(0., 0., z), r).solid().unwrap().into_shape()
}

fn ring(r1: f64, r2: f64) -> Shape {
    MakeOneAxis::torus_axes(at(0.), r1, r2).solid().unwrap().into_shape()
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

fn cut(a: &Shape, b: &Shape) -> Shape {
    let mut op = Cut::new(a.clone(), b.clone());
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

fn unified(s: &Shape) -> Shape {
    let mut op = UnifySameDomain::from_shape(s.clone(), true, true, false);
    op.build();
    op.shape().clone()
}

/// `s` in three layers, cut at the heights -1 and 1.
fn layered(s: &Shape) -> Shape {
    let layer = |a: f64, b: f64| common(s, &block([-20., -20., a], [20., 20., b]));
    fuse(&fuse(&layer(-20., -1.), &layer(-1., 1.)), &layer(1., 20.))
}

#[test]
fn bands_of_a_sphere() {
    let s = layered(&ball(0., 5.));
    assert!(explore(&s, ShapeEnum::Face).len() > 1);
    check(&unified(&s), 4. / 3. * PI * 125., 1);
}

#[test]
fn bands_of_a_cylinder_and_a_cone() {
    check(&unified(&fuse(&cylinder(0., 3., 4.), &cylinder(4., 3., 5.))), 81. * PI, 3);
    check(&unified(&fuse(&cone(0., 6., 5., 2.), &cone(2., 5., 3., 4.))), PI * 6. / 3. * 63., 3);
}

#[test]
fn bands_of_a_torus() {
    check(&unified(&layered(&ring(6., 2.))), 48. * PI * PI, 1);
}

/// Solids cut in two along their axis, through the seam, across it and beside it.
#[test]
fn halves_of_every_round_solid() {
    let cuts = [([9., 0., 9.], [-9., 0., -9.]), ([0., 9., 9.], [0., -9., -9.]), ([9., 1., 9.], [-9., 1., -9.])];
    for (s, volume, faces) in [
        (cylinder(1., 5., 6.), 150. * PI, 3),
        (cone(0., 6., 5., 2.), PI * 2. / 3. * 91., 3),
        (cone(0., 6., 0., 2.), 24. * PI, 2),
        (ball(0., 5.), 500. / 3. * PI, 1),
        (ring(6., 2.), 48. * PI * PI, 1),
    ] {
        for (hi, lo) in cuts {
            let halves = fuse(&common(&s, &block([-9., -9., -9.], hi)), &common(&s, &block(lo, [9., 9., 9.])));
            assert!(explore(&halves, ShapeEnum::Face).len() > faces);
            check(&unified(&halves), volume, faces);
        }
    }
}

/// Every face of the input leads to a face of the result, also one made again because its edges were united.
#[test]
fn history_of_every_face() {
    let half = |a: f64, b: f64| common(&cylinder(0., 5., 6.), &block([-9., a, -1.], [9., b, 7.]));
    let s = fuse(&half(-9., 0.), &half(0., 9.));
    let mut op = UnifySameDomain::from_shape(s.clone(), true, true, false);
    op.build();
    check(op.shape(), 150. * PI, 3);
    let result = explore(op.shape(), ShapeEnum::Face);
    for f in explore(&s, ShapeEnum::Face) {
        let [now] = op.history().unwrap().modified(&f) else { panic!("not one face") };
        assert!(result.iter().any(|g| g.is_same(now)));
    }
}

/// The rings that make up the flat bottom of a tube have holes, turned the other way round than their outlines.
#[test]
fn rings_of_a_plane() {
    let tube = |a: f64, b: f64| {
        let mut op = Cut::new(cylinder(0., b, 3.), cylinder(-1., a, 5.));
        op.build();
        op.shape().clone()
    };
    check(&unified(&fuse(&tube(2., 4.), &tube(4., 7.))), 3. * PI * 45., 4);
}

fn mirrored(s: &Shape) -> Shape {
    let across = Trsf::mirror_ax2(&Ax2::new(Pnt::default(), Dir::DX, Dir::DY).unwrap());
    Transform::new(s, &across, true).unwrap().shape().unwrap().clone()
}

/// The planes and walls of a mirrored solid have left-handed frames. United with the plain ones they still face outwards.
#[test]
fn a_half_and_its_mirror_image() {
    let right = block([0., -20., -20.], [20., 20., 20.]);
    let angle = fuse(&block([-9., -5., 0.], [9., 5., 2.]), &block([-9., 3., 0.], [9., 5., 8.]));
    for (what, s, volume, faces) in [
        ("a block", block([-4., -3., 0.], [4., 3., 2.]), 96., 6),
        ("an angle", unified(&angle), 18. * (20. + 12.), 8),
        ("a drilled block", cut(&block([-6., -6., 0.], [6., 6., 2.]), &cylinder(-1., 3., 9.)), 2. * (144. - 9. * PI), 7),
        ("a rod", cylinder(1., 5., 6.), 150. * PI, 3),
    ] {
        let half = common(&s, &right);
        for (way, whole) in [("plain first", fuse(&half, &mirrored(&half))), ("mirrored first", fuse(&mirrored(&half), &half)), ("all mirrored", mirrored(&fuse(&half, &mirrored(&half))))] {
            println!("{what}, {way}");
            check(&unified(&whole), volume, faces);
        }
    }
}
