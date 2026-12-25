// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Hollows in and by mirrored solids. The planes of a mirrored solid have left-handed frames, so their normals run
//! against their axes. A shell of such faces was taken for a hole where it is the outside, and the other way round.

use occt_bop::Cut;
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt, Trsf};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Explorer, Shape, ShapeEnum};

fn block(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(lo[0], lo[1], lo[2]), &Pnt::new(hi[0], hi[1], hi[2])).solid().unwrap().into_shape()
}

fn rod(x: f64, r: f64, h: f64) -> Shape {
    MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(x, 0.0, -0.5 * h), Dir::DZ), r, h).solid().unwrap().into_shape()
}

fn mirrored(s: &Shape) -> Shape {
    let across = Trsf::mirror_ax2(&Ax2::new(Pnt::default(), Dir::DX, Dir::DY).unwrap());
    Transform::new(s, &across, true).unwrap().shape().unwrap().clone()
}

fn count(s: &Shape, kind: ShapeEnum) -> usize {
    let mut n = 0;
    let mut e = Explorer::find(s, kind);
    while e.more() {
        n += 1;
        e.next();
    }
    n
}

fn check(what: &str, a: &Shape, b: &Shape, volume: f64, shells: usize) {
    let mut op = Cut::new(a.clone(), b.clone());
    op.build();
    assert!(op.is_done(), "{what}: not built");
    let s = op.shape();
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{what}: not valid");
    let v = volume_properties(s, false, false).unwrap().mass();
    assert!((v - volume).abs() < 1e-6 * volume, "{what}: volume {v} instead of {volume}");
    assert_eq!((count(s, ShapeEnum::Solid), count(s, ShapeEnum::Shell)), (1, shells), "{what}: solids and shells");
}

#[test]
fn a_hollow_in_a_mirrored_solid_stays() {
    let pi = std::f64::consts::PI;
    for (what, big, full) in [
        ("a plate", block([-20.0, -10.0, -5.0], [15.0, 10.0, 5.0]), 35.0 * 20.0 * 10.0),
        ("a rod", rod(-3.0, 10.0, 10.0), pi * 1000.0),
    ] {
        for (tool, small, void) in [("a block", block([2.0, -2.0, -2.0], [6.0, 2.0, 2.0]), 64.0), ("a rod", rod(4.0, 1.5, 4.0), pi * 9.0)] {
            check(&format!("{what} without {tool}"), &mirrored(&mirrored(&big)), &small, full - void, 2);
            check(&format!("{what}, mirrored, without {tool}"), &mirrored(&big), &small, full - void, 2);
            check(&format!("{what} without {tool}, mirrored"), &big, &mirrored(&small), full - void, 2);
            check(&format!("{what}, mirrored, without {tool}, mirrored"), &mirrored(&big), &mirrored(&small), full - void, 2);
        }
    }
}
