// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A mirrored solid is rounded and bevelled like the plain one. Its faces have left-handed frames, so the normals of
//! its planes run against their axes, and those of its cylinders inwards.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_topo::topods::edge as to_edge;
use occt_topo::{top_exp, Edge, IndexedMapOfShape, Shape, ShapeEnum};

fn ax(z: Dir, x: Dir) -> Ax2 {
    Ax2::new(Pnt::default(), z, x).unwrap()
}

fn prism(edges: &[Edge], h: f64) -> Shape {
    let mut wire = MakeWire::new();
    for e in edges {
        wire.add_edge(e).unwrap();
    }
    let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&ax(Dir::DZ, Dir::DX)))));
    let face = MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, h), false, true).unwrap().shape.clone()
}

fn line(a: (f64, f64), b: (f64, f64)) -> Edge {
    MakeEdge::from_points(&Pnt::new(a.0, a.1, 0.0), &Pnt::new(b.0, b.1, 0.0)).unwrap().edge().unwrap().clone()
}

fn polygon(pts: &[(f64, f64)], h: f64) -> Shape {
    prism(&(0..pts.len()).map(|i| line(pts[i], pts[(i + 1) % pts.len()])).collect::<Vec<_>>(), h)
}

/// The half of a rod of radius 10 on the side of +X.
fn half_rod() -> Shape {
    let c = Arc::new(Curve::Circle(Circle::new(ax(Dir::DZ, Dir::DX), 10.0).unwrap()));
    let arc = MakeEdge::curve_params(&c, -0.5 * PI, 0.5 * PI).unwrap().edge().unwrap().clone();
    prism(&[arc, line((0.0, 10.0), (0.0, -10.0))], 30.0)
}

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false).unwrap().mass()
}

fn edges(s: &Shape, up: bool) -> Vec<Edge> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    let all = (1..=m.extent()).map(|i| to_edge(m.find_key(i)).unwrap());
    all.filter(|e| {
        let (a, b) = top_exp::vertices(e, false);
        let v = Vec3::from_points(&occt_topo::brep::tool::pnt(&a), &occt_topo::brep::tool::pnt(&b));
        !up || v.x().hypot(v.y()) < 1e-9 && v.z().abs() > 1.0
    })
    .collect()
}

fn rounded(name: &str, s: &Shape, up: bool, r: f64, round: bool) -> f64 {
    let what = format!("{name}, {} {r}, {} edges", if round { "round" } else { "bevel" }, if up { "upright" } else { "all" });
    let out = if round {
        let mut mk = MakeFillet::new(s.clone());
        edges(s, up).iter().for_each(|e| mk.add_radius(r, e));
        mk.build();
        assert!(mk.is_done(), "{what}: not built");
        mk.shape().unwrap().clone()
    } else {
        let mut mk = MakeChamfer::new(s.clone());
        edges(s, up).iter().for_each(|e| mk.add_sym(r, e));
        mk.build();
        assert!(mk.is_done(), "{what}: not built");
        mk.shape().unwrap().clone()
    };
    assert!(Analyzer::new(&out, true).unwrap().is_valid_shape().unwrap(), "{what}: the solid is not valid");
    volume(&out)
}

#[test]
fn a_mirrored_solid_is_like_the_plain_one() {
    let bodies = [
        ("L", polygon(&[(0.0, 0.0), (40.0, 0.0), (40.0, 12.0), (12.0, 12.0), (12.0, 30.0), (0.0, 30.0)], 15.0)),
        ("wedge", polygon(&[(0.0, 0.0), (40.0, 0.0), (30.0, 20.0), (5.0, 20.0)], 12.0)),
        ("half a rod", half_rod()),
    ];
    let planes = [("x", ax(Dir::DX, Dir::DY)), ("y", ax(Dir::DY, Dir::DX)), ("z", ax(Dir::DZ, Dir::DX))];
    for (name, s) in &bodies {
        for (up, round) in [(true, true), (true, false), (false, true), (false, false)] {
            let plain = rounded(name, s, up, 1.0, round);
            assert!((plain - volume(s)).abs() > 1.0);
            for (across, plane) in &planes {
                let m = Transform::new(s, &Trsf::mirror_ax2(plane), true).unwrap().shape().unwrap().clone();
                assert!((volume(&m) - volume(s)).abs() < 1e-6 * volume(s));
                let got = rounded(&format!("{name} mirrored across {across}"), &m, up, 1.0, round);
                assert!((got - plain).abs() < 1e-6 * plain, "{name} mirrored across {across}: {got} instead of {plain}");
            }
        }
    }
}
