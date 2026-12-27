// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Chamfers and fillets of the rims of a plain cylinder: top, bottom and both, with one and two
//! distances, and up to a point. The same for the ways a cylinder can come about: turned, extruded along and
//! against the normal of its disc, and mirrored. The frame of the wall is left-handed for some of them.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_geom::{Circle, Curve, CurveType, Plane, Surface, SurfaceType};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeOneAxis;
use occt_prim::prism::MakePrism;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum};

const R: f64 = 9.8;
const H: f64 = 8.0;

/// Cylinder about an axis that is not a main axis.
fn cylinder() -> (Shape, Ax2) {
    let ax = Ax2::new(Pnt::new(1.0, -2.0, 3.0), Dir::new(0.0, 0.6, 0.8).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    (MakeOneAxis::cylinder_axes(ax, R, H).solid().unwrap().as_shape().clone(), ax)
}

/// The same cylinder in other ways, and whether the frame of its wall is right-handed.
fn ways() -> Vec<(&'static str, Shape, bool)> {
    let (turned, ax) = cylinder();
    let up = Vec3::from_dir(ax.direction()).scaled(H);
    let disc = |c: Pnt| {
        let at = Ax2::new(c, *ax.direction(), *ax.x_direction()).unwrap();
        let circle = Curve::Circle(Circle::new(at, R).unwrap());
        let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&at))));
        let mut wire = MakeWire::new();
        wire.add_edge(MakeEdge::curve(&Arc::new(circle)).unwrap().edge().unwrap()).unwrap();
        MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap().face_result().unwrap().as_shape().clone()
    };
    let pulled = |c: Pnt, v: &Vec3| MakePrism::new(&disc(c), v, false, true).unwrap().shape.clone();
    let along = pulled(*ax.location(), &up);
    let against = pulled(ax.location().translated(&up), &up.reversed());
    // A plane through the axis, and one across it at half the height.
    let through = Trsf::mirror_ax2(&Ax2::new(*ax.location(), *ax.x_direction(), *ax.direction()).unwrap());
    let across = Trsf::mirror_ax2(&Ax2::new(ax.location().translated(&up.scaled(0.5)), *ax.direction(), *ax.x_direction()).unwrap());
    let mirrored = |s: &Shape, t: &Trsf| Transform::new(s, t, true).unwrap().shape().unwrap().clone();
    [
        ("mirrored through its axis", mirrored(&turned, &through)),
        ("mirrored across its axis", mirrored(&turned, &across)),
        ("extruded and mirrored", mirrored(&along, &through)),
        ("turned", turned),
        ("extruded along the normal", along),
        ("extruded against the normal", against),
    ]
    .map(|(name, s)| {
        let mut ex = Explorer::find(&s, ShapeEnum::Face);
        while BRepAdaptorSurface::new(&to_face(ex.current()).unwrap(), true).unwrap().get_type() != SurfaceType::Cylinder {
            ex.next();
        }
        let wall = BRepAdaptorSurface::new(&to_face(ex.current()).unwrap(), true).unwrap().cylinder().unwrap();
        let right = wall.direct();
        (name, s, right)
    })
    .into()
}

/// The rim at the start or the end of the axis.
fn rim(s: &Shape, ax: &Ax2, top: bool) -> Edge {
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        let c = BRepAdaptorCurve::new(&e).unwrap();
        if c.get_type() == CurveType::Circle && (c.circle().unwrap().location().distance(ax.location()) > H / 2.0) == top {
            return e;
        }
        ex.next();
    }
    panic!("the cylinder has no such rim");
}

fn disk(s: &Shape, e: &Edge) -> Face {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = to_face(ex.current()).unwrap();
        let mut edges = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        let mut has = false;
        while edges.more() {
            has |= edges.current().is_same(e.as_shape());
            edges.next();
        }
        if has && BRepAdaptorSurface::new(&f, true).unwrap().get_type() == SurfaceType::Plane {
            return f;
        }
        ex.next();
    }
    panic!("the rim has no disk");
}

fn check(label: &str, s: &Shape, volume: f64) {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{label}: the solid is not valid");
    let got = brep_gprop::volume_properties(s, false, false).unwrap().mass();
    assert!((got - volume).abs() < 1e-6 * volume, "{label}: volume {got}, expected {volume}");
}

/// What a chamfer takes away that is `a` wide on the disk and `h` high on the wall.
fn cut(a: f64, h: f64) -> f64 {
    let r = R - a;
    PI * h * (R * R - (R * R + R * r + r * r) / 3.0)
}

#[test]
fn chamfers_of_both_rims_are_valid_and_exact() {
    let (s, ax) = cylinder();
    let full = PI * R * R * H;
    for (rims, name) in [(&[true][..], "top"), (&[false][..], "bottom"), (&[true, false][..], "both")] {
        for d in [0.1, 1.0, 3.9] {
            let mut mk = MakeChamfer::new(s.clone());
            for top in rims {
                mk.add_sym(d, &rim(&s, &ax, *top));
            }
            mk.build();
            check(&format!("{name}, {d}"), mk.shape().unwrap(), full - rims.len() as f64 * cut(d, d));
        }
        // Two distances, and the whole disk used up.
        for (a, h) in [(1.0, 2.0), (3.0, 0.5), (R, 3.0)] {
            let mut mk = MakeChamfer::new(s.clone());
            for top in rims {
                let e = rim(&s, &ax, *top);
                mk.add_two_dist(a, h, &e, &disk(&s, &e));
            }
            mk.build();
            check(&format!("{name}, {a} and {h}"), mk.shape().unwrap(), full - rims.len() as f64 * cut(a, h));
        }
    }
}

#[test]
fn fillets_of_both_rims_are_valid() {
    let (s, ax) = cylinder();
    let full = PI * R * R * H;
    // Pappus: the corner between the square and the quarter circle, turned about the axis.
    let r = 1.5f64;
    let away = 2.0 * PI * ((R - r) * r * r * (1.0 - PI / 4.0) + r * r * r / 6.0);
    for rims in [&[true][..], &[false], &[true, false]] {
        let mut mk = MakeFillet::new(s.clone());
        for top in rims {
            mk.add_radius(r, &rim(&s, &ax, *top));
        }
        mk.build();
        check(&format!("{rims:?}"), mk.shape().unwrap(), full - rims.len() as f64 * away);
    }
}

#[test]
fn it_does_not_matter_how_the_cylinder_was_made() {
    let (_, ax) = cylinder();
    let full = PI * R * R * H;
    let away = |r: f64| 2.0 * PI * ((R - r) * r * r * (1.0 - PI / 4.0) + r * r * r / 6.0);
    let ways = ways();
    assert!(ways.iter().any(|w| w.2) && ways.iter().any(|w| !w.2), "both kinds of frames are to be tried");
    for (name, s, _) in &ways {
        check(name, s, full);
        for rims in [&[true][..], &[false], &[true, false]] {
            for r in [0.1, 1.5, 3.9] {
                let mut mk = MakeFillet::new(s.clone());
                for top in rims {
                    mk.add_radius(r, &rim(s, &ax, *top));
                }
                mk.build();
                assert!(mk.is_done(), "{name}, {rims:?}, radius {r}: not built");
                check(&format!("{name}, {rims:?}, radius {r}"), mk.shape().unwrap(), full - rims.len() as f64 * away(r));
                let mut mk = MakeChamfer::new(s.clone());
                for top in rims {
                    mk.add_sym(r, &rim(s, &ax, *top));
                }
                mk.build();
                assert!(mk.is_done(), "{name}, {rims:?}, bevel {r}: not built");
                check(&format!("{name}, {rims:?}, bevel {r}"), mk.shape().unwrap(), full - rims.len() as f64 * cut(r, r));
            }
        }
    }
}
