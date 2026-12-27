// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Chamfers of an edge that a round hole touches: the hole splits it in two, and one piece has face behind it
//! only near its end. The rim of the hole goes on tangentially too, but nobody has asked for a chamfer there.

use occt_bop::Cut;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_check::Analyzer;
use occt_fillet::MakeChamfer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

fn volume(s: &Shape) -> f64 { brep_gprop::volume_properties(s, false, false).unwrap().mass() }

/// A box with a cone sunk into it that touches two of its upper edges.
fn body() -> Shape {
    let b = MakeBox::from_corners(&Pnt::new(-15.0, -15.0, 0.0), &Pnt::new(15.0, 15.0, 10.0)).solid().unwrap().as_shape().clone();
    let at = Ax2::new(Pnt::new(10.0, 10.0, 7.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let c = MakeOneAxis::cone_axes(at, 2.0, 5.0, 3.0).unwrap().solid().unwrap().as_shape().clone();
    Cut::new(b, c).shape().clone()
}

fn pieces(s: &Shape) -> Vec<(Edge, f64, f64)> {
    let mut out: Vec<(Edge, f64, f64)> = vec![];
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        let (a, b) = top_exp::vertices(&e, false);
        let (p, q) = (brep_tool::pnt(&a), brep_tool::pnt(&b));
        let on = |p: &Pnt| (p.x() - 15.0).abs() < 1e-6 && (p.z() - 10.0).abs() < 1e-6;
        if on(&p) && on(&q) && !out.iter().any(|(o, ..)| o.as_shape().is_same(e.as_shape())) { out.push((e, p.y().min(q.y()), p.y().max(q.y()))); }
    }
    out.sort_by(|a, b| a.1.total_cmp(&b.1));
    out
}

#[test]
fn a_hole_touches_the_edge() {
    let s = body();
    let all = pieces(&s);
    assert_eq!(all.len(), 2, "the hole splits the edge");
    // One piece picked: the bevel goes on along the straight edge, not round the rim of the hole. Both: the same.
    for pick in [&all[..1], &all[1..], &all[..]] {
        let mut m = MakeChamfer::new(s.clone());
        for (e, ..) in pick { m.add_sym(1.0, e); }
        m.build();
        assert!(m.is_done(), "{:?}", m.last_error());
        let r = m.shape().unwrap();
        assert!(Analyzer::new(r, true).unwrap().is_valid_shape().unwrap());
        let off = volume(&s) - volume(r);
        assert!((off - 14.187453795).abs() < 1e-6, "took off {off}");
    }
}
