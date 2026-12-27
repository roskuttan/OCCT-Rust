// Port of OCCT 8.0.2 TKShHealing/ShapeUpgrade
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! The union of faces that go all the way round a closed surface, such as two bands or two halves of a sphere.
//!
//! `ShapeUpgrade_UnifySameDomain::IntUnifyFaces` drops the edges between the faces and makes the missing seam again.
//! Here the edges where the parameters jump by a whole turn stay, with a curve on either side, and
//! `BOPAlgo_BuilderFace` puts all edges in order in the parameter space of the surface.

use std::sync::Arc;

use occt_bop::BuilderFace;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{GeomSurface, HSurface, Surface};
use occt_gp::{precision, Dir2d, Pnt2d, Trsf2d, Vec2d};
use occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface;
use occt_topo::brep::tool;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::{top_exp, Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum};

/// What came of [`union_closed_faces`].
pub(crate) enum ClosedUnion {
    /// The faces do not go round the surface, or are parametrized too differently to tell.
    NotClosed,
    /// They do, and do not make one face.
    Apart,
    /// One face in their place, and the edges on its seams.
    One(Face, Vec<Shape>),
}

/// An edge as one of the faces has it.
struct Use {
    /// Which of the faces.
    face: usize,
    edge: Edge,
    curve: HCurve2d,
    first: f64,
    last: f64,
}

fn edges(s: &Shape) -> Vec<Edge> {
    let mut found = Vec::new();
    let mut ex = top_exp::Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Shape);
    while ex.more() {
        found.extend(crate::as_edge(ex.current()));
        ex.next();
    }
    found
}

/// What to add to the parameters of a point on `from` to have those on `to`. Surfaces of revolution may start
/// anywhere round their axis, cylinders and cones anywhere along it. `None` when that is not all.
fn shift(from: &(HSurface, Location), to: &(HSurface, Location)) -> Option<Vec2d> {
    if from.1 == to.1 && Arc::ptr_eq(&from.0, &to.0) {
        return Some(Vec2d::new(0.0, 0.0));
    }
    let point = |s: &(HSurface, Location), uv: Pnt2d| {
        Some(s.0.d0(uv.x(), uv.y()).ok()?.transformed(s.1.transformation()))
    };
    let start = Pnt2d::new(0.3, 0.2);
    let local = point(from, start)?.transformed(&to.1.transformation().inverted().ok()?);
    let there = ShapeAnalysisSurface::new(to.0.clone()).value_of_uv(local, precision::confusion());
    let snap = |d: f64| if d.abs() <= precision::p_confusion() { 0.0 } else { d };
    let turn = std::f64::consts::TAU;
    let du = there.x() - start.x();
    let by = Vec2d::new(snap(du - (du / turn).round() * turn), snap(there.y() - start.y()));
    [(0.3, 0.2), (1.9, -0.4), (4.1, 1.1), (5.7, 0.7)]
        .iter()
        .all(|&(u, v)| match (point(from, Pnt2d::new(u, v)), point(to, Pnt2d::new(u + by.x(), v + by.y()))) {
            (Some(p), Some(q)) => p.distance(&q) <= precision::confusion(),
            _ => false,
        })
        .then_some(by)
}

/// The edges of `faces` with their curves on `on`, those between two faces twice.
fn uses(faces: &[Shape], on: &(HSurface, Location)) -> Option<Vec<Use>> {
    let mut found = Vec::new();
    for (face, f) in faces.iter().enumerate() {
        if f.orientation() != faces[0].orientation() {
            return None;
        }
        let f = crate::as_face(f)?.oriented(Orientation::Forward);
        let (s, l) = tool::surface(&f);
        let by = shift(&(s?, l), on)?;
        let mut t = Trsf2d::new();
        t.set_translation(&by);
        for edge in edges(f.as_shape()) {
            let (Some(c), first, last, _) = tool::curve_on_surface(&edge, &f) else { return None };
            let curve = if by.x() == 0.0 && by.y() == 0.0 { c } else { Arc::new(c.transformed(&t).ok()?) };
            found.push(Use { face, edge, curve, first, last });
        }
    }
    Some(found)
}

/// Whether two curves of one edge are the same (`Some(false)`) or whole turns apart (`Some(true)`).
fn turns_apart(a: &Use, b: &Use, surface: &Surface) -> Option<bool> {
    let middle = |u: &Use| u.curve.d0((u.first + u.last) / 2.0).ok();
    let (p, q) = (middle(a)?, middle(b)?);
    // Parameters of points that are the same up to the tolerance of the edge.
    const NEAR: f64 = 1e-3;
    let mut apart = false;
    for (d, periodic, period) in [
        (p.x() - q.x(), surface.is_u_periodic(), surface.u_period()),
        (p.y() - q.y(), surface.is_v_periodic(), surface.v_period()),
    ] {
        let turns = match period {
            Ok(period) if periodic => (d / period).round() * period,
            _ => 0.0,
        };
        if (d - turns).abs() > NEAR {
            return None;
        }
        apart |= turns != 0.0;
    }
    Some(apart)
}

/// One face on `surface` in place of `faces`, when they go all the way round it.
pub(crate) fn union_closed_faces(
    faces: &[Shape],
    surface: &HSurface,
    location: &Location,
    tolerance: f64,
) -> ClosedUnion {
    if !surface.is_u_periodic() && !surface.is_v_periodic() {
        return ClosedUnion::NotClosed;
    }
    let Some(uses) = uses(faces, &(surface.clone(), location.clone())) else {
        return ClosedUnion::NotClosed;
    };
    let mut keys = IndexedMapOfShape::new();
    let mut by_edge: Vec<Vec<&Use>> = Vec::new();
    for u in &uses {
        let i = keys.add(u.edge.as_shape());
        if i > by_edge.len() {
            by_edge.push(Vec::new());
        }
        by_edge[i - 1].push(u);
    }
    let mut kept: Vec<&Vec<&Use>> = Vec::new();
    // The faces that hang together without a jump of the parameters, by the number of one of them.
    let mut group: Vec<usize> = (0..faces.len()).collect();
    let mut seams = Vec::new();
    for of_edge in &by_edge {
        match of_edge.as_slice() {
            [_] => kept.push(of_edge),
            [a, b] => match turns_apart(a, b, surface) {
                Some(true) if a.edge.orientation() != b.edge.orientation() => {
                    kept.push(of_edge);
                    seams.push(a.edge.as_shape().clone());
                }
                Some(false) => {
                    let (from, to) = (group[a.face], group[b.face]);
                    group.iter_mut().filter(|g| **g == from).for_each(|g| *g = to);
                }
                _ => return ClosedUnion::NotClosed,
            },
            _ => return ClosedUnion::NotClosed,
        }
    }
    // An open strip whose faces stand on different turns only looks closed.
    if seams.is_empty() || group.iter().any(|g| *g != group[0]) {
        return ClosedUnion::NotClosed;
    }
    match build(&kept, surface, location, tolerance) {
        Some(f) => ClosedUnion::One(f, seams),
        None => ClosedUnion::Apart,
    }
}

/// The degenerated edges, those that follow one another at a pole or an apex as one.
fn pole_edges(mut uses: Vec<&Use>, face: &Face) -> Option<Vec<Shape>> {
    let bb = Builder;
    let mut edges = Vec::new();
    while let Some(first) = uses.pop() {
        let vertex = top_exp::first_vertex(&first.edge, false);
        let (same, others): (Vec<&Use>, Vec<_>) = uses.into_iter().partition(|u| {
            top_exp::first_vertex(&u.edge, false).is_same(&vertex) && u.edge.orientation() == first.edge.orientation()
        });
        uses = others;
        // Along u at one v, all in the direction in which the first runs.
        let ends = |u: &Use| Some((u.curve.d0(u.first).ok()?, u.curve.d0(u.last).ok()?));
        let (start, end) = ends(first)?;
        let v = start.y();
        let forward = end.x() > start.x();
        let (mut lo, mut hi) = (start.x().min(end.x()), start.x().max(end.x()));
        let mut covered = hi - lo;
        for u in &same {
            let (p, q) = ends(u)?;
            if (p.y() - v).abs() > precision::p_confusion() || (q.x() > p.x()) != forward {
                return None;
            }
            lo = lo.min(p.x()).min(q.x());
            hi = hi.max(p.x()).max(q.x());
            covered += (q.x() - p.x()).abs();
        }
        if (hi - lo - covered).abs() > 1e-6 {
            return None;
        }
        let t = tool::tolerance_edge(&first.edge);
        let e = bb.make_edge_empty();
        bb.add(e.as_shape(), vertex.oriented(Orientation::Forward).as_shape()).ok()?;
        bb.add(e.as_shape(), vertex.oriented(Orientation::Reversed).as_shape()).ok()?;
        let line = Line2d::from_pnt_dir(Pnt2d::new(0.0, v), Dir2d::new(1.0, 0.0).ok()?);
        bb.update_edge_pcurve_face(&e, Some(Arc::new(Curve2d::Line(line))), face, t).ok()?;
        bb.range_face(&e, face, lo, hi).ok()?;
        bb.degenerated(&e, true).ok()?;
        let turned = first.edge.orientation() == Orientation::Reversed;
        edges.push(e.oriented(if turned == forward { Orientation::Reversed } else { Orientation::Forward }).into());
    }
    Some(edges)
}

fn build(kept: &[&Vec<&Use>], surface: &HSurface, location: &Location, tolerance: f64) -> Option<Face> {
    let bb = Builder;
    let face = bb.make_face_loc(Some(surface.clone()), location, tolerance);
    let (at_poles, kept): (Vec<&Vec<&Use>>, Vec<_>) =
        kept.iter().copied().partition(|of_edge| of_edge.len() == 1 && tool::degenerated(&of_edge[0].edge));
    let mut edges = pole_edges(at_poles.iter().map(|of_edge| of_edge[0]).collect(), &face)?;
    for of_edge in kept {
        let e = of_edge[0].edge.oriented(Orientation::Forward);
        let t = tool::tolerance_edge(&e);
        match of_edge.as_slice() {
            [one] => bb.update_edge_pcurve_face(&e, Some(one.curve.clone()), &face, t).ok()?,
            [a, b] => {
                let (f, r) = if a.edge.orientation() == Orientation::Forward { (a, b) } else { (b, a) };
                bb.update_edge_pcurves_face(&e, Some(f.curve.clone()), Some(r.curve.clone()), &face, t).ok()?;
            }
            _ => return None,
        }
        bb.range_face(&e, &face, of_edge[0].first, of_edge[0].last).ok()?;
        edges.extend(of_edge.iter().map(|u| u.edge.as_shape().clone()));
    }
    let mut build = BuilderFace::new();
    build.set_face(&face);
    build.set_shapes(edges.clone());
    build.perform();
    if build.has_errors() {
        return None;
    }
    let [one] = build.areas() else { return None };
    // Every edge has its place, or the face is not the union.
    (self::edges(one).len() == edges.len()).then(|| crate::as_face(one))?
}
