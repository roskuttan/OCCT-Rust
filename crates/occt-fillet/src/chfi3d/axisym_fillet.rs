// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Exact constant-radius fillets of the round edges between faces turned about one axis: planes, cylinders,
//! cones, spheres and toruses.
//!
//! In the half-plane through the axis the two faces are lines and circles, so the center of the rolling ball is
//! where their two offsets meet, and the blend is the torus (or sphere) of one arc turned about the axis. An edge
//! that is split round its circle is rounded in one piece, by one tool for the whole turn.
//!
//! What the boolean operation removed or added is checked against the exact volume of the turned profile, so a ball
//! that touches a face past its end, or runs into another part of the solid, is turned down and not built wrong.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::{CurveType, Plane, Surface, SurfaceType};
use occt_gp::{precision, Ax1, Ax3, Dir, Pnt, Vec3};
use occt_prim::MakeRevol;
use occt_topo::topods::face as to_face;
use occt_topo::{
    top_exp, Builder as BRepBuilder, Edge, Face, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum,
    Vertex,
};

use crate::chfi3d::general_builder::{
    add2, advance_history_shapes, ready_to_round, classify_4_sectors, dot2, finish, from_2d,
    make_arc_edge_on_plane, make_line_edge_on_plane, normalize2, polygon_signed_area, scale2, shape_volume, sub2,
    unwrap_single_solid,
};
use crate::chfi3d::solid_builder::{FilletEdgeSpec, FilletHistory};
use crate::error::{Error, Result};

const TOL: f64 = precision::confusion();

/// A point or direction in the half-plane: distance from the axis, height along it.
type Rz = (f64, f64);

/// A face in the half-plane.
#[derive(Clone, Copy)]
enum Meridian {
    /// Along the tangent of the face at the edge.
    Line,
    Arc { center: Rz, radius: f64 },
}

/// One of the two faces, seen from the edge.
#[derive(Clone, Copy)]
struct Side {
    curve: Meridian,
    /// Outward normal of the solid at the edge.
    normal: Rz,
    /// From the edge into the face.
    into: Rz,
}

/// The edges on one circle, all the way round.
struct Ring {
    center: Pnt,
    axis: Dir,
    start: Vec3,
    circle_radius: f64,
    radius: f64,
    turn: f64,
    edges: Vec<Edge>,
    faces: Vec<Face>,
    adaptors: (BRepAdaptorSurface, BRepAdaptorSurface),
}

fn norm(a: Rz) -> f64 {
    a.0.hypot(a.1)
}

fn cross(a: Rz, b: Rz) -> f64 {
    a.0 * b.1 - a.1 * b.0
}

/// The meridian of a face through the point `p` of the circle, and its unit normal there with either sign.
fn meridian(s: &BRepAdaptorSurface, ring_center: &Pnt, axis: &Dir, p: Rz) -> Option<(Meridian, Rz)> {
    let z = Vec3::from_dir(axis);
    // The height of a point of the axis, when `at` is one and `dir` is along it.
    let on_axis = |at: &Pnt, dir: Option<&Dir>| {
        if dir.is_some_and(|d| d.crossed_vec(axis).magnitude() > 1e-9) {
            return None;
        }
        let v = Vec3::from_points(ring_center, at);
        let h = v.dot(&z);
        (v.subtracted(&z.scaled(h)).magnitude() <= TOL).then_some(h)
    };
    let arc = |center: Rz, radius: f64| {
        let to = sub2(p, center);
        ((norm(to) - radius).abs() <= 10.0 * TOL).then(|| (Meridian::Arc { center, radius }, scale2(to, 1.0 / norm(to))))
    };
    match s.get_type() {
        SurfaceType::Plane => {
            let d = *s.plane().ok()?.axis().direction();
            (d.crossed_vec(axis).magnitude() <= 1e-9).then_some((Meridian::Line, (0.0, 1.0)))
        }
        SurfaceType::Cylinder => {
            let c = s.cylinder().ok()?;
            on_axis(c.location(), Some(c.axis().direction()))?;
            Some((Meridian::Line, (1.0, 0.0)))
        }
        SurfaceType::Cone => {
            let c = s.cone().ok()?;
            on_axis(c.location(), Some(c.axis().direction()))?;
            let apex = on_axis(&c.apex(), None)?;
            // The line from the apex to the edge.
            let along = normalize2(sub2(p, (0.0, apex))).ok()?;
            Some((Meridian::Line, (along.1, -along.0)))
        }
        SurfaceType::Sphere => {
            let c = s.sphere().ok()?;
            arc((0.0, on_axis(c.location(), None)?), c.radius())
        }
        SurfaceType::Torus => {
            let c = s.torus().ok()?;
            let h = on_axis(c.location(), Some(c.axis().direction()))?;
            arc((c.major_radius(), h), c.minor_radius())
        }
        _ => None,
    }
}

/// `Dir ^ Dir` as a vector, zero for parallel directions.
trait CrossedVec {
    fn crossed_vec(&self, o: &Dir) -> Vec3;
}

impl CrossedVec for Dir {
    fn crossed_vec(&self, o: &Dir) -> Vec3 {
        Vec3::from_dir(self).crossed(&Vec3::from_dir(o))
    }
}

/// The rings that `specs` make up, None when one of the edges is not part of a whole ring this module is for.
fn rings(input: &Shape, specs: &[FilletEdgeSpec]) -> Option<Vec<Ring>> {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut rings: Vec<Ring> = Vec::new();
    for sp in specs {
        if sp.variable {
            return None;
        }
        let curve = BRepAdaptorCurve::new(&sp.edge).ok()?;
        if curve.get_type() != CurveType::Circle {
            return None;
        }
        let circle = curve.circle().ok()?;
        let turn = (curve.last_parameter() - curve.first_parameter()).abs();
        let known = rings.iter_mut().find(|r| {
            r.center.distance(circle.location()) <= TOL
                && (r.circle_radius - circle.radius()).abs() <= TOL
                && r.axis.crossed_vec(circle.axis().direction()).magnitude() <= 1e-9
        });
        if known.as_ref().is_some_and(|r| r.edges.iter().any(|e| e.is_same(&sp.edge))) {
            continue;
        }
        let [a, b] = ef.seek(sp.edge.as_shape())?.as_slice() else { return None };
        if a.is_same(b) {
            return None;
        }
        let faces = [to_face(a).ok()?, to_face(b).ok()?];
        match known {
            Some(r) => {
                if r.radius != sp.r1 {
                    return None;
                }
                r.turn += turn;
                r.edges.push(sp.edge.clone());
                r.faces.extend(faces);
            }
            None => rings.push(Ring {
                center: *circle.location(),
                axis: *circle.axis().direction(),
                start: Vec3::from_dir(circle.x_axis().direction()),
                circle_radius: circle.radius(),
                radius: sp.r1,
                turn,
                edges: vec![sp.edge.clone()],
                adaptors: (
                    BRepAdaptorSurface::new(&faces[0], false).ok()?,
                    BRepAdaptorSurface::new(&faces[1], false).ok()?,
                ),
                faces: faces.into(),
            }),
        }
    }
    let curved = |s: &BRepAdaptorSurface| matches!(s.get_type(), SurfaceType::Sphere | SurfaceType::Torus);
    let needed = rings.iter().any(|r| r.edges.len() > 1 || curved(&r.adaptors.0) || curved(&r.adaptors.1));
    (needed && rings.iter().all(|r| (r.turn - TAU).abs() < 1e-7 && r.radius > 1e-6)).then_some(rings)
}

/// The two faces of a ring from its edge, and whether the edge is convex.
fn sides(input: &Shape, ring: &Ring) -> Option<([Side; 2], bool)> {
    let p = (ring.circle_radius, 0.0);
    let (c1, n1) = meridian(&ring.adaptors.0, &ring.center, &ring.axis, p)?;
    let (c2, n2) = meridian(&ring.adaptors.1, &ring.center, &ring.axis, p)?;
    // Every piece of the ring must lie on the same two surfaces.
    for f in &ring.faces[2..] {
        let s = BRepAdaptorSurface::new(f, false).ok()?;
        let (c, n) = meridian(&s, &ring.center, &ring.axis, p)?;
        let same = |c0: &Meridian, n0: Rz| {
            cross(n, n0).abs() <= 1e-9
                && match (c, c0) {
                    (Meridian::Line, Meridian::Line) => true,
                    (Meridian::Arc { center, radius }, Meridian::Arc { center: c0, radius: r0 }) => {
                        norm(sub2(center, *c0)) <= 10.0 * TOL && (radius - r0).abs() <= 10.0 * TOL
                    }
                    _ => false,
                }
        };
        if !same(&c1, n1) && !same(&c2, n2) {
            return None;
        }
    }
    if cross(n1, n2).abs() < 1e-4 {
        return None;
    }
    let z = Vec3::from_dir(&ring.axis);
    let y = z.crossed(&ring.start);
    let mut clf = SolidClassifier::new(input).ok()?;
    let eps = (0.02 * ring.circle_radius.min(ring.radius)).clamp(1e-4, 0.05);
    [0.7_f64, 1.9, 3.3, 5.1].iter().find_map(|t| {
        let r = ring.start.scaled(occt_libm::cos(*t)).added(&y.scaled(occt_libm::sin(*t)));
        let to_3d = |v: Rz| r.scaled(v.0).added(&z.scaled(v.1));
        let at = ring.center.translated(&r.scaled(ring.circle_radius));
        let (convex, a, b) = classify_4_sectors(&mut clf, &[at], to_3d(n1), to_3d(n2), eps)?;
        let to_rz = |v: Vec3| (v.dot(&r), v.dot(&z));
        let (a, b) = (to_rz(a), to_rz(b));
        // Into a face the solid's other face falls away at a convex edge and rises at a concave one.
        let into = |n: Rz, other: Rz| {
            let t = (-n.1, n.0);
            if (dot2(t, other) < 0.0) == convex {
                t
            } else {
                scale2(t, -1.0)
            }
        };
        Some(([
            Side { curve: c1, normal: a, into: into(a, b) },
            Side { curve: c2, normal: b, into: into(b, a) },
        ], convex))
    })
}

impl Side {
    /// The face moved by `d` along its outward normal: a point and direction, or a center and radius.
    fn offset(&self, p: Rz, d: f64) -> Option<Side> {
        match self.curve {
            Meridian::Line => Some(*self),
            Meridian::Arc { center, radius } => {
                let outward = dot2(self.normal, sub2(p, center)) > 0.0;
                let radius = if outward { radius + d } else { radius - d };
                (radius > 1e-6).then_some(Side { curve: Meridian::Arc { center, radius }, ..*self })
            }
        }
    }

    /// The point of the face nearest to `c`, the center of a ball that touches it.
    fn contact(&self, p: Rz, c: Rz) -> Option<Rz> {
        match self.curve {
            Meridian::Line => Some(add2(c, scale2(self.normal, dot2(sub2(p, c), self.normal)))),
            Meridian::Arc { center, radius } => {
                let to = normalize2(sub2(c, center)).ok()?;
                Some(add2(center, scale2(to, radius)))
            }
        }
    }

    /// The outward normal at the point `t` of the face.
    fn normal_at(&self, p: Rz, t: Rz) -> Rz {
        match self.curve {
            Meridian::Line => self.normal,
            Meridian::Arc { center, radius } => {
                let n = scale2(sub2(t, center), 1.0 / radius);
                if dot2(self.normal, sub2(p, center)) > 0.0 {
                    n
                } else {
                    scale2(n, -1.0)
                }
            }
        }
    }
}

/// Where the two offset faces meet: up to two points.
fn meet(p: Rz, a: &Side, b: &Side, d: f64) -> Vec<Rz> {
    let on = |s: &Side| add2(p, scale2(s.normal, d));
    let line_circle = |l: &Side, c: Rz, r: f64| {
        let (q, t) = (on(l), l.into);
        let m = dot2(sub2(c, q), t);
        let foot = add2(q, scale2(t, m));
        let h2 = r * r - norm(sub2(foot, c)).powi(2);
        if h2 < 0.0 {
            return Vec::new();
        }
        let h = h2.sqrt();
        vec![add2(foot, scale2(t, h)), sub2(foot, scale2(t, h))]
    };
    match (a.curve, b.curve) {
        (Meridian::Line, Meridian::Line) => {
            let (qa, qb) = (on(a), on(b));
            let k = cross(sub2(qb, qa), b.into) / cross(a.into, b.into);
            vec![add2(qa, scale2(a.into, k))]
        }
        (Meridian::Line, Meridian::Arc { center, radius }) => line_circle(a, center, radius),
        (Meridian::Arc { center, radius }, Meridian::Line) => line_circle(b, center, radius),
        (Meridian::Arc { center: c1, radius: r1 }, Meridian::Arc { center: c2, radius: r2 }) => {
            let v = sub2(c2, c1);
            let l = norm(v);
            if l < 1e-9 {
                return Vec::new();
            }
            let x = (l * l + r1 * r1 - r2 * r2) / (2.0 * l);
            let h2 = r1 * r1 - x * x;
            if h2 < 0.0 {
                return Vec::new();
            }
            let (u, h) = (scale2(v, 1.0 / l), h2.sqrt());
            let foot = add2(c1, scale2(u, x));
            vec![add2(foot, (-u.1 * h, u.0 * h)), sub2(foot, (-u.1 * h, u.0 * h))]
        }
    }
}

/// A piece of a profile: a line, or an arc of less than half a turn.
#[derive(Clone, Copy)]
struct Piece {
    from: Rz,
    to: Rz,
    arc: Option<(Rz, f64)>,
}

impl Piece {
    fn middle(&self) -> Rz {
        let m = scale2(add2(self.from, self.to), 0.5);
        match self.arc {
            None => m,
            Some((c, r)) => {
                let to = sub2(m, c);
                add2(c, scale2(to, r / norm(to)))
            }
        }
    }

    /// The integral of r² dz along the piece.
    fn moment(&self) -> f64 {
        let Some((c, r)) = self.arc else {
            let (a, b) = (self.from.0, self.to.0);
            return (self.to.1 - self.from.1) * (a * a + a * b + b * b) / 3.0;
        };
        let (a, b) = (sub2(self.from, c), sub2(self.to, c));
        let (t0, dt) = (a.1.atan2(a.0), cross(a, b).atan2(dot2(a, b)));
        // The integral of (c + r cos t)² r cos t dt.
        let f = |t: f64| {
            let (s, k) = occt_libm::sin_cos(t);
            r * (c.0 * c.0 * s + 2.0 * c.0 * r * (t + s * k) / 2.0 + r * r * (s - s * s * s / 3.0))
        };
        f(t0 + dt) - f(t0)
    }
}

/// The volume of a closed profile turned about the axis.
fn turned_volume(profile: &[Piece]) -> f64 {
    (std::f64::consts::PI * profile.iter().map(Piece::moment).sum::<f64>()).abs()
}

/// The tool of a ring, its blend face, and the exact volume between the blend and the two faces.
fn ring_tool(ring: &Ring, sides: &[Side; 2], convex: bool) -> Result<Option<(Shape, Shape, f64)>> {
    let p = (ring.circle_radius, 0.0);
    let r = ring.radius;
    // The ball rolls inside the solid along a convex edge and outside it along a concave one.
    let d = if convex { -r } else { r };
    let [a, b] = sides;
    let (Some(oa), Some(ob)) = (a.offset(p, d), b.offset(p, d)) else {
        return Ok(None);
    };
    let touches = |c: &Rz| {
        let (ta, tb) = (a.contact(p, *c)?, b.contact(p, *c)?);
        let ahead = |s: &Side, t: Rz| dot2(sub2(t, p), s.into) > 1e-6;
        let fits = (norm(sub2(ta, *c)) - r).abs() < 1e-6 * r.max(1.0) && (norm(sub2(tb, *c)) - r).abs() < 1e-6 * r.max(1.0);
        (ahead(a, ta) && ahead(b, tb) && fits && ta.0 > 1e-6 && tb.0 > 1e-6).then_some((*c, ta, tb))
    };
    let near = |c: &Rz| norm(sub2(*c, p));
    let Some((c, ta, tb)) = meet(p, &oa, &ob, d)
        .iter()
        .filter_map(touches)
        .min_by(|x, y| near(&x.0).total_cmp(&near(&y.0)))
    else {
        return Ok(None);
    };

    let along = |s: &Side, from: Rz, to: Rz| Piece {
        from,
        to,
        arc: match s.curve {
            Meridian::Line => None,
            Meridian::Arc { center, radius } => Some((center, radius)),
        },
    };
    let blend = Piece { from: tb, to: ta, arc: Some((c, r)) };
    let volume = turned_volume(&[along(a, ta, p), along(b, p, tb), blend]);

    // The tool goes on past the two faces by a margin, so that it meets the solid in the two circles alone.
    let m = (0.1 * norm(sub2(ta, p)).min(norm(sub2(tb, p)))).min(0.05 * r);
    let m = if convex { m } else { -m };
    let out = |s: &Side, t: Rz| add2(t, scale2(s.normal_at(p, t), m));
    let shifted = |s: &Side| s.offset(p, m);
    let (Some(sa), Some(sb)) = (shifted(a), shifted(b)) else {
        return Ok(None);
    };
    let tip = add2(p, scale2(normalize2(add2(a.normal, b.normal))?, m));
    let line = |from: Rz, to: Rz| Piece { from, to, arc: None };
    let (pa, ca, cb, pb) = (out(a, ta), out(a, p), out(b, p), out(b, tb));
    let mut profile = vec![
        line(ta, pa),
        along(&sa, pa, ca),
        line(ca, tip),
        line(tip, cb),
        along(&sb, cb, pb),
        line(pb, tb),
        blend,
    ];
    if profile.iter().any(|q| q.from.0 <= 1e-6 || q.middle().0 <= 1e-6) {
        return Ok(None);
    }
    let outline: Vec<Rz> = profile.iter().flat_map(|q| [q.from, q.middle()]).collect();
    let mut blend_at = profile.len() - 1;
    if polygon_signed_area(&outline) < 0.0 {
        profile.reverse();
        for q in &mut profile {
            std::mem::swap(&mut q.from, &mut q.to);
        }
        blend_at = 0;
    }

    // X away from the axis and Y along it.
    let z = Vec3::from_dir(&ring.axis);
    let pos = Ax3::new(ring.center, Dir::from_vec(ring.start.crossed(&z))?, Dir::from_vec(ring.start)?)?;
    let (x, y) = (Vec3::from_dir(pos.x_direction()), Vec3::from_dir(pos.y_direction()));
    let bb = BRepBuilder;
    let face = bb.make_face(Some(Arc::new(Surface::Plane(Plane::new(pos)))), TOL);
    let vertices: Vec<Vertex> = profile.iter().map(|q| bb.make_vertex(&from_2d(&ring.center, &x, &y, q.from), TOL)).collect();
    let wire = bb.make_wire();
    let mut blend_edge = None;
    for (i, q) in profile.iter().enumerate() {
        let (v1, v2) = (&vertices[i], &vertices[(i + 1) % profile.len()]);
        let e = match q.arc {
            None => make_line_edge_on_plane(&bb, v1, v2, &face, &pos)?,
            Some((c, r)) => make_arc_edge_on_plane(&bb, v1, v2, q.from, q.middle(), q.to, c, r, &face, &pos)?,
        };
        bb.add(&wire, &e)?;
        if i == blend_at {
            blend_edge = Some(e);
        }
    }
    wire.set_closed(true);
    bb.add(&face, &wire)?;
    occt_prim::builder::update_face(&face);
    let revol = MakeRevol::full(face.as_shape(), &Ax1::new(ring.center, ring.axis), true)
        .map_err(|e| Error::Message(e.to_string()))?;
    let blend_face = blend_edge.and_then(|e| revol.generated(e.as_shape()).into_iter().next());
    let Some(blend_face) = blend_face else {
        return Ok(None);
    };
    let tool = revol.shape().clone();
    let tool = if shape_volume(&tool) < 0.0 { tool.reversed() } else { tool };
    Ok(Some((tool, blend_face, volume)))
}

/// Rounds the edges `specs` when they make up whole rings between turned faces; None leaves them to the general
/// builder.
pub(crate) fn try_build_axisymmetric_fillet(
    input: &Shape,
    specs: &[FilletEdgeSpec],
) -> Result<Option<(Shape, FilletHistory)>> {
    let Some(rings) = rings(input, specs) else {
        return Ok(None);
    };
    let mut tools = Vec::new();
    for ring in &rings {
        let Some((sides, convex)) = sides(input, ring) else {
            return Ok(None);
        };
        let Some(tool) = ring_tool(ring, &sides, convex)? else {
            return Ok(None);
        };
        tools.push((ring, convex, tool));
    }

    let (mut current, baked) = ready_to_round(&unwrap_single_solid(input.clone())?)?;
    let mut generated: Vec<(Shape, Vec<Shape>)> = Vec::new();
    let mut modified: Vec<(Shape, Vec<Shape>)> = Vec::new();
    for f in rings.iter().flat_map(|r| &r.faces) {
        if modified.iter().any(|(s, _)| s.is_same(f.as_shape())) {
            continue;
        }
        let now = baked.seek(&f.as_shape().oriented(Orientation::Forward)).cloned();
        modified.push((f.as_shape().clone(), vec![now.unwrap_or_else(|| f.as_shape().clone())]));
    }
    for (ring, convex, (tool, blend, volume)) in tools {
        let before = shape_volume(&current);
        // The two operations have one set of methods and no common type.
        macro_rules! apply {
            ($op:expr) => {{
                let op = $op;
                if !op.is_done() || op.has_errors() || op.shape().is_null() {
                    return Ok(None);
                }
                for (_, shapes) in generated.iter_mut().chain(&mut modified) {
                    advance_history_shapes(shapes, |s| op.modified(s).to_vec(), |s| op.is_deleted(s));
                }
                let mut faces = vec![blend];
                advance_history_shapes(&mut faces, |s| op.modified(s).to_vec(), |s| op.is_deleted(s));
                (op.shape().clone(), faces)
            }};
        }
        let (next, faces) =
            if convex { apply!(Cut::new(current.clone(), tool)) } else { apply!(Fuse::new(current.clone(), tool)) };
        let Ok(next) = unwrap_single_solid(next) else {
            return Ok(None);
        };
        let change = shape_volume(&next) - before;
        let expected = if convex { -volume } else { volume };
        if (change - expected).abs() > 1e-4 * volume + 1e-7 * before.abs() {
            return Ok(None);
        }
        generated.extend(ring.edges.iter().map(|e| (e.as_shape().clone(), faces.clone())));
        current = next;
    }
    Ok(finish(current, generated, modified).ok())
}
