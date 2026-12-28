// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Blends with a section of their own all around a flat face whose walls stand upright on it, as
//! around the top of an extruded shape or the floor of a pocket.
//!
//! With `P(t)` the outline, `N(t)` the direction into the face square to it and `h` the one along
//! the walls, the blend is
//!
//! ```text
//! S(t, s) = P(t) + a(s)·d·N(t) + b(s)·d·h = (1 − a(s))·P(t) + a(s)·O(t) + b(s)·d·h
//! ```
//!
//! where `(a, b)` is the section and `O = P + d·N` the outline moved inward by the setback. Beside
//! straight and round walls that is an extrusion or a surface of revolution. Beside any other wall
//! only `O` is not a spline of its own accord: it is interpolated on the outline's own knots, which
//! keep `P` exact, until it is close enough, and the surface follows from its poles. No Boolean
//! takes part. In every plane square to the outline the section is just the one asked for.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, Curve, GeomCurve, GeomSurface, HCurve, Line, Surface,
    SurfaceOfLinearExtrusion, SurfaceOfRevolution,
};
use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec2d, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::{edge as to_edge, Iterator as TIterator};
use occt_topo::{top_exp, Builder as BRepBuilder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex};

use super::blend_section::{BlendSection, SectionNet};
use super::corner_network::check_loops;
use super::section_body::{outline, same, Solid};
use super::section_corner::{edge_on, exchange, line2, section_curve};
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
/// How close the moved outline has to be to the true one.
const CLOSE: f64 = 1e-8;
const SHORT: f64 = 1e-6;

/// The blends around one outline of a face.
pub(crate) struct Built {
    pub shape: Shape,
    /// Each edge of the outline and its blend's face.
    pub blends: Vec<(Shape, Shape)>,
    pub changed: Vec<(Shape, Shape)>,
}

/// One edge of the outline.
struct Part {
    side: usize,
    c: HCurve,
    t: [f64; 2],
    /// Whether the flat face goes along it forward.
    fwd: bool,
    wall: usize,
    /// Where `c` is the wall's own curve: its first parameter at `t[0]`, which way that goes, and the second.
    own: Option<(f64, f64, f64)>,
}

/// The outline's curve as the wall has it, if the wall is a curve moved along `n`. An edge that comes
/// out of a Boolean only follows it closely, with a direction that wavers too much to be moved.
fn take_from_wall(p: &mut Part, wall: &Face, e: &Edge) -> Result<()> {
    let (Some(s), _) = brep_tool::surface(wall) else { return Ok(()) };
    let Surface::LinearExtrusion(x) = &*s else { return Ok(()) };
    if matches!(&*p.c, Curve::Line(_) | Curve::Circle(_)) {
        return Ok(());
    }
    let (Some(pc), a, b, _) = brep_tool::curve_on_surface(e, &wall.oriented(Orientation::Forward)) else { return Ok(()) };
    if (a - p.t[0]).abs().max((b - p.t[1]).abs()) > 1e-9 {
        return Ok(());
    }
    let mut c = (**x.basis_curve()).clone();
    let (first, last) = (c.first_parameter(), c.last_parameter());
    let snap = |u: f64| [first, last].into_iter().find(|w| (u - w).abs() < 1e-6 * (last - first)).unwrap_or(u);
    let (from, to) = (pc.value(a)?, pc.value(b)?);
    let (u0, u1) = (snap(from.x()), snap(to.x()));
    if (u1 - u0).abs() < SHORT {
        return Ok(());
    }
    let near = brep_tool::tolerance_edge(e).max(TOL) * 10.0;
    for i in 0..=32 {
        let t = a + (b - a) * f64::from(i) / 32.0;
        let uv = pc.value(t)?;
        if (uv.y() - from.y()).abs() > near || s.value(uv.x(), from.y())?.distance(&p.c.value(t)?) > near {
            return Ok(());
        }
    }
    c.translate(&Vec3::from_dir(x.direction()).scaled(from.y()))?;
    let way = (u1 - u0).signum();
    if way < 0.0 {
        p.t = [c.reversed_parameter(u0), c.reversed_parameter(u1)];
        c = c.reversed();
    } else {
        p.t = [u0, u1];
    }
    p.c = Arc::new(c);
    p.own = Some((u0, way, from.y()));
    Ok(())
}

/// Into the face, square to the outline, at a parameter of a part.
fn inward(p: &Part, n: &Vec3, t: f64) -> Result<Vec3> {
    let d = p.c.d1(t)?.d1.normalized()?;
    let w = n.crossed(&d);
    Ok(if p.fwd { w } else { w.reversed() })
}

/// Blends the outline that consists of `wanted` edges, or the first such one, with setback `d`.
/// `None` if there is none of this kind.
pub(crate) fn build(shape: &Shape, wanted: &[Edge], section: &BlendSection, d: f64) -> Result<Option<Built>> {
    let net = section.net(FRAC_PI_2)?;
    if !net.close_to(&net.swapped()) {
        return Ok(None);
    }
    let solid = Solid::read(shape)?;
    for face in 0..solid.faces.len() {
        if solid.faces[face].normal.is_none() {
            continue;
        }
        let mut wires = TIterator::new(&solid.faces[face].f.as_shape().oriented(Orientation::Forward), true, true);
        while wires.more() {
            let w = wires.value().clone();
            wires.next();
            if w.shape_type() != ShapeEnum::Wire {
                continue;
            }
            let mut edges = Vec::new();
            let mut it = TIterator::new(&w, true, true);
            while it.more() {
                edges.push(to_edge(it.value())?);
                it.next();
            }
            let asked = |e: &Edge| wanted.iter().any(|x| x.as_shape().is_same(e.as_shape()));
            if edges.is_empty() || !edges.iter().all(asked) {
                continue;
            }
            if let Some(done) = around(shape, &solid, face, &edges, &net, d)? {
                return Ok(Some(done));
            }
        }
    }
    Ok(None)
}

/// A vertex of the outline: what takes its place on the face and on the wall, and the section between.
struct Post {
    v: Vertex,
    on_face: Vertex,
    on_wall: Vertex,
    section: Edge,
}

fn around(shape: &Shape, solid: &Solid, face: usize, edges: &[Edge], net: &SectionNet, d: f64) -> Result<Option<Built>> {
    let bb = BRepBuilder;
    let Some(n) = solid.faces[face].normal else { return Ok(None) };
    let mut parts = Vec::with_capacity(edges.len());
    for e in edges {
        let Some(side) = solid.sides.iter().position(|s| s.e.as_shape().is_same(e.as_shape())) else { return Ok(None) };
        let s = &solid.sides[side];
        let (Some(c), t0, t1) = brep_tool::curve_transformed(&s.e)? else { return Ok(None) };
        let [(a, x), (b, y)] = s.faces[..] else { return Ok(None) };
        let (wall, fwd) = if a == face { (b, x) } else { (a, y) };
        if wall == face || !is_upright(&solid.faces[wall].f, &n) {
            return Ok(None);
        }
        let mut p = Part { side, c, t: [t0, t1], fwd, wall, own: None };
        take_from_wall(&mut p, &solid.faces[wall].f, &s.e)?;
        parts.push(p);
    }

    // The posts: at each vertex the two parts go on into each other, and one upright edge starts.
    let mut posts: Vec<Post> = Vec::with_capacity(parts.len());
    let mut kept: Vec<(usize, Edge)> = Vec::new();
    let mut down: Option<Vec3> = None;
    for v in parts.iter().flat_map(|p| &solid.sides[p.side].v) {
        if posts.iter().any(|p| same(&p.v, v)) {
            continue;
        }
        let (mut into, mut ends) = (Vec::with_capacity(2), Vec::with_capacity(2));
        for p in &parts {
            for k in 0..2 {
                if same(&solid.sides[p.side].v[k], v) {
                    into.push(inward(p, &n, p.t[k])?);
                    ends.push(p.c.value(p.t[k])?);
                }
            }
        }
        let here = solid.at(v);
        let rest: Vec<usize> = here.iter().copied().filter(|s| parts.iter().all(|p| p.side != *s)).collect();
        let ([x, y], [post]) = (&into[..], &rest[..]) else { return Ok(None) };
        if x.subtracted(y).magnitude() * d > TOL || ends[0].distance(&ends[1]) > TOL {
            return Ok(None);
        }
        let Some(h) = solid.away(*post, v) else { return Ok(None) };
        if h.crossed(&n).magnitude() > 1e-9 || down.is_some_and(|o| o.dot(&h) < 0.0) {
            return Ok(None);
        }
        down = Some(h);
        let at = ends[0];
        let (x, y) = (x.added(y).normalized()?.scaled(d), h.scaled(d));
        let on_face = bb.make_vertex(&at.translated(&x), TOL);
        let on_wall = bb.make_vertex(&at.translated(&y), TOL);
        let section = edge_on(Curve::Bezier(section_curve(net, &at, &x, &y)?), (0.0, 1.0), &on_face, &on_wall)?;
        posts.push(Post { v: v.clone(), on_face, on_wall, section });
    }
    let Some(h) = down else { return Ok(None) };
    // Up to the wall's other end: the upright edges get shorter.
    for (i, s) in solid.sides.iter().enumerate() {
        if parts.iter().any(|p| p.side == i) {
            continue;
        }
        let end = |k: usize| posts.iter().find(|p| same(&p.v, &s.v[k]));
        let new = [end(0), end(1)];
        if new.iter().all(Option::is_none) {
            continue;
        }
        let Some(e) = shorter(&s.e, &s.v, new, d)? else { return Ok(None) };
        kept.push((i, e));
    }
    if !is_clear(solid, &parts, &n, &h, d)? {
        return Ok(None);
    }

    // The two sides of each blend, and its face.
    let (mut on_face, mut on_wall, mut blends) = (Vec::new(), Vec::new(), Vec::new());
    for p in &parts {
        let [a, b] = [0, 1].map(|k| posts.iter().find(|q| same(&q.v, &solid.sides[p.side].v[k])).expect("each vertex has a post"));
        let Some(blend) = Sheet::beside(p, &n, &h, net, d)? else { return Ok(None) };
        let range = (p.t[0], p.t[1]);
        let o = edge_on(blend.moved, range, &a.on_face, &b.on_face)?;
        let mut low = (*p.c).clone();
        low.translate(&h.scaled(d))?;
        let w = edge_on(low, range, &a.on_wall, &b.on_wall)?;
        let Some(pc) = lowered(p, &solid.faces[p.wall].f, &solid.sides[p.side].e, &h.scaled(d))? else { return Ok(None) };
        if let Some(pc) = pc {
            bb.update_edge_pcurve_face(&w, Some(pc), &solid.faces[p.wall].f, TOL)?;
            bb.range(&w, p.t[0], p.t[1], false)?;
        }
        let f = bb.make_face(Some(Arc::new(blend.surf)), TOL);
        let along_u = blend.along_u;
        let uv = |t: f64, s: f64| if along_u { (t, s) } else { (s, t) };
        for (e, s) in [(&o, 0.0), (&w, 1.0)] {
            bb.update_edge_pcurve_face(e, Some(line2(uv(0.0, s), uv(1.0, 0.0))?), &f, TOL)?;
            bb.range(e, p.t[0], p.t[1], false)?;
        }
        let across = |t: f64| line2(uv(t, 0.0), uv(0.0, 1.0));
        if same(&a.v, &b.v) {
            // An outline of one edge: the blend closes on itself there. The section is gone along
            // forward at the end where the wire has it so.
            let (fwd, back) = if along_u { (p.t[1], p.t[0]) } else { (p.t[0], p.t[1]) };
            bb.update_edge_pcurves_face(&a.section, Some(across(fwd)?), Some(across(back)?), &f, TOL)?;
            bb.range(&a.section, 0.0, 1.0, false)?;
        } else {
            for (e, t) in [(&a.section, p.t[0]), (&b.section, p.t[1])] {
                bb.update_edge_pcurve_face(e, Some(across(t)?), &f, TOL)?;
                bb.range(e, 0.0, 1.0, false)?;
            }
        }
        // Counter-clockwise in (t, s), which is clockwise where the surface has them the other way round.
        let wire = bb.make_wire();
        let turn = [(&o, true), (&b.section, true), (&w, false), (&a.section, false)];
        for i in 0..4 {
            let (e, fwd) = if along_u { turn[i] } else { (turn[3 - i].0, !turn[3 - i].1) };
            let o = if fwd { Orientation::Forward } else { Orientation::Reversed };
            bb.add(wire.as_shape(), &e.as_shape().oriented(o))?;
        }
        wire.as_shape().set_closed(true);
        bb.add(f.as_shape(), wire.as_shape())?;
        occt_prim::builder::update_face(&f);
        // Along the flat face it goes the other way than that face does.
        let out = if p.fwd == along_u { Orientation::Reversed } else { Orientation::Forward };
        blends.push((solid.sides[p.side].e.as_shape().clone(), f.as_shape().oriented(out)));
        on_face.push(o);
        on_wall.push(w);
    }

    let mut changed = Vec::new();
    for (i, f) in solid.faces.iter().enumerate() {
        let new = |side: usize| {
            if let Some(k) = parts.iter().position(|p| p.side == side) {
                return Some(if i == face { &on_face[k] } else { &on_wall[k] });
            }
            kept.iter().find(|k| k.0 == side).map(|k| &k.1)
        };
        if !(0..solid.sides.len()).any(|s| solid.sides[s].faces.iter().any(|x| x.0 == i) && new(s).is_some()) {
            continue;
        }
        let made = outline(solid, &f.f, new, &[])?;
        if check_loops(&made, &f.f).is_err() {
            return Ok(None);
        }
        changed.push((f.f.as_shape().clone(), made.as_shape().clone()));
    }
    let beside = solid.faces[face].f.as_shape();
    let more: Vec<(Shape, Shape)> = blends.iter().map(|b| (b.1.clone(), beside.clone())).collect();
    let Some(shape) = exchange(shape, &changed, &more)? else { return Ok(None) };
    Ok(Some(Built { shape, blends, changed }))
}

/// Whether a wall is the same all along `n`.
fn is_upright(f: &Face, n: &Vec3) -> bool {
    let (Some(s), loc) = brep_tool::surface(f) else { return false };
    if !loc.is_identity() || !f.as_shape().location().is_identity() {
        return false;
    }
    let along = |d: &Dir| Vec3::from_dir(d).crossed(n).magnitude() < 1e-9;
    match &*s {
        Surface::Plane(p) => Vec3::from_dir(p.position().direction()).dot(n).abs() < 1e-9,
        Surface::Cylinder(c) => along(c.position().direction()),
        Surface::LinearExtrusion(e) => along(e.direction()),
        _ => false,
    }
}

/// An edge along the wall whose ends in `new` have moved by `d` along it.
fn shorter(e: &Edge, v: &[Vertex; 2], new: [Option<&Post>; 2], d: f64) -> Result<Option<Edge>> {
    let bb = BRepBuilder;
    let (Some(c), t0, t1) = brep_tool::curve_transformed(e)? else { return Ok(None) };
    if !matches!(&*c, Curve::Line(_)) {
        return Ok(None);
    }
    let a = new[0].map_or(t0, |_| t0 + d);
    let b = new[1].map_or(t1, |_| t1 - d);
    if b - a < SHORT {
        return Ok(None);
    }
    let out = to_edge(&e.as_shape().oriented(Orientation::Forward).empty_copied())?;
    let end = |k: usize| new[k].map_or(&v[k], |p| &p.on_wall).clone();
    bb.add(out.as_shape(), &end(0).as_shape().oriented(Orientation::Forward))?;
    bb.add(out.as_shape(), &end(1).as_shape().oriented(Orientation::Reversed))?;
    bb.range(&out, a, b, false)?;
    Ok(Some(out))
}

/// The outline's curve on its wall, moved by `by` along the wall. A flat wall needs none.
#[allow(clippy::option_option)]
fn lowered(p: &Part, wall: &Face, e: &Edge, by: &Vec3) -> Result<Option<Option<HCurve2d>>> {
    let (Some(s), _) = brep_tool::surface(wall) else { return Ok(None) };
    let up = match &*s {
        Surface::Plane(_) => return Ok(Some(None)),
        Surface::Cylinder(c) => *c.position().direction(),
        Surface::LinearExtrusion(e) => *e.direction(),
        _ => return Ok(None),
    };
    let [a, b] = p.t;
    let mut pc = if let Some((u, way, v)) = p.own {
        (*line2((u - way * a, v), (way, 0.0))?).clone()
    } else {
        let (Some(pc), first, last, _) = brep_tool::curve_on_surface(e, &wall.oriented(Orientation::Forward)) else { return Ok(None) };
        if (a - first).abs().max((b - last).abs()) > 1e-9 {
            return Ok(None);
        }
        (*pc).clone()
    };
    pc.translate(&Vec2d::new(0.0, by.dot(&Vec3::from_dir(&up))))?;
    for i in 0..=8 {
        let t = a + (b - a) * f64::from(i) / 8.0;
        let uv = pc.value(t)?;
        if s.value(uv.x(), uv.y())?.distance(&p.c.value(t)?.translated(by)) > TOL {
            return Ok(None);
        }
    }
    Ok(Some(Some(Arc::new(pc))))
}

/// Whether no other edge comes into the space between the blends and the outline.
fn is_clear(solid: &Solid, parts: &[Part], n: &Vec3, h: &Vec3, d: f64) -> Result<bool> {
    const N: usize = 48;
    let mut outline: Vec<(Pnt, Vec3, f64)> = Vec::new();
    for p in parts {
        let step = (p.t[1] - p.t[0]) / N as f64;
        for i in 0..=N {
            let t = p.t[0] + step * i as f64;
            let q = p.c.d1(t)?;
            outline.push((q.p, inward(p, n, t)?, q.d1.magnitude() * step.abs()));
        }
    }
    for (i, s) in solid.sides.iter().enumerate() {
        if parts.iter().any(|p| p.side == i) {
            continue;
        }
        let (Some(c), t0, t1) = brep_tool::curve_transformed(&s.e)? else { continue };
        for k in 0..=32 {
            let q = c.value(t0 + (t1 - t0) * f64::from(k) / 32.0)?;
            let b = Vec3::from_points(&outline[0].0, &q).dot(h) / d;
            if b <= SHORT || b >= 1.0 - SHORT {
                continue;
            }
            // Beside the nearest place of the outline, as far as such steps can tell.
            let flat = q.translated(&h.scaled(-b * d));
            let Some((at, into, step)) = outline.iter().min_by(|x, y| x.0.distance(&flat).total_cmp(&y.0.distance(&flat))) else {
                return Ok(false);
            };
            let a = Vec3::from_points(at, &flat).dot(into) / d;
            let blur = step * step / d + 1e-6;
            if a > blur && a + b < 1.0 && at.distance(&flat) < d {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The surface of a blend beside one part of the outline.
struct Sheet {
    surf: Surface,
    /// Whether the outline's parameter is the surface's first one.
    along_u: bool,
    /// The outline moved into the face.
    moved: Curve,
}

impl Sheet {
    fn beside(p: &Part, n: &Vec3, h: &Vec3, net: &SectionNet, d: f64) -> Result<Option<Sheet>> {
        let y = h.scaled(d);
        match &*p.c {
            Curve::Line(_) => {
                let x = inward(p, n, p.t[0])?.scaled(d);
                let from = p.c.value(0.0)?;
                let c = section_curve(net, &from, &x, &y)?;
                let dir = Dir::from_vec(p.c.d1(p.t[0])?.d1)?;
                Ok(Some(Sheet {
                    surf: Surface::LinearExtrusion(SurfaceOfLinearExtrusion::new(Curve::Bezier(c), dir)),
                    along_u: false,
                    moved: Curve::Line(Line::from_pnt_dir(from.translated(&x), dir)),
                }))
            }
            Curve::Circle(c) => {
                let pos: Ax2 = *c.position();
                let center = *pos.location();
                let out = Vec3::from_points(&center, &p.c.value(p.t[0])?).normalized()?;
                let way = inward(p, n, p.t[0])?.dot(&out).signum() * d;
                let r = c.radius() + way;
                if r < SHORT {
                    return Ok(None);
                }
                let x = Vec3::from_dir(pos.x_direction());
                let s = section_curve(net, &center.translated(&x.scaled(c.radius())), &x.scaled(way), &y)?;
                let axis = Ax1::new(center, *pos.direction());
                Ok(Some(Sheet {
                    surf: Surface::Revolution(SurfaceOfRevolution::new(Curve::Bezier(s), &axis)),
                    along_u: true,
                    moved: Curve::Circle(Circle::new(pos, r)?),
                }))
            }
            _ => Sheet::fitted(p, n, &y, net, d),
        }
    }

    fn fitted(p: &Part, n: &Vec3, y: &Vec3, net: &SectionNet, d: f64) -> Result<Option<Sheet>> {
        let [t0, t1] = p.t;
        let moved = |t: f64| -> Result<Pnt> { Ok(p.c.value(t)?.translated(&inward(p, n, t)?.scaled(d))) };
        // The outline's own knots, with how smooth it is there.
        let (mut degree, mut inner) = (7, Vec::new());
        if let Curve::BSpline(b) = &*p.c {
            degree = degree.max(b.degree());
            for (k, m) in b.knots().iter().zip(b.multiplicities()) {
                if *k > t0 + 1e-9 && *k < t1 - 1e-9 {
                    inner.push((*k, degree - b.degree() + m));
                }
            }
        }
        for split in [1, 2, 4, 8, 16, 32, 64, 128, 256] {
            let mut knots = vec![(t0, degree + 1)];
            let ends: Vec<(f64, i32)> = inner.iter().copied().chain([(t1, degree + 1)]).collect();
            let mut from = t0;
            for (to, m) in ends {
                for i in 1..split {
                    knots.push((from + (to - from) * f64::from(i) / f64::from(split), 1));
                }
                knots.push((to, m));
                from = to;
            }
            let flat: Vec<f64> = knots.iter().flat_map(|(k, m)| std::iter::repeat_n(*k, *m as usize)).collect();
            let deg = degree as usize;
            let count = flat.len() - deg - 1;
            if count > 400 {
                break;
            }
            let at: Vec<f64> = (0..count).map(|i| flat[i + 1..=i + deg].iter().sum::<f64>() / deg as f64).collect();
            let fit = |of: &dyn Fn(f64) -> Result<Pnt>| -> Result<Vec<Pnt>> {
                let mut poles = at.iter().map(|t| of(t.clamp(t0, t1))).collect::<Result<Vec<_>>>()?;
                occt_bspl::bsplclib::interpolate_poles(degree, &flat, &at, &vec![0; count], &mut poles)
                    .map_err(|_| Error::NotDone("an outline cannot be moved"))?;
                Ok(poles)
            };
            let (ps, os) = (fit(&|t| Ok(p.c.value(t)?))?, fit(&moved)?);
            let (ks, ms): (Vec<f64>, Vec<i32>) = knots.iter().copied().unzip();
            let of = |poles: &[Pnt]| BSplineCurve::new(poles.to_vec(), ks.clone(), ms.clone(), degree, false);
            let (pc, oc) = (of(&ps)?, of(&os)?);
            let (mut off, mut goes_on) = (0.0f64, true);
            for w in ks.windows(2) {
                for i in 0..=12 {
                    let t = w[0] + (w[1] - w[0]) * f64::from(i) / 12.0;
                    let own = p.c.d1(t)?;
                    // Where the outline bends more tightly than the setback it cannot be moved.
                    goes_on &= oc.d1(t)?.d1.dot(&own.d1) > 1e-6 * own.d1.square_magnitude();
                    off = off.max(pc.value(t)?.distance(&own.p)).max(oc.value(t)?.distance(&moved(t)?));
                }
            }
            if off > CLOSE {
                continue;
            }
            if !goes_on {
                return Ok(None);
            }
            let m = net.poles.len();
            let mut poles = Vec::with_capacity(count * m);
            let mut weights = Vec::with_capacity(count * m);
            for (a, b) in ps.iter().zip(&os) {
                let to = Vec3::from_points(a, b);
                for (j, s) in net.poles.iter().enumerate() {
                    poles.push(a.translated(&to.scaled(s.0).added(&y.scaled(s.1))));
                    weights.push(net.weights.as_ref().map_or(1.0, |w| w[j]));
                }
            }
            let (vk, vm, vd) = ([0.0, 1.0], [m as i32; 2], m as i32 - 1);
            let surf = if net.weights.is_some() {
                BSplineSurface::new_rational(&poles, &weights, m, &ks, &vk, &ms, &vm, degree, vd, false, false)?
            } else {
                BSplineSurface::new(&poles, m, &ks, &vk, &ms, &vm, degree, vd, false, false)?
            };
            return Ok(Some(Sheet { surf: Surface::BSpline(surf), along_u: true, moved: Curve::BSpline(oc) }));
        }
        Ok(None)
    }
}

/// Whether an edge with two ends is neither straight nor round.
pub(crate) fn is_free_form(e: &Edge) -> bool {
    let (a, b) = top_exp::vertices(e, false);
    let line_or_circle = |c: &Curve| matches!(c, Curve::Line(_) | Curve::Circle(_));
    !a.is_null() && !b.is_null() && brep_tool::curve_transformed(e).is_ok_and(|c| c.0.is_some_and(|c| !line_or_circle(&c)))
}
