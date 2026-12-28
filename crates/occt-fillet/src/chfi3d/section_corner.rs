// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The corner where three blends with a section of their own meet.
//!
//! Cut one after the other, the three blends end against each other in creases that run from the
//! contact points on the three faces to one point in the middle. Here one patch takes the place of
//! those three pointed ends. OCCT has no such blends, so this is not a port.
//!
//! With `X = 1 − x/a` measured from the corner along the three edges, a symmetric section is a curve
//! `(f, g)` from `(0, 1)` to `(1, 0)`, and the patch is
//!
//! ```text
//! X(u, v) = ( f(v)·f(u),  f(v)·g(u),  g(v) )
//! ```
//!
//! Its sides `v = 1`, `u = 0` and `u = 1` are the section itself in the planes where the three
//! blends end, and `v = 0` is the contact point on the third face. A section touches both faces, so
//! `f'` vanishes where `f = 1` and `g'` where `g = 1`: across each side the patch goes on in the
//! direction of the blend, and tangency is kept. Where the section has no curvature at its contacts
//! (`BlendSection::Curvature`) `f''` and `g''` vanish there as well, and curvature is kept too. For
//! the circular section at a square corner the patch is the octant of the ball.
//!
//! The map from `X` to space is affine, so the edges need not be square to each other, but on each
//! face the contact lines of its two edges have to cross at one distance `a` along each edge.
//! Where they do not, [`super::section_uneven`] does it for sections without curvature at their contacts.
//! Other corners, and all with something else in the way, keep their creases.

use std::sync::Arc;

use occt_geom::geom2d::{BezierCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{BezierCurve, BezierSurface, Curve, GeomCurve, GeomSurface, Surface};
use occt_gp::{Dir2d, Pnt, Pnt2d, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::{
    edge as to_edge, face as to_face, vertex as to_vertex, Iterator as TIterator,
};
use occt_topo::{
    top_exp, Builder as BRepBuilder, Edge, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum,
    Vertex,
};

use super::blend_section::SectionNet;
use crate::error::{Error, Result};

const TOL: f64 = 1e-7;
/// How far a contact point may lie from where the two contact lines cross.
const NEAR: f64 = 1e-6;

/// The sides of the patch as `(i, j, k, from, to)`: the end of the blend on edge `i`, a section from
/// the face with edge `j` to the one with edge `k`. It runs from the contact point on the face
/// without edge `from` to the one on the face without edge `to`.
pub(super) const SIDES: [(usize, usize, usize, usize, usize); 3] =
    [(0, 1, 2, 2, 1), (1, 0, 2, 2, 0), (2, 0, 1, 1, 0)];

/// One of the three blends at a corner.
pub(crate) struct Arm {
    /// From the corner along the edge.
    pub along: Vec3,
    pub setback: f64,
    pub net: SectionNet,
}

/// What became of the faces.
pub(crate) struct Rounded {
    pub shape: Shape,
    pub patch: Shape,
    /// The three blends' faces, before and after.
    pub changed: Vec<(Shape, Shape)>,
}

/// The corner's own coordinates: `0` at the corner and `1` at the end of each blend.
pub(super) struct Frame {
    pub v: Pnt,
    /// The edges' directions, each as long as its blend's end is away.
    pub e: [Vec3; 3],
    /// The other way round: `c[i] = back[i] · (p − v)`.
    back: [Vec3; 3],
}

impl Frame {
    pub fn new(v: Pnt, arms: &[Arm; 3]) -> Option<Frame> {
        // Along edge j, seen from the blend on edge i: the contact line on their common face.
        let at = |i: usize, j: usize| {
            arms[i].setback / arms[i].along.crossed(&arms[j].along).magnitude()
        };
        let mut e = [Vec3::new(0.0, 0.0, 0.0); 3];
        for j in 0..3 {
            let (p, q) = (at((j + 1) % 3, j), at((j + 2) % 3, j));
            if !p.is_finite() || (p - q).abs() > TOL {
                return None;
            }
            e[j] = arms[j].along.scaled(0.5 * (p + q));
        }
        let det = e[0].crossed(&e[1]).dot(&e[2]);
        if det.abs() < 1e-6 * e[0].magnitude() * e[1].magnitude() * e[2].magnitude() {
            return None;
        }
        let back = [0, 1, 2].map(|i| e[(i + 1) % 3].crossed(&e[(i + 2) % 3]).scaled(1.0 / det));
        Some(Frame { v, e, back })
    }

    pub fn at(&self, c: [f64; 3]) -> Pnt {
        let [a, b, d] = [0, 1, 2].map(|i| self.e[i].scaled(c[i]));
        self.v.translated(&a.added(&b).added(&d))
    }

    fn coords(&self, p: &Pnt) -> [f64; 3] {
        let d = Vec3::from_points(&self.v, p);
        self.back.map(|b| b.dot(&d))
    }
}

/// Puts one patch in place of the creases at the corner `v`. `None` where the corner is of another
/// kind; `shape` is then to be kept as it is.
pub(crate) fn round(shape: &Shape, v: Pnt, arms: &[Arm; 3]) -> Result<Option<Rounded>> {
    let net = &arms[0].net;
    if !net.close_to(&net.swapped()) || arms.iter().any(|a| !a.net.close_to(net)) {
        return Ok(None);
    }
    let Some(fr) = Frame::new(v, arms) else {
        return Ok(None);
    };
    // The contact point on the face between the edges other than k.
    let contact = [0, 1, 2].map(|k| fr.at([0, 1, 2].map(|i| if i == k { 0.0 } else { 1.0 })));

    let Some(creases) = find_creases(shape, &contact)? else {
        return Ok(None);
    };
    let Some(strips) = find_strips(shape, &creases)? else {
        return Ok(None);
    };
    if !is_clear(shape, &fr, &creases, &strips)? {
        return Ok(None);
    }

    let bb = BRepBuilder;
    let vertex = |k: usize| &creases.contact[k];
    let mut ends: Vec<Edge> = Vec::with_capacity(3);
    let mut changed = Vec::with_capacity(3);
    let mut forward = Vec::with_capacity(3);
    for (i, j, k, from, to) in SIDES {
        let curve = section_curve(net, &fr.v.translated(&fr.e[i]), &fr.e[j], &fr.e[k])?;
        let e = edge_on(
            Curve::Bezier(curve.clone()),
            (0.0, 1.0),
            vertex(from),
            vertex(to),
        )?;
        let Some(pc) = on_strip(&curve, &strips[i])? else {
            return Ok(None);
        };
        bb.update_edge_pcurve_face(&e, Some(pc), &strips[i], TOL)?;
        bb.range(&e, 0.0, 1.0, false)?;
        let crease = [&creases.edge[from], &creases.edge[to]];
        let Some((face, fwd)) = shorten(&strips[i], &e, crease, vertex(from))? else {
            return Ok(None);
        };
        changed.push((strips[i].as_shape().clone(), face));
        forward.push(fwd);
        ends.push(e);
    }

    // The blends go along the sides the other way than the patch does.
    let out = match forward[..] {
        [true, false, true] => Orientation::Forward,
        [false, true, false] => Orientation::Reversed,
        _ => return Err(Error::NotDone("a corner's blends do not lie around it")),
    };
    let ends: [Edge; 3] = ends.try_into().map_err(|_| Error::NotDone("three ends"))?;
    let patch = patch(even(&fr, net)?, &ends, vertex(2))?.as_shape().oriented(out);

    let more = [(patch.clone(), changed[0].0.clone())];
    let Some(shape) = exchange(shape, &changed, &more)? else {
        return Ok(None);
    };
    Ok(Some(Rounded {
        shape,
        patch,
        changed,
    }))
}

/// The surface of the patch at an even corner.
pub(super) fn even(fr: &Frame, net: &SectionNet) -> Result<Surface> {
    let n = net.poles.len();
    let mut poles = Vec::with_capacity(n * n);
    let mut weights = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let (fu, gu) = (1.0 - net.poles[i].0, 1.0 - net.poles[i].1);
            let (fv, gv) = (1.0 - net.poles[j].0, 1.0 - net.poles[j].1);
            poles.push(fr.at([1.0 - fv * fu, 1.0 - fv * gu, 1.0 - gv]));
            weights.push(net.weights.as_ref().map_or(1.0, |w| w[i] * w[j]));
        }
    }
    Ok(Surface::Bezier(match net.weights {
        Some(_) => BezierSurface::new_rational(&poles, &weights, n)?,
        None => BezierSurface::new(&poles, n)?,
    }))
}

/// The patch itself, forward. `ends` are the sections at the ends of the three blends: on edge 0 and
/// on edge 1 from the contact point `tip` on the face without edge 2, on edge 2 from the one on the
/// face without edge 1.
pub(super) fn patch(
    surf: Surface,
    ends: &[Edge; 3],
    at_tip: &Vertex,
) -> Result<Face> {
    let bb = BRepBuilder;
    let patch = bb.make_face(Some(Arc::new(surf)), TOL);
    // Where `v = 0` the side is one point.
    let tip = bb.make_edge(None, TOL);
    bb.degenerated(&tip, true)?;
    for o in [Orientation::Forward, Orientation::Reversed] {
        bb.add(tip.as_shape(), &at_tip.as_shape().oriented(o))?;
    }
    let w = bb.make_wire();
    // Counter-clockwise in (u, v).
    for (e, p, d, o) in [
        (&tip, (0.0, 0.0), (1.0, 0.0), Orientation::Forward),
        (&ends[1], (1.0, 0.0), (0.0, 1.0), Orientation::Forward),
        (&ends[2], (0.0, 1.0), (1.0, 0.0), Orientation::Reversed),
        (&ends[0], (0.0, 0.0), (0.0, 1.0), Orientation::Reversed),
    ] {
        bb.update_edge_pcurve_face(e, Some(line2(p, d)?), &patch, TOL)?;
        bb.range(e, 0.0, 1.0, false)?;
        bb.add(w.as_shape(), &e.as_shape().oriented(o))?;
    }
    w.as_shape().set_closed(true);
    bb.add(patch.as_shape(), w.as_shape())?;
    occt_prim::builder::update_face(&patch);
    Ok(patch)
}

/// A section as a curve: its poles `(a, b)` at `from + a·x + b·y`.
pub(super) fn section_curve(
    net: &SectionNet,
    from: &Pnt,
    x: &Vec3,
    y: &Vec3,
) -> Result<BezierCurve> {
    let poles = net
        .poles
        .iter()
        .map(|&(a, b)| from.translated(&x.scaled(a).added(&y.scaled(b))))
        .collect();
    Ok(match &net.weights {
        Some(w) => BezierCurve::new_rational(poles, w.clone())?,
        None => BezierCurve::new(poles)?,
    })
}

pub(super) fn line2(p: (f64, f64), d: (f64, f64)) -> Result<HCurve2d> {
    Ok(Arc::new(Curve2d::Line(Line2d::from_pnt_dir(
        Pnt2d::new(p.0, p.1),
        Dir2d::new(d.0, d.1)?,
    ))))
}

/// An edge along `c` between two vertices.
pub(super) fn edge_on(c: Curve, (t0, t1): (f64, f64), from: &Vertex, to: &Vertex) -> Result<Edge> {
    let bb = BRepBuilder;
    let e = bb.make_edge(Some(Arc::new(c)), TOL);
    bb.add(
        e.as_shape(),
        &from.as_shape().oriented(Orientation::Forward),
    )?;
    bb.add(e.as_shape(), &to.as_shape().oriented(Orientation::Reversed))?;
    bb.range(&e, t0, t1, true)?;
    Ok(e)
}

/// The three creases, by the contact point where each one ends, and those points.
struct Creases {
    edge: [Edge; 3],
    contact: [Vertex; 3],
}

pub(super) fn all(s: &Shape, what: ShapeEnum) -> Vec<Shape> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, what, &mut map);
    (1..=map.extent())
        .map(|i| map.find_key(i).clone())
        .collect()
}

/// The vertex that has exactly three edges, one to each contact point.
fn find_creases(shape: &Shape, contact: &[Pnt; 3]) -> Result<Option<Creases>> {
    let mut at: Vec<(Vertex, Vec<(usize, Edge, Vertex)>)> = Vec::new();
    let mut touching: Vec<(usize, usize)> = Vec::new();
    for s in all(shape, ShapeEnum::Edge) {
        let e = to_edge(&s)?;
        let (a, b) = top_exp::vertices(&e, false);
        if a.is_null() || b.is_null() || brep_tool::degenerated(&e) {
            continue;
        }
        for v in [&a, &b] {
            match touching
                .iter_mut()
                .find(|t| t.0 == v.as_shape().tshape_addr())
            {
                Some(t) => t.1 += 1,
                None => touching.push((v.as_shape().tshape_addr(), 1)),
            }
        }
        for (v, w) in [(&a, &b), (&b, &a)] {
            let p = brep_tool::pnt(v);
            if let Some(k) = contact.iter().position(|c| c.distance(&p) < NEAR) {
                match at.iter_mut().find(|m| m.0.as_shape().is_same(w.as_shape())) {
                    Some(m) => m.1.push((k, e.clone(), v.clone())),
                    None => at.push((w.clone(), vec![(k, e.clone(), v.clone())])),
                }
            }
        }
    }
    for (m, mut to) in at {
        to.sort_by_key(|t| t.0);
        let edges = touching
            .iter()
            .find(|t| t.0 == m.as_shape().tshape_addr())
            .map_or(0, |t| t.1);
        if edges == 3 && to.len() == 3 && to.iter().enumerate().all(|(i, t)| i == t.0) {
            let [a, b, c]: [(usize, Edge, Vertex); 3] =
                to.try_into().map_err(|_| Error::NotDone("three creases"))?;
            return Ok(Some(Creases {
                edge: [a.1, b.1, c.1],
                contact: [a.2, b.2, c.2],
            }));
        }
    }
    Ok(None)
}

/// The blend's face on each edge: it has the two creases to the contact points on that edge's faces.
fn find_strips(shape: &Shape, creases: &Creases) -> Result<Option<[Face; 3]>> {
    let mut found: [Option<Face>; 3] = [None, None, None];
    for s in all(shape, ShapeEnum::Face) {
        let own = all(&s, ShapeEnum::Edge);
        let has = [0, 1, 2].map(|k| own.iter().any(|e| e.is_same(creases.edge[k].as_shape())));
        let edge = match has {
            [false, false, false] => continue,
            [false, true, true] => 0,
            [true, false, true] => 1,
            [true, true, false] => 2,
            _ => return Ok(None),
        };
        if found[edge].is_some() {
            return Ok(None);
        }
        found[edge] = Some(to_face(&s)?);
    }
    Ok(match found {
        [Some(a), Some(b), Some(c)] => Some([a, b, c]),
        _ => None,
    })
}

/// Whether nothing but the creases lies in the corner's own space, and each blend goes on beyond it.
fn is_clear(shape: &Shape, fr: &Frame, creases: &Creases, strips: &[Face; 3]) -> Result<bool> {
    let slack = [0, 1, 2].map(|i| NEAR / fr.e[i].magnitude());
    let crease = |e: &Shape| creases.edge.iter().any(|c| c.as_shape().is_same(e));
    let samples = |e: &Shape| -> Result<Vec<[f64; 3]>> {
        let (Some(c), a, b) = brep_tool::curve_transformed(&to_edge(e)?)? else {
            return Ok(vec![]);
        };
        (0..=16)
            .map(|i| Ok(fr.coords(&c.value(a + (b - a) * f64::from(i) / 16.0)?)))
            .collect()
    };
    for e in all(shape, ShapeEnum::Edge) {
        if crease(&e) {
            continue;
        }
        if samples(&e)?
            .iter()
            .any(|c| (0..3).all(|i| c[i] > slack[i] && c[i] < 1.0 - slack[i]))
        {
            return Ok(false);
        }
    }
    for (i, f) in strips.iter().enumerate() {
        for e in all(f.as_shape(), ShapeEnum::Edge) {
            if !crease(&e) && samples(&e)?.iter().any(|c| c[i] < 1.0 - slack[i]) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The end section as a curve on the blend's face, which has to be the sweep of the same section.
pub(super) fn on_strip(c: &BezierCurve, f: &Face) -> Result<Option<HCurve2d>> {
    let (Some(s), loc) = brep_tool::surface(f) else {
        return Ok(None);
    };
    let Surface::LinearExtrusion(ex) = &*s else {
        return Ok(None);
    };
    let Curve::Bezier(q) = &**ex.basis_curve() else {
        return Ok(None);
    };
    let n = c.poles().len();
    if !loc.is_identity() {
        return Ok(None);
    }
    let d = Vec3::from_dir(ex.direction());
    if q.poles().len() != n {
        return bent_on_strip(c, &s, q, &d);
    }
    for turned in [false, true] {
        let own = |m: usize| if turned { n - 1 - m } else { m };
        let gap = |m: usize| Vec3::from_points(&q.poles()[own(m)], &c.poles()[m]);
        let v: Vec<f64> = (0..n).map(|m| gap(m).dot(&d)).collect();
        if (0..n).any(|m| gap(m).subtracted(&d.scaled(v[m])).magnitude() > TOL) {
            continue;
        }
        let u = |m: usize| own(m) as f64 / (n - 1) as f64;
        let pc = if v.iter().all(|x| (x - v[0]).abs() <= TOL) {
            line2((u(0), v[0]), (if turned { -1.0 } else { 1.0 }, 0.0))?
        } else {
            let poles = (0..n).map(|m| Pnt2d::new(u(m), v[m])).collect();
            Arc::new(Curve2d::Bezier(BezierCurve2d::new(poles)?))
        };
        // A section with weights that is also cut at a slant is not covered by the poles alone.
        for i in 0..=16 {
            let t = f64::from(i) / 16.0;
            let uv = pc.value(t)?;
            if s.value(uv.x(), uv.y())?.distance(&c.value(t)?) > TOL {
                return Ok(None);
            }
        }
        return Ok(Some(pc));
    }
    Ok(None)
}

/// The same for an end that is not flat, with the section's parameter.
fn bent_on_strip(c: &BezierCurve, s: &Surface, section: &BezierCurve, d: &Vec3) -> Result<Option<HCurve2d>> {
    let n = c.poles().len();
    // The section lies square to the direction, so any of its points will do.
    let v = |p: &Pnt| Vec3::from_points(&section.poles()[0], p).dot(d);
    for turned in [false, true] {
        let u = |m: usize| (if turned { n - 1 - m } else { m }) as f64 / (n - 1) as f64;
        let poles = c.poles().iter().enumerate().map(|(m, p)| Pnt2d::new(u(m), v(p))).collect();
        let pc = Curve2d::Bezier(BezierCurve2d::new(poles)?);
        let mut off = 0.0f64;
        for i in 0..=32 {
            let t = f64::from(i) / 32.0;
            let uv = pc.value(t)?;
            off = off.max(s.value(uv.x(), uv.y())?.distance(&c.value(t)?));
        }
        if off <= TOL {
            return Ok(Some(Arc::new(pc)));
        }
    }
    Ok(None)
}

/// The blend's face with its end section `new`, which starts at `from`, in place of the two creases,
/// and whether the face goes along it forward, seen in the solid.
fn shorten(
    f: &Face,
    new: &Edge,
    crease: [&Edge; 2],
    from: &Vertex,
) -> Result<Option<(Shape, bool)>> {
    let bb = BRepBuilder;
    let base = f.as_shape().oriented(Orientation::Forward);
    let out = base.empty_copied();
    let mut way = None;
    let mut wires = TIterator::new(&base, true, true);
    while wires.more() {
        let w = wires.value().clone();
        wires.next();
        let made = bb.make_wire();
        let mut edges = TIterator::new(&w.oriented(Orientation::Forward), true, true);
        while edges.more() {
            let e = edges.value().clone();
            edges.next();
            let Some(k) = crease.iter().position(|c| c.as_shape().is_same(&e)) else {
                bb.add(made.as_shape(), &e)?;
                continue;
            };
            // Away from its contact point, the crease leads into the corner.
            let e = to_edge(&e)?;
            let leaves = top_exp::first_vertex(&e, true);
            let starts = if k == 0 {
                leaves.as_shape().is_same(from.as_shape())
            } else {
                // Arriving at the other contact point is the same way.
                top_exp::last_vertex(&e, true)
                    .as_shape()
                    .is_same(contact_of(crease[1], crease[0])?.as_shape())
            };
            match way {
                None => {
                    way = Some((starts, w.orientation()));
                    let o = if starts {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    };
                    bb.add(made.as_shape(), &new.as_shape().oriented(o))?;
                }
                Some((s, _)) if s == starts => {}
                Some(_) => return Ok(None),
            }
        }
        made.as_shape().set_closed(true);
        bb.add(&out, &made.as_shape().oriented(w.orientation()))?;
    }
    let Some((starts, ow)) = way else {
        return Ok(None);
    };
    occt_prim::builder::update_face(&to_face(&out)?);
    let turned =
        (ow == Orientation::Reversed) != (f.as_shape().orientation() == Orientation::Reversed);
    Ok(Some((
        out.oriented(f.as_shape().orientation()),
        starts != turned,
    )))
}

/// The vertex of `e` that `other` has not.
fn contact_of(e: &Edge, other: &Edge) -> Result<Vertex> {
    let (a, b) = top_exp::vertices(e, false);
    let (c, d) = top_exp::vertices(other, false);
    let shared = |v: &Vertex| [&c, &d].iter().any(|x| x.as_shape().is_same(v.as_shape()));
    to_vertex(if shared(&a) {
        b.as_shape()
    } else {
        a.as_shape()
    })
    .map_err(Into::into)
}

/// The shape with the changed faces, and each face of `more` in the shell that had the face named with it.
pub(super) fn exchange(
    s: &Shape,
    changed: &[(Shape, Shape)],
    more: &[(Shape, Shape)],
) -> Result<Option<Shape>> {
    if !s.location().is_identity() {
        return Ok(None);
    }
    let bb = BRepBuilder;
    let base = s.oriented(Orientation::Forward);
    let out = base.empty_copied();
    let mut kids = TIterator::new(&base, false, false);
    while kids.more() {
        let k = kids.value().clone();
        kids.next();
        if s.shape_type() != ShapeEnum::Shell {
            let Some(k) = exchange(&k, changed, more)? else {
                return Ok(None);
            };
            bb.add(&out, &k)?;
            continue;
        }
        if !k.location().is_identity() {
            return Ok(None);
        }
        let new = changed.iter().find(|c| c.0.is_same(&k));
        bb.add(
            &out,
            &new.map_or(k.clone(), |c| c.1.oriented(k.orientation())),
        )?;
        // The faces are told as the whole solid sees them, which need not be as this shell does.
        for (f, beside) in more.iter().filter(|m| m.1.is_same(&k)) {
            let same = beside.orientation() == k.orientation();
            bb.add(&out, &if same { f.clone() } else { f.reversed() })?;
        }
    }
    if s.shape_type() == ShapeEnum::Shell {
        out.set_closed(s.closed());
    }
    Ok(Some(out.oriented(s.orientation())))
}
