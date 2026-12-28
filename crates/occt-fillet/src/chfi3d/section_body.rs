// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Blends with a section of their own on straight edges between flat faces, built without cutting.
//!
//! Everything about them is known in closed form: a blend is the sweep of its section along the
//! edge, it leaves its two faces along straight lines, and it ends either on the flat face at the
//! edge's end or, where three blends meet, on the corner's patch ([`super::section_corner`]). So the
//! faces around are bounded anew and the blends' faces put between them. Cutting one blend after
//! the other does the same as long as Booleans see where surfaces touch that leave each other as
//! slowly as curvature-continuous ones do, and often they do not.
//!
//! Where a blend ends in another way, or anything is in its way, the answer is `None`, and the
//! general builder has to do it.

use std::sync::Arc;

use occt_geom::GeomCurve;
use occt_geom::{Curve, Line, Surface, SurfaceOfLinearExtrusion};
use occt_gp::{Dir, Pnt, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::{edge as to_edge, face as to_face, Iterator as TIterator};
use occt_topo::{
    top_exp, Builder as BRepBuilder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex,
};

use super::blend_section::SectionNet;
use super::corner_network::check_loops;
use super::section_uneven::{self, Way};
use super::section_corner::{
    all, edge_on, exchange, line2, on_strip, patch, section_curve, Arm, Frame,
};
use crate::error::Result;

const TOL: f64 = 1e-7;
/// The shortest edge that is left or made.
const SHORT: f64 = 1e-6;

/// A blend that is asked for.
pub(crate) struct Blend {
    pub ends: [Pnt; 2],
    /// The outward normals of its two faces, and the setback on each.
    pub normals: [Vec3; 2],
    pub setbacks: [f64; 2],
    /// From the first face to the second.
    pub net: SectionNet,
}

pub(crate) struct Built {
    pub shape: Shape,
    /// The face of each blend, in the order they were asked for.
    pub blends: Vec<Shape>,
    pub patches: Vec<(Vertex, Shape)>,
    /// Faces with a new outline, before and after.
    pub changed: Vec<(Shape, Shape)>,
}

pub(super) fn same(a: &Vertex, b: &Vertex) -> bool {
    a.as_shape().is_same(b.as_shape())
}

/// An edge of the solid.
pub(super) struct Side {
    pub e: Edge,
    pub v: [Vertex; 2],
    /// Its direction, if it is straight.
    dir: Option<Vec3>,
    /// The faces it bounds, and whether each goes along it forward.
    pub faces: Vec<(usize, bool)>,
}

/// A face of the solid, with its outward normal if it is flat.
pub(super) struct Flat {
    pub f: Face,
    pub normal: Option<Vec3>,
}

pub(super) struct Solid {
    pub sides: Vec<Side>,
    pub faces: Vec<Flat>,
}

impl Solid {
    pub fn read(shape: &Shape) -> Result<Solid> {
        let mut sides = Vec::new();
        for s in all(shape, ShapeEnum::Edge) {
            let e = to_edge(&s)?.oriented(Orientation::Forward);
            let (a, b) = top_exp::vertices(&e, false);
            let dir = match brep_tool::curve_transformed(&e)? {
                (Some(c), _, _)
                    if matches!(&*c, Curve::Line(_)) && !a.is_null() && !b.is_null() =>
                {
                    Vec3::from_points(&brep_tool::pnt(&a), &brep_tool::pnt(&b))
                        .normalized()
                        .ok()
                }
                _ => None,
            };
            sides.push(Side {
                e,
                v: [a, b],
                dir,
                faces: Vec::new(),
            });
        }
        let mut faces = Vec::new();
        for (i, s) in all(shape, ShapeEnum::Face).into_iter().enumerate() {
            let f = to_face(&s)?;
            let normal = match brep_tool::surface(&f) {
                (Some(s), loc) if loc.is_identity() && f.as_shape().location().is_identity() => {
                    match &*s {
                        Surface::Plane(p) => {
                            let n = Vec3::from_dir(&super::plane_normal(p.position()));
                            Some(if f.orientation() == Orientation::Reversed {
                                n.reversed()
                            } else {
                                n
                            })
                        }
                        _ => None,
                    }
                }
                _ => None,
            };
            let mut ex = top_exp::Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                if let Some(x) = sides
                    .iter_mut()
                    .find(|x| x.e.as_shape().is_same(ex.current()))
                {
                    x.faces
                        .push((i, ex.current().orientation() == Orientation::Forward));
                }
                ex.next();
            }
            faces.push(Flat { f, normal });
        }
        Ok(Solid { sides, faces })
    }

    pub fn at(&self, v: &Vertex) -> Vec<usize> {
        (0..self.sides.len())
            .filter(|i| self.sides[*i].v.iter().any(|w| same(v, w)))
            .collect()
    }

    /// From `v` along a straight edge.
    pub fn away(&self, side: usize, v: &Vertex) -> Option<Vec3> {
        let s = &self.sides[side];
        s.dir
            .map(|d| if same(&s.v[0], v) { d } else { d.reversed() })
    }
}

/// A blend on its edge, with both told in the edge's own direction.
struct Placed<'a> {
    side: usize,
    along: Vec3,
    faces: [usize; 2],
    /// From the edge into each face, square to the edge, and as long as the setback there.
    reach: [Vec3; 2],
    /// Whether the first face goes along the edge forward.
    fwd: bool,
    net: &'a SectionNet,
    /// The section at each end, and whether it runs from the first face to the second.
    ends: [Option<(Edge, bool)>; 2],
}

/// What has been made so far.
#[derive(Default)]
struct Made {
    /// The contact point on a face at a vertex that goes.
    contact: Vec<(Vertex, usize, Vertex)>,
    /// The new end of an edge that is kept.
    cut: Vec<(usize, Vertex, Vertex)>,
    /// The section that closes the flat face at a blend's end, where a vertex was.
    closing: Vec<(usize, Vertex, Edge)>,
}

impl Made {
    fn contact(&self, v: &Vertex, face: usize) -> Option<&Vertex> {
        self.contact
            .iter()
            .find(|c| same(&c.0, v) && c.1 == face)
            .map(|c| &c.2)
    }
}

pub(crate) fn build(shape: &Shape, blends: &[Blend]) -> Result<Option<Built>> {
    let solid = Solid::read(shape)?;
    let mut placed = Vec::with_capacity(blends.len());
    for b in blends {
        let Some(p) = place(&solid, b) else {
            return Ok(None);
        };
        placed.push(p);
    }
    if !is_clear(&solid, &placed)? {
        return Ok(None);
    }

    let mut ends: Vec<Vertex> = Vec::new();
    for v in placed.iter().flat_map(|p| &solid.sides[p.side].v) {
        if !ends.iter().any(|w| same(v, w)) {
            ends.push(v.clone());
        }
    }
    let mut made = Made::default();
    let mut corners = Vec::new();
    for v in &ends {
        let here: Vec<usize> = (0..placed.len())
            .filter(|i| solid.sides[placed[*i].side].v.iter().any(|w| same(v, w)))
            .collect();
        if solid.at(v).len() != 3 {
            return Ok(None);
        }
        let done = match here[..] {
            [i] => end_on_face(&solid, &mut placed[i], v, &mut made)?,
            [a, b, c] => match end_in_corner(&solid, &mut placed, [a, b, c], v, &mut made)? {
                Some(corner) => {
                    corners.push(corner);
                    true
                }
                None => false,
            },
            _ => false,
        };
        if !done {
            return Ok(None);
        }
    }

    // The straight edges: those that are cut short, and the contact lines.
    let line = |a: &Vertex, b: &Vertex, d: &Vec3| -> Result<Option<Edge>> {
        let (p, q) = (brep_tool::pnt(a), brep_tool::pnt(b));
        let len = Vec3::from_points(&p, &q).dot(d);
        if len < SHORT {
            return Ok(None);
        }
        Ok(Some(edge_on(
            Curve::Line(Line::from_pnt_dir(p, Dir::from_vec(*d)?)),
            (0.0, len),
            a,
            b,
        )?))
    };
    let mut kept: Vec<(usize, Edge)> = Vec::new();
    for (i, s) in solid.sides.iter().enumerate() {
        let end = |v: &Vertex| {
            made.cut
                .iter()
                .find(|c| c.0 == i && same(&c.1, v))
                .map(|c| &c.2)
        };
        let new = [end(&s.v[0]), end(&s.v[1])];
        if new == [None, None] {
            continue;
        }
        let Some(d) = &s.dir else { return Ok(None) };
        let Some(e) = line(new[0].unwrap_or(&s.v[0]), new[1].unwrap_or(&s.v[1]), d)? else {
            return Ok(None);
        };
        kept.push((i, e));
    }
    let mut contacts: Vec<[Edge; 2]> = Vec::new();
    for p in &placed {
        let mut two = Vec::with_capacity(2);
        for f in p.faces {
            let [Some(a), Some(b)] = [0, 1].map(|k| made.contact(&solid.sides[p.side].v[k], f))
            else {
                return Ok(None);
            };
            let Some(e) = line(a, b, &p.along)? else {
                return Ok(None);
            };
            two.push(e);
        }
        let [a, b] = <[Edge; 2]>::try_from(two).expect("two faces");
        contacts.push([a, b]);
    }

    let mut changed = Vec::new();
    for (i, f) in solid.faces.iter().enumerate() {
        let new = |side: usize| {
            let own = |k: usize| {
                placed[k]
                    .faces
                    .iter()
                    .position(|x| *x == i)
                    .map(|n| &contacts[k][n])
            };
            let blend = placed.iter().position(|p| p.side == side).and_then(own);
            blend.or_else(|| kept.iter().find(|k| k.0 == side).map(|k| &k.1))
        };
        let touched = (0..solid.sides.len())
            .any(|s| solid.sides[s].faces.iter().any(|x| x.0 == i) && new(s).is_some());
        if !touched {
            continue;
        }
        if f.normal.is_none() {
            return Ok(None);
        }
        let closing: Vec<&(usize, Vertex, Edge)> =
            made.closing.iter().filter(|c| c.0 == i).collect();
        let face = outline(&solid, &f.f, new, &closing)?;
        if check_loops(&face, &f.f).is_err() {
            return Ok(None);
        }
        changed.push((f.f.as_shape().clone(), face.as_shape().clone()));
    }

    let mut faces = Vec::with_capacity(placed.len());
    for (p, c) in placed.iter().zip(&contacts) {
        let Some(f) = strip(&solid, p, c)? else {
            return Ok(None);
        };
        faces.push(f);
    }
    let mut more: Vec<(Shape, Shape)> = Vec::new();
    for (p, f) in placed.iter().zip(&faces) {
        more.push((f.clone(), solid.faces[p.faces[0]].f.as_shape().clone()));
    }
    let mut patches = Vec::new();
    for c in corners {
        let f = patch(c.surface, &c.sections, &c.tip)?;
        // The patch goes along its side at the first blend backward, so the blend has to go forward.
        let p = &placed[c.arms[0]];
        let Some(fwd) = goes_forward(p, &c.sections[0]) else {
            return Ok(None);
        };
        let f = f.as_shape().oriented(if fwd {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        more.push((f.clone(), solid.faces[p.faces[0]].f.as_shape().clone()));
        patches.push((c.v, f));
    }
    let Some(shape) = exchange(shape, &changed, &more)? else {
        return Ok(None);
    };
    Ok(Some(Built {
        shape,
        blends: faces,
        patches,
        changed,
    }))
}

fn place<'a>(solid: &Solid, b: &'a Blend) -> Option<Placed<'a>> {
    let near = |v: &Vertex, p: &Pnt| brep_tool::pnt(v).distance(p) < SHORT;
    let side = solid.sides.iter().position(|s| {
        s.dir.is_some()
            && ((near(&s.v[0], &b.ends[0]) && near(&s.v[1], &b.ends[1]))
                || (near(&s.v[0], &b.ends[1]) && near(&s.v[1], &b.ends[0])))
    })?;
    let s = &solid.sides[side];
    let along = s.dir?;
    if s.faces.len() != 2 {
        return None;
    }
    let find = |n: &Vec3| {
        s.faces.iter().find(|f| {
            solid.faces[f.0]
                .normal
                .is_some_and(|m| m.dot(n) > 1.0 - 1e-9)
        })
    };
    let (f1, f2) = (find(&b.normals[0])?, find(&b.normals[1])?);
    if f1.0 == f2.0 || f1.1 == f2.1 {
        return None;
    }
    // A face lies to the left of its outline, seen from outside.
    let into = |f: &(usize, bool), d: f64| {
        let w = solid.faces[f.0].normal?.crossed(&along).normalized().ok()?;
        Some(w.scaled(if f.1 { d } else { -d }))
    };
    Some(Placed {
        side,
        along,
        faces: [f1.0, f2.0],
        reach: [into(f1, b.setbacks[0])?, into(f2, b.setbacks[1])?],
        fwd: f1.1,
        net: &b.net,
        ends: [None, None],
    })
}

/// Whether no other edge comes into the space between a blend and its edge.
fn is_clear(solid: &Solid, placed: &[Placed]) -> Result<bool> {
    for (i, s) in solid.sides.iter().enumerate() {
        if placed.iter().any(|p| p.side == i) {
            continue;
        }
        let (Some(c), t0, t1) = brep_tool::curve_transformed(&s.e)? else {
            continue;
        };
        for k in 0..=16 {
            let q = c.value(t0 + (t1 - t0) * f64::from(k) / 16.0)?;
            for p in placed {
                let v = &solid.sides[p.side].v;
                let (from, to) = (brep_tool::pnt(&v[0]), brep_tool::pnt(&v[1]));
                let d = Vec3::from_points(&from, &q);
                let l = d.dot(&p.along) / from.distance(&to);
                let [x, y] = &p.reach;
                let (xx, xy, yy, dx, dy) = (x.dot(x), x.dot(y), y.dot(y), d.dot(x), d.dot(y));
                let det = xx * yy - xy * xy;
                let (a, b) = ((dx * yy - dy * xy) / det, (dy * xx - dx * xy) / det);
                const EPS: f64 = 1e-6;
                // A section lies on the edge's side of the straight line between its contacts.
                if l > EPS && l < 1.0 - EPS && a > EPS && b > EPS && a + b < 1.0 - EPS {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Ends a blend on the flat face at the edge's end.
fn end_on_face(solid: &Solid, p: &mut Placed, v: &Vertex, made: &mut Made) -> Result<bool> {
    let bb = BRepBuilder;
    let corner = brep_tool::pnt(v);
    let rest: Vec<usize> = solid.at(v).into_iter().filter(|s| *s != p.side).collect();
    let mut found = Vec::with_capacity(2);
    for (n, f) in p.faces.iter().enumerate() {
        let Some(t) = rest
            .iter()
            .find(|t| solid.sides[**t].faces.iter().any(|x| x.0 == *f))
        else {
            return Ok(false);
        };
        let Some(way) = solid.away(*t, v) else {
            return Ok(false);
        };
        let w = &p.reach[n];
        // How far along that edge the contact line crosses it.
        let k = w.dot(w) / way.dot(w);
        if !(k > SHORT) || !k.is_finite() || k > 1e6 * w.magnitude() {
            return Ok(false);
        }
        found.push((*t, *f, way.scaled(k)));
    }
    let ends = |t: usize| {
        solid.sides[t]
            .faces
            .iter()
            .map(|x| x.0)
            .find(|x| !p.faces.contains(x))
    };
    let (Some(g), Some(h)) = (ends(found[0].0), ends(found[1].0)) else {
        return Ok(false);
    };
    if g != h || found[0].0 == found[1].0 || solid.faces[g].normal.is_none() {
        return Ok(false);
    }
    let mut new = Vec::with_capacity(2);
    for (t, f, d) in &found {
        let q = bb.make_vertex(&corner.translated(d), TOL);
        made.contact.push((v.clone(), *f, q.clone()));
        made.cut.push((*t, v.clone(), q.clone()));
        new.push(q);
    }
    let c = section_curve(p.net, &corner, &found[0].2, &found[1].2)?;
    let e = edge_on(Curve::Bezier(c), (0.0, 1.0), &new[0], &new[1])?;
    made.closing.push((g, v.clone(), e.clone()));
    let end = usize::from(!same(&solid.sides[p.side].v[0], v));
    p.ends[end] = Some((e, true));
    Ok(true)
}

struct Corner {
    v: Vertex,
    surface: Surface,
    arms: [usize; 3],
    sections: [Edge; 3],
    tip: Vertex,
}

/// Ends three blends on the sides of one patch.
fn end_in_corner(
    solid: &Solid,
    placed: &mut [Placed],
    arms: [usize; 3],
    v: &Vertex,
    made: &mut Made,
) -> Result<Option<Corner>> {
    let bb = BRepBuilder;
    let net = placed[arms[0]].net.clone();
    let mut three = Vec::with_capacity(3);
    let mut even = true;
    for i in arms {
        let p = &placed[i];
        let (a, b) = (p.reach[0].magnitude(), p.reach[1].magnitude());
        if !p.net.close_to(&net) {
            return Ok(None);
        }
        even &= (a - b).abs() <= TOL;
        let Some(along) = solid.away(p.side, v) else {
            return Ok(None);
        };
        three.push(Arm {
            along,
            setback: 0.5 * (a + b),
            net: p.net.clone(),
        });
    }
    if !net.close_to(&net.swapped()) {
        return Ok(None);
    }
    let Ok(three) = <[Arm; 3]>::try_from(three) else {
        return Ok(None);
    };
    let at = brep_tool::pnt(v);
    // Where the contact lines cross at one distance along each edge, the ends are flat.
    let (points, curves, surface) = if let Some(fr) = Frame::new(at, &three).filter(|_| even) {
        let mut curves = Vec::with_capacity(3);
        for (i, j, k, _, _) in super::section_corner::SIDES {
            curves.push(section_curve(&net, &fr.v.translated(&fr.e[i]), &fr.e[j], &fr.e[k])?);
        }
        let points = [0, 1, 2].map(|k| fr.at([0, 1, 2].map(|n| if n == k { 0.0 } else { 1.0 })));
        (points, curves, super::section_corner::even(&fr, &net)?)
    } else {
        let mut ways = Vec::with_capacity(3);
        for i in 0..3 {
            let p = &placed[arms[i]];
            let mut reach = [Vec3::new(0.0, 0.0, 0.0); 3];
            for j in (0..3).filter(|j| *j != i) {
                let Some(n) = p.faces.iter().position(|f| placed[arms[j]].faces.contains(f)) else {
                    return Ok(None);
                };
                reach[j] = p.reach[n];
            }
            ways.push(Way { along: three[i].along, reach });
        }
        let Ok(ways) = <[Way; 3]>::try_from(ways) else { return Ok(None) };
        let Some(c) = section_uneven::corner(at, &ways, &net)? else { return Ok(None) };
        (c.contact, c.ends.to_vec(), c.patch)
    };
    // The contact point on the face without edge k.
    let mut contact = Vec::with_capacity(3);
    for k in 0..3 {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let (p, q) = (&placed[arms[i]], &placed[arms[j]]);
        let Some(f) = p.faces.iter().find(|f| q.faces.contains(f)) else {
            return Ok(None);
        };
        // The face has to lie between the two edges, not around them.
        let inner =
            |p: &Placed, other: &Vec3| p.reach[usize::from(p.faces[0] != *f)].dot(other) > 0.0;
        if !inner(p, &three[j].along) || !inner(q, &three[i].along) {
            return Ok(None);
        }
        let at = bb.make_vertex(&points[k], TOL);
        made.contact.push((v.clone(), *f, at.clone()));
        contact.push(at);
    }
    let mut sections = Vec::with_capacity(3);
    for ((i, _, _, from, to), c) in super::section_corner::SIDES.into_iter().zip(curves) {
        let e = edge_on(Curve::Bezier(c), (0.0, 1.0), &contact[from], &contact[to])?;
        let p = &mut placed[arms[i]];
        let starts = made
            .contact(v, p.faces[0])
            .is_some_and(|c| same(c, &contact[from]));
        let end = usize::from(!same(&solid.sides[p.side].v[0], v));
        p.ends[end] = Some((e.clone(), starts));
        sections.push(e);
    }
    let Ok(sections) = <[Edge; 3]>::try_from(sections) else {
        return Ok(None);
    };
    Ok(Some(Corner {
        v: v.clone(),
        surface,
        arms,
        sections,
        tip: contact[2].clone(),
    }))
}

/// The face with other edges in its outline: `new` for each edge that is another one now, and
/// `closing` where a vertex went.
pub(super) fn outline<'a>(
    solid: &Solid,
    f: &Face,
    new: impl Fn(usize) -> Option<&'a Edge>,
    closing: &[&(usize, Vertex, Edge)],
) -> Result<Face> {
    let bb = BRepBuilder;
    let base = f.as_shape().oriented(Orientation::Forward);
    let out = base.empty_copied();
    let mut wires = TIterator::new(&base, true, true);
    while wires.more() {
        let w = wires.value().clone();
        wires.next();
        let made = bb.make_wire();
        let mut edges = TIterator::new(&w.oriented(Orientation::Forward), true, true);
        while edges.more() {
            let e = to_edge(edges.value())?;
            edges.next();
            let side = solid
                .sides
                .iter()
                .position(|s| s.e.as_shape().is_same(e.as_shape()));
            let other = side.and_then(&new);
            let now = other.map_or(e.clone(), |n| n.oriented(e.orientation()));
            bb.add(made.as_shape(), now.as_shape())?;
            // Where it came to a vertex that went, the section goes on from its new end.
            let to = top_exp::last_vertex(&e, true);
            if let Some((_, _, c)) = closing.iter().find(|c| same(&c.1, &to)) {
                let end = top_exp::last_vertex(&now, true);
                let fwd = same(&top_exp::first_vertex(c, true), &end);
                let o = if fwd {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                };
                bb.add(made.as_shape(), &c.as_shape().oriented(o))?;
            }
        }
        made.as_shape().set_closed(true);
        bb.add(&out, &made.as_shape().oriented(w.orientation()))?;
    }
    let out = to_face(&out)?;
    occt_prim::builder::update_face(&out);
    Ok(out.oriented(f.orientation()))
}

/// Whether the blend's face goes along the section at one of its ends forward, seen in the solid.
fn goes_forward(p: &Placed, e: &Edge) -> Option<bool> {
    let end = p.ends.iter().position(|x| {
        x.as_ref()
            .is_some_and(|x| x.0.as_shape().is_same(e.as_shape()))
    })?;
    let across = p.ends[end].as_ref()?.1;
    Some((across == (end == 0)) == p.fwd)
}

/// The blend's own face.
fn strip(solid: &Solid, p: &Placed, contact: &[Edge; 2]) -> Result<Option<Shape>> {
    let bb = BRepBuilder;
    let [Some((a, a_across)), Some((b, b_across))] = &p.ends else {
        return Ok(None);
    };
    let from = brep_tool::pnt(&solid.sides[p.side].v[0]);
    let c = section_curve(p.net, &from, &p.reach[0], &p.reach[1])?;
    let surf = SurfaceOfLinearExtrusion::new(Curve::Bezier(c), Dir::from_vec(p.along)?);
    let f = bb.make_face(Some(Arc::new(Surface::LinearExtrusion(surf))), TOL);
    for (e, u) in contact.iter().zip([0.0, 1.0]) {
        let start = brep_tool::pnt(&top_exp::first_vertex(e, false));
        let v = Vec3::from_points(&from, &start).dot(&p.along);
        bb.update_edge_pcurve_face(e, Some(line2((u, v), (0.0, 1.0))?), &f, TOL)?;
        let (t0, t1) = brep_tool::range(e);
        bb.range(e, t0, t1, false)?;
    }
    for e in [a, b] {
        let (Some(c), _, _) = brep_tool::curve_transformed(e)? else {
            return Ok(None);
        };
        let Curve::Bezier(c) = &*c else {
            return Ok(None);
        };
        let Some(pc) = on_strip(c, &f)? else {
            return Ok(None);
        };
        bb.update_edge_pcurve_face(e, Some(pc), &f, TOL)?;
        bb.range(e, 0.0, 1.0, false)?;
    }
    // Counter-clockwise: across at the start, along the second face, back at the end, along the first.
    let w = bb.make_wire();
    for (e, fwd) in [
        (a, *a_across),
        (&contact[1], true),
        (b, !*b_across),
        (&contact[0], false),
    ] {
        let o = if fwd {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };
        bb.add(w.as_shape(), &e.as_shape().oriented(o))?;
    }
    w.as_shape().set_closed(true);
    bb.add(f.as_shape(), w.as_shape())?;
    occt_prim::builder::update_face(&f);
    // It has to go along each contact line the other way than the face there does.
    Ok(Some(f.as_shape().oriented(if p.fwd {
        Orientation::Forward
    } else {
        Orientation::Reversed
    })))
}
