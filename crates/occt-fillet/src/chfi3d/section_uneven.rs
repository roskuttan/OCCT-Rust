// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The patch where three blends with a section of their own meet at any angles and in any sizes.
//!
//! [`super::section_corner`] needs contact lines that cross at one distance along each edge. Here each
//! blend ends on a curve instead that is not flat: with the section `(a, b)`, its blend on edge `i` is
//!
//! ```text
//! B(s, o) = V + o·e + a(s)·x + b(s)·y
//! ```
//!
//! and it ends at `o = o(s)`. Near each of its two contact points the end runs along the contact line
//! of the blend it meets there, to third order. So near a contact point all is as at an even corner:
//! both blends leave the flat face with the third power of the distance, and what one side asks of the
//! patch up to second order does not contradict what the other does.
//!
//! Each blend goes on into the corner as `B(s, o(s) − r)`, where `r` grows the way the end of the blend
//! beside it goes. The patch agrees with all three up to second order: the ones at `u = 0` and `u = 1`
//! are mixed with weights that are flat at both sides, and Hermite polynomials correct the result along
//! `v = 1`. Everything is a polynomial, so nothing is fitted. At `v = 0` the patch is one point, where
//! it leaves the face with the third power of the distance too.
//!
//! This is for sections without curvature at their contacts, such as `BlendSection::Curvature`.

use occt_geom::{BezierCurve, BezierSurface, GeomSurface, Surface};
use occt_gp::{Pnt, Vec3};

use super::blend_section::SectionNet;
use super::section_corner::SIDES;
use crate::error::Result;

/// One of the three blends.
pub(super) struct Way {
    /// From the corner along the edge, of length 1.
    pub along: Vec3,
    /// Into the faces with each of the other two edges, square to the edge and as long as the setback.
    pub reach: [Vec3; 3],
}

pub(super) struct Uneven {
    /// The contact point on the face without each edge.
    pub contact: [Pnt; 3],
    /// The ends of the blends, as in [`SIDES`].
    pub ends: [BezierCurve; 3],
    pub patch: Surface,
}

/// A polynomial by its coefficients, the constant first.
#[derive(Clone, Debug)]
struct Poly(Vec<f64>);

impl Poly {
    fn from_bernstein(p: &[f64]) -> Poly {
        let n = p.len() - 1;
        let mut d = p.to_vec();
        let mut c = Vec::with_capacity(n + 1);
        for k in 0..=n {
            c.push(choose(n, k) * d[0]);
            for i in 0..n - k {
                d[i] = d[i + 1] - d[i];
            }
        }
        Poly(c)
    }

    fn at(&self, t: f64) -> f64 {
        self.0.iter().rev().fold(0.0, |s, c| s * t + c)
    }

    fn plus(&self, o: &Poly) -> Poly {
        let get = |p: &Poly, i: usize| p.0.get(i).copied().unwrap_or(0.0);
        Poly((0..self.0.len().max(o.0.len())).map(|i| get(self, i) + get(o, i)).collect())
    }

    fn by(&self, k: f64) -> Poly {
        Poly(self.0.iter().map(|c| c * k).collect())
    }

    fn times(&self, o: &Poly) -> Poly {
        let mut c = vec![0.0; self.0.len() + o.0.len() - 1];
        for (i, a) in self.0.iter().enumerate() {
            for (j, b) in o.0.iter().enumerate() {
                c[i + j] += a * b;
            }
        }
        Poly(c)
    }

    fn slope(&self) -> Poly {
        Poly((1..self.0.len().max(2)).map(|i| i as f64 * self.0.get(i).copied().unwrap_or(0.0)).collect())
    }

    /// `1 − p`.
    fn rest(&self) -> Poly {
        Poly(vec![1.0]).plus(&self.by(-1.0))
    }
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// `Σ p(u)·q(v)·w` over its terms.
#[derive(Clone, Default)]
struct Sum(Vec<(Poly, Poly, Vec3)>);

impl Sum {
    fn add(&mut self, p: Poly, q: Poly, w: Vec3) {
        self.0.push((p, q, w));
    }

    fn poles(&self) -> Vec<Vec<Vec3>> {
        let n = self.0.iter().map(|t| t.0 .0.len().max(t.1 .0.len())).max().unwrap_or(1) - 1;
        // The Bernstein coefficients of a polynomial of degree n.
        let up = |p: &Poly| -> Vec<f64> {
            (0..=n).map(|i| (0..=i.min(p.0.len() - 1)).map(|k| choose(i, k) / choose(n, k) * p.0[k]).sum()).collect()
        };
        let mut out = vec![vec![Vec3::new(0.0, 0.0, 0.0); n + 1]; n + 1];
        for (p, q, w) in &self.0 {
            let (p, q) = (up(p), up(q));
            for i in 0..=n {
                for j in 0..=n {
                    out[i][j] = out[i][j].added(&w.scaled(p[i] * q[j]));
                }
            }
        }
        out
    }
}

/// A blend that goes on into the corner: its own frame and what moves along it.
struct Strip {
    e: Vec3,
    x: Vec3,
    y: Vec3,
    /// Where it ends, along the edge.
    end: Poly,
    /// How far the corner reaches along the edge at each contact point.
    far: [f64; 2],
}

/// The corner `v` with its three blends. `None` for a section of another kind, or where the patch would
/// fold.
pub(super) fn corner(v: Pnt, ways: &[Way; 3], net: &SectionNet) -> Result<Option<Uneven>> {
    let n = net.poles.len();
    if net.weights.is_some() || n < 5 || !net.close_to(&net.swapped()) || net.poles[..3].iter().any(|p| p.1.abs() > 1e-12) {
        return Ok(None);
    }
    let a = Poly::from_bernstein(&net.poles.iter().map(|p| p.0).collect::<Vec<_>>());
    let b = Poly::from_bernstein(&net.poles.iter().map(|p| p.1).collect::<Vec<_>>());
    // From 0 to 1, flat to second order at both ends.
    let step = Poly(vec![0.0, 0.0, 0.0, 10.0, -15.0, 6.0]);

    // How far the contact point on the face without edge k is along the edges i and j.
    let across = |i: usize, j: usize| {
        let (r, e) = (&ways[j].reach[i], &ways[i].along);
        r.dot(r) / e.dot(r)
    };
    let mut contact = [v; 3];
    for (k, c) in contact.iter_mut().enumerate() {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let (p, q) = (across(i, j), across(j, i));
        if !(p > 1e-6 && q > 1e-6 && p < 1e6 && q < 1e6) {
            return Ok(None);
        }
        *c = v.translated(&ways[i].along.scaled(p).added(&ways[j].along.scaled(q)));
    }

    let strips = SIDES.map(|(i, j, k, _, _)| {
        // From the contact point on the face with edge j to the one on the face with edge k.
        let e = ways[i].along;
        let (x, y) = (ways[i].reach[j], ways[i].reach[k]);
        let far = [across(i, j), across(i, k)];
        let lean = [across(j, i) * ways[j].along.dot(&e), across(k, i) * ways[k].along.dot(&e)];
        let start = Poly(vec![far[0]]).plus(&a.by(lean[0]));
        let stop = Poly(vec![far[1]]).plus(&b.by(lean[1]));
        Strip { e, x, y, end: step.rest().times(&start).plus(&step.times(&stop)), far }
    });
    let one = Poly(vec![1.0]);
    let mut ends = Vec::with_capacity(3);
    for s in &strips {
        let mut c = Sum::default();
        c.add(s.end.clone(), one.clone(), s.e);
        c.add(a.clone(), one.clone(), s.x);
        c.add(b.clone(), one.clone(), s.y);
        ends.push(BezierCurve::new(c.poles().iter().map(|p| v.translated(&p[0])).collect())?);
    }

    // Along v at u = 0 and at u = 1. At v = 0 they shrink to the contact point there.
    let mut mixed = Sum::default();
    for (s, weight, off) in [(&strips[0], step.rest(), a.rest()), (&strips[1], step.clone(), b.rest())] {
        let far = step.rest().times(&a.rest()).by(s.far[0]).plus(&step.by(s.far[1]));
        mixed.add(weight.clone(), s.end.clone(), s.e);
        mixed.add(weight.times(&off).by(-1.0), far, s.e);
        mixed.add(weight.clone(), a.clone(), s.x);
        mixed.add(weight, b.clone(), s.y);
    }
    // Along u at v = 1.
    let s = &strips[2];
    let mut third = Sum::default();
    let far = step.rest().by(s.far[0]).plus(&step.by(s.far[1]));
    third.add(s.end.clone(), one.clone(), s.e);
    third.add(far.by(-1.0), b.rest(), s.e);
    third.add(a.clone(), one.clone(), s.x);
    third.add(b.clone(), one, s.y);

    let hermite = [step, Poly(vec![0.0, 0.0, 0.0, -4.0, 7.0, -3.0]), Poly(vec![0.0, 0.0, 0.0, 0.5, -1.0, 0.5])];
    let mut all = mixed.clone();
    for (sum, sign) in [(&third, 1.0), (&mixed, -1.0)] {
        for (p, q, w) in &sum.0 {
            let mut q = q.clone();
            for h in &hermite {
                all.add(p.by(sign * q.at(1.0)), h.clone(), *w);
                q = q.slope();
            }
        }
    }
    let poles = all.poles();
    let m = poles.len();
    let flat: Vec<Pnt> = poles.iter().flatten().map(|p| v.translated(p)).collect();
    let patch = Surface::Bezier(BezierSurface::new(&flat, m)?);

    // Its normal stays on the side where the three contacts see the corner.
    let out = Vec3::from_points(&contact[0], &contact[1]).crossed(&Vec3::from_points(&contact[0], &contact[2]));
    let mut side = 0.0;
    for i in 0..=24 {
        for j in 1..=24 {
            let d = patch.d1(f64::from(i) / 24.0, f64::from(j) / 24.0)?;
            let k = d.d1u.crossed(&d.d1v).dot(&out);
            if side == 0.0 {
                side = k.signum();
            }
            if k * side <= 0.0 {
                return Ok(None);
            }
        }
    }
    let Ok(ends) = <[BezierCurve; 3]>::try_from(ends) else { return Ok(None) };
    Ok(Some(Uneven { contact, ends, patch }))
}
