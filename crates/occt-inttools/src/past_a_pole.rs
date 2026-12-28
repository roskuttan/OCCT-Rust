// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The section of a sphere with a surface that passes close beside one of its poles.
//!
//! Beside a pole the section's curve in the sphere's coordinates turns by half a circle within a stretch
//! as short as the gap. A walk that takes steps in those coordinates leaves it there, and what came of the
//! section was wrong or missing. Where a sphere has its poles is no matter of its shape, though: the
//! section is taken with a sphere whose poles and seam lie well away from the other surface, and is then
//! cut where it crosses the seam the sphere has.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{Curve, GeomAdaptorSurface, GeomCurve, HCurve, SphericalSurface, Surface, SurfaceType};
use occt_gp::{precision, Ax3, Dir, Pnt, Sphere, Vec3};
use occt_intss::intsurf::quadric::Quadric;
use occt_topo::{Builder, Face};

use crate::curve::Curve3d;
use crate::error::Result;
use crate::face_face::build_adaptive_sphere_pcurve;

/// Past a pole by less than this part of the radius is close.
const CLOSE: f64 = 0.1;
/// A cut closer than this to an end of a curve is that end.
const AT_THE_END: f64 = 2.0e-7;

fn quadric(s: &GeomAdaptorSurface) -> Option<Quadric> {
    Some(match s.get_type() {
        SurfaceType::Cylinder => Quadric::from_cylinder(&s.cylinder().ok()?),
        SurfaceType::Cone => Quadric::from_cone(&s.cone().ok()?),
        SurfaceType::Torus => Quadric::from_torus(&s.torus().ok()?),
        _ => return None,
    })
}

/// The sphere of `ball` turned out of the way of `other`, where `other` passes close beside one of its poles
/// and not through it, and the face has its poles and all of its turn.
pub(crate) fn turned_away(ball: &GeomAdaptorSurface, other: &GeomAdaptorSurface) -> Option<Face> {
    let q = quadric(other)?;
    let sphere = ball.sphere().ok()?;
    let (centre, r) = (*sphere.position().location(), sphere.radius());
    if ball.last_u_parameter() - ball.first_u_parameter() < TAU - 1.0e-9 {
        return None;
    }
    let off = |v: &Vec3| q.distance(&centre.translated(&v.scaled(r)));
    let axis = Vec3::from_dir(sphere.position().direction());
    let close = |v: &Vec3| {
        let d = off(v).abs();
        d > precision::confusion() && d < CLOSE * r
    };
    let above = ball.last_v_parameter() > FRAC_PI_2 - CLOSE && close(&axis);
    let below = ball.first_v_parameter() < CLOSE - FRAC_PI_2 && close(&axis.reversed());
    if !above && !below {
        return None;
    }
    const AXES: usize = 60;
    const TURNS: usize = 12;
    const ALONG: usize = 16;
    let mut best: Option<(f64, Dir, Dir)> = None;
    for i in 0..AXES {
        let (h, a) = ((i as f64 + 0.5) / AXES as f64, i as f64 * PI * (3. - 5f64.sqrt()));
        let z = Vec3::new((1. - h * h).sqrt() * a.cos(), (1. - h * h).sqrt() * a.sin(), h);
        let aside = if z.x().abs() < 0.7 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let x0 = z.crossed(&aside).normalized().ok()?;
        let y0 = z.crossed(&x0);
        for k in 0..TURNS {
            let (s, c) = (TAU * k as f64 / TURNS as f64).sin_cos();
            let x = x0.scaled(c).added(&y0.scaled(s));
            let seam: Vec<f64> = (0..=ALONG)
                .map(|j| (PI * j as f64 / ALONG as f64 - FRAC_PI_2).sin_cos())
                .map(|(s, c)| off(&z.scaled(s).added(&x.scaled(c))))
                .collect();
            let far = seam.iter().map(|d| d.abs()).fold(f64::INFINITY, f64::min);
            // A seam that is crossed parts the section once more, but poles far off are what counts.
            let crossed = seam.iter().any(|d| *d > 0.) && seam.iter().any(|d| *d < 0.);
            let ends = seam[0].abs().min(seam[ALONG].abs());
            if ends <= CLOSE * r {
                continue;
            }
            let score = if crossed { ends / r - 10. } else { far / r };
            if best.as_ref().is_none_or(|(b, ..)| score > *b) {
                best = Some((score, Dir::from_vec(z).ok()?, Dir::from_vec(x).ok()?));
            }
        }
    }
    let (_, z, x) = best?;
    let s = SphericalSurface::new(Ax3::new(centre, z, x).ok()?, r).ok()?;
    Some(Builder.make_face(Some(Arc::new(Surface::Sphere(s))), precision::confusion()))
}

/// The part of a curve between two of its parameters.
fn part(c: &HCurve, a: f64, b: f64) -> Option<HCurve> {
    let Curve::BSpline(c) = c.as_ref() else { return None };
    let mut c = c.clone();
    c.segment(a, b, precision::p_confusion()).ok()?;
    Some(Arc::new(Curve::BSpline(c)))
}

fn part2d(c: &HCurve2d, a: f64, b: f64) -> Option<HCurve2d> {
    let Curve2d::BSpline(c) = c.as_ref() else { return None };
    let mut c = c.clone();
    c.segment(a, b, precision::p_confusion()).ok()?;
    Some(Arc::new(Curve2d::BSpline(c)))
}

/// Where the curve crosses the sphere's seam.
fn seam_crossings(sphere: &Sphere, c: &HCurve) -> Option<Vec<f64>> {
    let at = sphere.position();
    let (o, xd, yd) = (*at.location(), Vec3::from_dir(at.x_direction()), Vec3::from_dir(at.y_direction()));
    let xy = |t: f64| c.d0(t).ok().map(|p| Vec3::from_points(&o, &p)).map(|v| (v.dot(&xd), v.dot(&yd)));
    let (a, b) = (c.first_parameter(), c.last_parameter());
    const N: usize = 400;
    let mut ts: Vec<f64> = (0..=N).map(|i| a + (b - a) * i as f64 / N as f64).collect();
    let off = |t: f64| xy(t).map(|(x, y)| x.hypot(y));
    let far: Vec<f64> = ts.iter().map(|&t| off(t)).collect::<Option<_>>()?;
    // More of them, ever closer, about each place where the curve comes nearest to the axis.
    let step = (b - a) / N as f64;
    for i in 0..=N {
        if (i > 0 && far[i - 1] < far[i]) || (i < N && far[i + 1] < far[i]) {
            continue;
        }
        let (mut p, mut q) = ((ts[i] - step).max(a), (ts[i] + step).min(b));
        for _ in 0..80 {
            let (s, t) = (p + (q - p) * 0.381966, q - (q - p) * 0.381966);
            if off(s)? < off(t)? { q = t } else { p = s }
        }
        let nearest = 0.5 * (p + q);
        ts.push(nearest);
        let mut d = step;
        while d > 1.0e-12 * (b - a) {
            ts.extend([nearest - d, nearest + d].into_iter().filter(|t| *t > a && *t < b));
            d *= 0.5;
        }
    }
    ts.sort_by(f64::total_cmp);
    let mut found = vec![];
    for w in ts.windows(2) {
        let (mut p, mut q) = (w[0], w[1]);
        let (y0, y1) = (xy(p)?.1, xy(q)?.1);
        if (y0 < 0.) == (y1 < 0.) {
            continue;
        }
        for _ in 0..100 {
            let m = 0.5 * (p + q);
            if m <= p || m >= q {
                break;
            }
            if (xy(m)?.1 < 0.) == (y0 < 0.) { p = m } else { q = m }
        }
        if xy(p)?.0 > 0. {
            found.push(0.5 * (p + q));
        }
    }
    Some(found)
}

/// The sections found with the turned sphere as sections with the sphere as it is, which is the first of the
/// two surfaces or the second. `None` where one cannot be told in its coordinates.
pub(crate) fn turned_back(found: &[Curve3d], ball: &GeomAdaptorSurface, is_first: bool, wanted: bool) -> Result<Option<Vec<Curve3d>>> {
    let Ok(sphere) = ball.sphere() else { return Ok(None) };
    let mut out = vec![];
    for ic in found {
        let Some(c) = ic.curve() else { return Ok(None) };
        let beside = if is_first { ic.second_curve2d() } else { ic.first_curve2d() };
        let (a, b) = (c.first_parameter(), c.last_parameter());
        let place = |t: f64| -> Option<Pnt> { c.d0(t).ok() };
        let Some(mut cuts) = seam_crossings(&sphere, c) else { return Ok(None) };
        let (Some(start), Some(end)) = (place(a), place(b)) else { return Ok(None) };
        let ends = [&start, &end];
        cuts.retain(|&t| {
            let near = (t - a).min(b - t) < 1.0e-3 * (b - a);
            !near || place(t).is_some_and(|p| ends.iter().all(|e| e.distance(&p) > AT_THE_END))
        });
        cuts.insert(0, a);
        cuts.push(b);
        for w in cuts.windows(2) {
            let whole = cuts.len() == 2;
            let Some(piece) = (if whole { Some(c.clone()) } else { part(c, w[0], w[1]) }) else { return Ok(None) };
            let other = match beside {
                Some(p) if !whole => match part2d(p, w[0], w[1]) {
                    None => return Ok(None),
                    some => some,
                },
                p => p.cloned(),
            };
            let own = if wanted {
                match build_adaptive_sphere_pcurve(&sphere, ball, &piece, w[0], w[1]) {
                    None => return Ok(None),
                    some => some,
                }
            } else {
                None
            };
            let (one, two) = if is_first { (own, other) } else { (other, own) };
            out.push(Curve3d::new(Some(piece), one, two, 0., 0.));
        }
    }
    Ok(Some(out))
}
