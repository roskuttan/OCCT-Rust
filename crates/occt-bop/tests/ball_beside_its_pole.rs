// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A ball cut by a wall that passes close beside one of its poles. In the ball's coordinates the section turns by
//! half a circle there within a stretch as short as the gap, and at most angles the result was the whole ball or
//! nothing at all, without an error. Where the poles lie is no matter of the ball's shape, so what comes out has to
//! be the same as with the poles anywhere else.

use occt_bop::{Common, Cut};
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeOneAxis;
use occt_topo::Shape;

const BALL: f64 = 2.0;
/// How far the wall passes beside the pole, before it and past it.
const GAPS: [f64; 7] = [1e-2, 1e-3, 1e-4, 1e-6, 0.0, -1e-6, -1e-3];

fn volume(s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap());
    brep_gprop::volume_properties_eps(s, 1e-9, false, false).unwrap().0.mass()
}

/// A ball around the origin with the given axes.
fn ball(z: Dir, x: Dir) -> Shape {
    let at = Ax2::new(Pnt::new(0., 0., 0.), z, x).unwrap();
    MakeOneAxis::sphere_axes(at, BALL).solid().unwrap().clone().into_shape()
}

fn check(name: &str, tool: &Shape, wanted: f64) {
    let ball = ball(Dir::DZ, Dir::DX);
    let whole = 4.0 / 3.0 * std::f64::consts::PI * BALL.powi(3);
    assert!(wanted > 0.05 * whole && wanted < 0.95 * whole);
    let common = volume(Common::new(ball.clone(), tool.clone()).shape());
    assert!((common - wanted).abs() < 1e-5, "{name}: common {common}, not {wanted}");
    let swapped = volume(Common::new(tool.clone(), ball.clone()).shape());
    assert!((swapped - wanted).abs() < 1e-5, "{name}: the other way round {swapped}, not {wanted}");
    let rest = volume(Cut::new(ball, tool.clone()).shape());
    assert!((rest - whole + wanted).abs() < 1e-5, "{name}: rest {rest}, not {}", whole - wanted);
}

/// The volume two circles have in common, summed over the height of the ball.
fn ball_and_rod(rod: f64, off: f64) -> f64 {
    let lens = |r: f64| {
        if r + rod <= off {
            return 0.0;
        }
        if off <= (r - rod).abs() {
            return std::f64::consts::PI * r.min(rod).powi(2);
        }
        let a = ((off * off + r * r - rod * rod) / (2.0 * off * r)).clamp(-1.0, 1.0).acos();
        let b = ((off * off + rod * rod - r * r) / (2.0 * off * rod)).clamp(-1.0, 1.0).acos();
        r * r * (a - a.sin() * a.cos()) + rod * rod * (b - b.sin() * b.cos())
    };
    let n = 100_000;
    let z = |i: usize| -BALL * (std::f64::consts::PI * i as f64 / n as f64).cos();
    (0..n).map(|i| lens((BALL * BALL - (0.5 * (z(i) + z(i + 1))).powi(2)).sqrt()) * (z(i + 1) - z(i))).sum()
}

#[test]
fn a_rod_beside_the_poles() {
    for gap in GAPS {
        for step in 0..5 {
            let (s, c) = (0.1 + 1.257 * step as f64).sin_cos();
            let (rod, off) = (3.0, 3.0 - gap);
            let at = Ax2::new(Pnt::new(off * c, off * s, -5.0), Dir::DZ, Dir::DX).unwrap();
            let tool = MakeOneAxis::cylinder_axes(at, rod, 10.0).solid().unwrap().clone().into_shape();
            check(&format!("gap {gap}, step {step}"), &tool, ball_and_rod(rod, off));
        }
    }
}

/// Against the same ball with its poles and its seam elsewhere.
fn as_with_other_poles(name: &str, tool: &Shape) {
    let other = ball(Dir::new(0.48, 0.6, 0.64).unwrap(), Dir::new(0.8, 0.0, -0.6).unwrap());
    check(name, tool, volume(Common::new(other, tool.clone()).shape()));
}

#[test]
fn a_leaning_rod_beside_one_pole() {
    for gap in GAPS {
        for step in 0..3 {
            let (s, c) = (0.4 + 2.1 * step as f64).sin_cos();
            let axis = Dir::new(0.3 * c, 0.3 * s, 1.0).unwrap();
            // The rod's axis passes the pole at the rod's radius, straight beside it.
            let (rod, l) = (1.5, 1.09f64.sqrt());
            let to = |t: f64| (t * 0.3 / l + (rod - gap) / l, BALL + t / l - (rod - gap) * 0.3 / l);
            let (r, z) = to(-8.0);
            let at = Ax2::from_pnt_dir(Pnt::new(r * c, r * s, z), axis);
            let tool = MakeOneAxis::cylinder_axes(at, rod, 16.0).solid().unwrap().clone().into_shape();
            as_with_other_poles(&format!("gap {gap}, step {step}"), &tool);
        }
    }
}

#[test]
fn a_ring_beside_one_pole() {
    for gap in GAPS {
        for step in 0..3 {
            let (s, c) = (0.4 + 2.1 * step as f64).sin_cos();
            // A ring lying level with the pole, the outside of its tube beside it.
            let off = 6.0 - gap;
            let at = Ax2::new(Pnt::new(off * c, off * s, BALL - 0.3), Dir::DZ, Dir::DX).unwrap();
            let (ring, tube) = (6.0 - (1.5f64 * 1.5 - 0.09).sqrt(), 1.5);
            let tool = MakeOneAxis::torus_axes(at, ring, tube).solid().unwrap().clone().into_shape();
            as_with_other_poles(&format!("gap {gap}, step {step}"), &tool);
        }
    }
}
