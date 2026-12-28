// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Solids whose faces came back from a STEP file with a loop in the wrong place, and so not valid.

use occt_check::Analyzer;
use occt_gprop::brep_gprop::volume_properties_eps;
use occt_io::{read_step, write_step};
use occt_topo::Shape;

fn volume(name: &str, s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{name}: not valid");
    volume_properties_eps(s, 1e-9, false, false).unwrap().0.mass()
}

fn check(name: &str, file: &str) {
    let read = read_step(file.as_bytes()).unwrap().shape;
    let was = volume(name, &read);
    let again = read_step(write_step(&read, "part").unwrap().as_bytes()).unwrap().shape;
    let is = volume(name, &again);
    assert!(was > 0.0 && (was - is).abs() < 1e-7 * was, "{name}: volume {was} came back as {is}");
}

/// Faces of tori with holes in them, where the file names a hole as the outline: the other holes were laid
/// beside it instead of beside the outline, one turn away from the face.
#[test]
fn holes_named_before_the_outline() {
    check("tori", include_str!("data/tori_with_holes_first.step"));
}

/// Rounds around corners whose radius is that of the round but for a millionth: the torus closes up to a circle
/// a few microns around, and the loop along it was moved by a turn as if it went over a pole.
#[test]
fn a_loop_along_a_circle_almost_a_point() {
    check("rounds", include_str!("data/corner_as_round_as_its_rounds.step"));
}

/// An edge a hundredth long across a ball and a cylinder: a straight line was taken for its image on both,
/// further off them than the edge is wide.
#[test]
fn a_short_edge_across_curved_faces() {
    check("chain", include_str!("data/chain_with_short_edges.step"));
}
