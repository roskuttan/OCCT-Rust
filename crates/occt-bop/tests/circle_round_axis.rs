// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Circles round the axis of a cone, sphere or torus lie in its face as a whole or not at all.

use occt_brepbuilder::MakeEdge;
use occt_gp::{Ax2, Circ, Dir, Pnt, Vec3};
use occt_inttools::{Context, EdgeFace};
use occt_prim::api::MakeOneAxis;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum};

fn axis() -> Ax2 {
    Ax2::new(Pnt::new(1., 2., 3.), Dir::new(1., 2., -2.).unwrap(), Dir::new(2., 1., 2.).unwrap()).unwrap()
}

/// The largest face, which is the round one.
fn round_face(solid: &Shape) -> Face {
    let mut ex = Explorer::find(solid, ShapeEnum::Face);
    let mut faces = Vec::new();
    while ex.more() {
        faces.push(Face::try_from(ex.current().clone()).unwrap());
        ex.next();
    }
    let area = |f: &Face| occt_gprop::brep_gprop::surface_properties(f.as_shape(), false).unwrap().mass();
    faces.into_iter().max_by(|a, b| area(a).total_cmp(&area(b))).unwrap()
}

/// Whether the circle of radius `rho` at the height `z` is in the face as a whole. None if it is not in it at all.
fn whole(face: &Face, rho: f64, z: f64) -> Option<bool> {
    let a = axis();
    let center = a.location().translated(&Vec3::from_dir(a.direction()).scaled(z));
    let circle = Circ::new(Ax2::new(center, *a.direction(), *a.x_direction()).unwrap(), rho).unwrap();
    let edge: Edge = MakeEdge::curve(&MakeEdge::circle(&circle)).unwrap().edge().unwrap().clone();
    let mut both = EdgeFace::new();
    both.set_edge(edge);
    both.set_face(face.clone());
    both.set_range_bounds(0., 2. * std::f64::consts::PI);
    both.perform(&mut Context::new()).unwrap();
    assert!(both.is_done());
    let parts = both.common_parts();
    assert!(parts.len() < 2, "{} parts", parts.len());
    parts.first().map(|p| (p.range1().last() - p.range1().first() - 2. * std::f64::consts::PI).abs() < 1e-9)
}

#[test]
fn round_a_torus() {
    let face = round_face(MakeOneAxis::torus_axes(axis(), 6., 2.).solid().unwrap().as_shape());
    for a in [0.1_f64, 1.3, 2.9, 4.4] {
        assert_eq!(whole(&face, 6. + 2. * a.cos(), 2. * a.sin()), Some(true));
        for r in [1.999, 2.001] {
            assert_eq!(whole(&face, 6. + r * a.cos(), r * a.sin()), None);
        }
    }
}

#[test]
fn round_a_sphere() {
    let face = round_face(MakeOneAxis::sphere_axes(axis(), 5.).solid().unwrap().as_shape());
    for a in [-1.2_f64, 0.3, 1.] {
        assert_eq!(whole(&face, 5. * a.cos(), 5. * a.sin()), Some(true));
        for r in [4.999, 5.001] {
            assert_eq!(whole(&face, r * a.cos(), r * a.sin()), None);
        }
    }
}

#[test]
fn round_a_cone() {
    let face = round_face(MakeOneAxis::cone_axes(axis(), 6., 2., 8.).unwrap().solid().unwrap().as_shape());
    for z in [1., 4., 7.] {
        assert_eq!(whole(&face, 6. - z / 2., z), Some(true));
        for d in [-0.001, 0.001] {
            assert_eq!(whole(&face, 6. - z / 2. + d, z), None);
        }
    }
}
