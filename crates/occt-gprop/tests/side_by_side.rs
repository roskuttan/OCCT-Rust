//! The faces of a solid are integrated on several threads. The answer has to be the same number, bit for bit, as on one.

use std::sync::Arc;

use occt_geom::{SphericalSurface, Surface, ToroidalSurface};
use occt_gp::{Ax2, Ax3, Dir, Pnt};
use occt_gprop::{brep_gprop, volume_properties, GProps};
use occt_topo::{Builder, Face, Shape};

/// Closed faces of many sizes, some of them turned inside out: enough for every thread to get some.
fn many_faces() -> Vec<Shape> {
    (0..60)
        .map(|i| {
            let k = i as f64;
            let at = Pnt::new(17.0 * k, 3.1 * k - 40.0, (k * 0.7).sin() * 25.0);
            let ax = Ax3::from(&Ax2::from_pnt_dir(at, Dir::new(1.0 + k, 2.0, 3.0 - 0.1 * k).unwrap()));
            let s = if i % 3 == 0 {
                Surface::Sphere(SphericalSurface::new(ax, 1.0 + 0.3 * k).unwrap())
            } else {
                Surface::Torus(ToroidalSurface::new(ax, 6.0 + 0.2 * k, 1.0 + 0.05 * k).unwrap())
            };
            let f = Builder.make_face(Some(Arc::new(s)), 1e-7).into_shape();
            if i % 7 == 0 { f.reversed() } else { f }
        })
        .collect()
}

fn bits(g: &GProps) -> Vec<u64> {
    let (c, m) = (g.centre_of_mass(), g.matrix_of_inertia());
    let mut v = vec![g.mass(), c.x(), c.y(), c.z()];
    for r in 1..=3 {
        for k in 1..=3 {
            v.push(m.value(r, k).unwrap());
        }
    }
    v.into_iter().map(f64::to_bits).collect()
}

#[test]
fn every_number_of_threads_gives_the_same_bits() {
    let faces = many_faces();
    let mut all = Builder.make_compound().into_shape();
    for f in &faces {
        Builder.add(&mut all, f).unwrap();
    }
    occt_parallel::set_threads(1);
    let one = volume_properties(&all, false, false).unwrap();
    let shared = volume_properties(&all, false, true).unwrap();
    for n in [2, 3, 8, 32] {
        occt_parallel::set_threads(n);
        for _ in 0..5 {
            assert_eq!(bits(&volume_properties(&all, false, false).unwrap()), bits(&one), "{n} threads");
            assert_eq!(bits(&volume_properties(&all, false, true).unwrap()), bits(&shared), "{n} threads, shared skipped");
        }
    }
    // Each face alone, seen from any one point, adds up to the same volume: every face here is closed.
    let list: Vec<Face> = faces.iter().map(|f| occt_topo::topods::face(f).unwrap()).collect();
    for at in [Pnt::new(0.0, 0.0, 0.0), Pnt::new(300.0, -80.0, 12.0)] {
        let sum: f64 = brep_gprop::face_volumes(&list, at).unwrap().iter().sum();
        assert!((sum - one.mass()).abs() < 1e-8 * one.mass().abs(), "{sum} against {}", one.mass());
    }
    occt_parallel::set_threads(0);
}
