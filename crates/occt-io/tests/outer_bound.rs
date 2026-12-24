// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! `FACE_OUTER_BOUND` is the outline round all the others. After a Boolean the edges of a wire are in no order, so the sign of
//! the area that they enclose one after the other tells nothing.

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Common, Cut};
use occt_gp::{Ax2, Dir, Pnt};
use occt_io::{read_step, write_step};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Explorer, Shape, ShapeEnum};

fn block(a: [f64; 3], b: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(a[0], a[1], a[2]), &Pnt::new(b[0], b[1], b[2])).solid().unwrap().into()
}

fn extent(s: &Shape) -> [f64; 6] {
    let mut b = BndBox::new();
    brep_bnd_lib::add(s, &mut b, false).unwrap();
    let (x0, y0, z0, x1, y1, z1) = b.get().unwrap();
    [-x0, -y0, -z0, x1, y1, z1]
}

/// A block with any of its long corners taken out and three bores along it, cut across in the middle.
#[test]
fn the_outer_bound_is_round_all_others() {
    let mut faces = 0;
    for corners in 0..16 {
        let mut part = block([0.0; 3], [40.0, 30.0, 20.0]);
        for (k, (y, z)) in [(0.0, 0.0), (22.0, 0.0), (0.0, 14.0), (22.0, 14.0)].into_iter().enumerate() {
            if corners >> k & 1 == 1 {
                part = Cut::new(part, block([-1.0, y - 0.5, z - 0.5], [41.0, y + 8.5, z + 6.5])).shape().clone();
            }
        }
        for (y, z, r) in [(11.0, 5.0, 2.0), (19.0, 5.0, 1.7), (15.0, 13.0, 3.0)] {
            let foot = Ax2::from_pnt_dir(Pnt::new(-1.0, y, z), Dir::DX);
            let bore = MakeOneAxis::cylinder_axes(foot, r, 42.0).solid().unwrap().into();
            part = Cut::new(part, bore).shape().clone();
        }
        let part = Common::new(part, block([17.0, -5.0, -5.0], [90.0, 90.0, 90.0])).shape().clone();

        // The reader puts the outer bound of a face first.
        let back = read_step(write_step(&part, "part").unwrap().as_bytes()).unwrap().shape;
        let mut ex = Explorer::find(&back, ShapeEnum::Face);
        while ex.more() {
            let mut wires = Explorer::find(ex.current(), ShapeEnum::Wire);
            let outer = extent(wires.current());
            wires.next();
            faces += i32::from(wires.more());
            while wires.more() {
                let inner = extent(wires.current());
                assert!((0..6).all(|i| inner[i] <= outer[i] + 1e-6), "corners {corners:04b}: {inner:?} is not within {outer:?}");
                wires.next();
            }
            ex.next();
        }
    }
    assert_eq!(faces, 32, "two ends with bores each");
}
