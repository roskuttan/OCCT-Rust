// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Blends in a body with closed rooms inside it.
//!
//! A blend is a matter of the skin it lies on: a ball rolls in the corner of a room as it does along the edge
//! of the body that would fill the room. So each skin with a chosen edge is blended as a body of its own, a
//! room's turned inside out, and the body is put together from its skins again.

use occt_classify::brep_class3d::SolidClassifier;
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_topo::{Builder as BRepBuilder, Edge, Explorer, IndexedMapOfShape, Shape, ShapeEnum};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{top_exp, topods, State};

use crate::chfi3d::solid_builder::{shape_volume, FilletHistory, OnSubShapes};
use crate::error::{Error, Result};

fn shells(s: &Shape) -> Vec<Shape> {
    let mut found = vec![];
    let mut x = Explorer::find(s, ShapeEnum::Shell);
    while x.more() {
        found.push(x.current().clone());
        x.next();
    }
    found
}

/// Whether the shape is one solid with more than one shell.
pub(crate) fn has_rooms(s: &Shape) -> bool {
    let mut x = Explorer::find(s, ShapeEnum::Solid);
    if !x.more() {
        return false;
    }
    x.next();
    !x.more() && shells(s).len() > 1
}

/// Runs `build` on each skin of the input that has an edge of `specs`.
pub(crate) fn skin_by_skin<S: OnSubShapes>(
    input: &Shape,
    specs: &[S],
    edge: impl Fn(&S) -> Edge,
    build: impl Fn(&Shape, &[S]) -> Result<(Shape, FilletHistory)>,
) -> Result<(Shape, FilletHistory)> {
    let bb = BRepBuilder;
    let mut history = FilletHistory::default();
    let body = |skin: &Shape| -> Result<Shape> {
        let solid = bb.make_solid();
        bb.add(solid.as_shape(), skin)?;
        Ok(solid.as_shape().clone())
    };
    let mut left = specs.len();
    let mut skins: Vec<(Shape, bool)> = vec![];
    for skin in shells(input) {
        let mut own = IndexedMapOfShape::new();
        top_exp::map_shapes(&skin, ShapeEnum::Edge, &mut own);
        let chosen: Vec<&S> = specs.iter().filter(|s| own.contains(edge(s).as_shape())).collect();
        if chosen.is_empty() {
            skins.push((skin, false));
            continue;
        }
        left -= chosen.len();
        let mut solid = body(&skin)?;
        let turned = shape_volume(&solid) < 0.;
        if turned {
            solid = body(&skin.reversed())?;
        }
        let back = |s: &Shape| if turned { s.reversed() } else { s.clone() };
        let of_body = |s: &Shape| Ok(if s.shape_type() == ShapeEnum::Face { back(s) } else { s.clone() });
        let chosen = chosen.into_iter().map(|s| s.on(&of_body)).collect::<Result<Vec<_>>>()?;
        let (result, found) = build(&solid, &chosen)?;
        skins.extend(shells(&result).iter().map(|s| (back(s), true)));
        let turn = |lists: std::collections::HashMap<_, Vec<Shape>>| {
            lists.into_iter().map(|(k, l)| (k, l.iter().map(back).collect::<Vec<_>>())).collect::<Vec<_>>()
        };
        history.generated.extend(turn(found.generated));
        history.modified.extend(turn(found.modified));
        history.deleted.extend(found.deleted);
    }
    if left > 0 {
        return Err(Error::NoSuchObject("an edge to blend is on no skin of the body"));
    }
    // A blend that takes material away between two skins may open one into the other.
    for (i, (a, changed)) in skins.iter().enumerate() {
        for (b, other) in &skins[..i] {
            if *changed || *other {
                let apart = DistShapeShape::new(a, b, ExtFlag::Min, ExtAlgo::Grad, 1);
                if !apart.is_ok_and(|d| d.value().is_ok_and(|d| d > 1e-7)) {
                    return Err(Error::NotDone("a blend runs into another skin of the body"));
                }
            }
        }
    }
    // A blend may take away all the material around a room, and the room with it.
    let outside = skins
        .iter()
        .filter(|(_, changed)| *changed)
        .map(|(skin, _)| body(skin))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .find(|solid| shape_volume(solid) > 0.);
    if let Some(outside) = outside {
        let mut within = SolidClassifier::new(&outside).map_err(|e| Error::Message(e.to_string()))?;
        let mut kept = vec![];
        for (skin, changed) in skins {
            if shape_volume(&body(&skin)?) < 0. {
                let corner = Explorer::find(&skin, ShapeEnum::Vertex);
                let corner = topods::vertex(corner.current()).map_err(|e| Error::Message(e.to_string()))?;
                within.perform(&brep_tool::pnt(&corner), 1e-7).map_err(|e| Error::Message(e.to_string()))?;
                if within.state() == State::Out {
                    let mut faces = Explorer::find(&skin, ShapeEnum::Face);
                    while faces.more() {
                        history.record_deleted(faces.current());
                        faces.next();
                    }
                    continue;
                }
            }
            kept.push((skin, changed));
        }
        skins = kept;
    }
    let solid = bb.make_solid();
    for (skin, _) in &skins {
        bb.add(solid.as_shape(), skin)?;
    }
    Ok((solid.as_shape().clone(), history))
}
