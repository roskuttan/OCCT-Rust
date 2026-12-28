//! Edge blends with non-circular sections (`MakeFillet::add_section`): conic, elliptic
//! (asymmetric), curvature-continuous and caller-defined Bézier sections. Not in OCCT, whose blends
//! are always circular, so the references are closed forms; where a section reduces to the circular
//! round, the result is checked against `add_radius` on the same edge. Also the variable radius
//! made as the envelope of its rolling balls (`VariableSection::Envelope`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_bop::{Common, Cut, Fuse};
use occt_fillet::{BlendSection, FilletShape, MakeFillet, VariableSection};
use occt_geom::{GeomCurve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};
use occt_topo::{Edge, Face, IndexedMapOfShape, Location, Shape, ShapeEnum};

fn edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !bt::degenerated(e))
        .collect()
}

fn faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent()).filter_map(|i| to_face(map.find_key(i)).ok()).collect()
}

fn edge_mid(e: &Edge) -> Pnt {
    let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else {
        panic!("edge without curve")
    };
    c.value(0.5 * (a + b)).unwrap()
}

fn edge_at(s: &Shape, p: Pnt) -> Edge {
    edges(s)
        .into_iter()
        .find(|e| edge_mid(e).distance(&p) < 1e-6)
        .unwrap_or_else(|| panic!("no edge with midpoint {p:?}"))
}

/// The edge whose every point satisfies `pred` (checked at its ends and middle).
fn edge_where(s: &Shape, pred: impl Fn(&Pnt) -> bool) -> Edge {
    edges(s)
        .into_iter()
        .find(|e| {
            let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else { return false };
            [a, 0.5 * (a + b), b].iter().all(|&t| pred(&c.value(t).unwrap()))
        })
        .expect("no such edge")
}

/// The face all of whose vertices satisfy `pred`.
fn face_where(s: &Shape, pred: impl Fn(&Pnt) -> bool) -> Face {
    faces(s)
        .into_iter()
        .find(|f| {
            let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
            let mut any = false;
            while ex.more() {
                any = true;
                if !pred(&bt::pnt(&to_vertex(ex.current()).unwrap())) {
                    return false;
                }
                ex.next();
            }
            any
        })
        .expect("no such face")
}

fn vol_area(s: &Shape) -> (f64, f64) {
    let (vp, _) = brep_gprop::volume_properties_gk(s, 1e-9, false, true, false, false, false).unwrap();
    let (sp, _) = brep_gprop::surface_properties_eps(s, 1e-9, false).unwrap();
    (vp.mass(), sp.mass())
}

fn assert_valid(label: &str, s: &Shape) {
    let ana = match Analyzer::new(s, true) {
        Ok(a) => a,
        Err(occt_check::Error::NotImplemented(_)) => Analyzer::new(s, false).unwrap(),
        Err(e) => panic!("{label}: {e}"),
    };
    assert!(ana.is_valid(s).unwrap(), "{label}: invalid result");
}

fn assert_close(label: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1e-300),
        "{label}: got {got}, want {want} (rel err {:e})",
        (got - want).abs() / want.abs()
    );
}

fn section_blend(s: &Shape, e: &Edge, sec: BlendSection, d1: f64, d2: f64, f: Option<&Face>) -> Shape {
    let mut mk = MakeFillet::new(s.clone());
    mk.add_section(sec, d1, d2, e, f).unwrap();
    mk.build();
    assert!(mk.is_done(), "section blend failed: {:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

fn block() -> Shape {
    MakeBox::new(20.0, 10.0, 10.0).solid().unwrap().as_shape().clone()
}

fn cylinder(r: f64, h: f64) -> Shape {
    let ax2 = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap())
        .unwrap();
    MakeOneAxis::cylinder_axes(ax2, r, h).solid().unwrap().as_shape().clone()
}

fn top_rim(s: &Shape, r: f64, h: f64) -> Edge {
    edge_where(s, |p| (p.z() - h).abs() < 1e-7 && ((p.x().hypot(p.y())) - r).abs() < 1e-7)
}

/// Extrude a polygon in the plane z = 0 along +z.
fn prism_xy(pts: &[(f64, f64)], h: f64) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
        let e = MakeEdge::from_points(&Pnt::new(a.0, a.1, 0.0), &Pnt::new(b.0, b.1, 0.0)).unwrap().edge().unwrap().clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let ax3 = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let pln = Arc::new(Surface::Plane(Plane::new(ax3)));
    let f = MakeFace::surface_wire(&pln, &w, true).unwrap().face_result().unwrap().clone();
    MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, h), false, true).unwrap().shape
}

/// Bernstein coefficients of the degree-n polynomial with power coefficients `c`.
fn bernstein(c: &[f64]) -> Vec<f64> {
    let n = c.len() - 1;
    let binom = |n: usize, k: usize| -> f64 { (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64) };
    (0..=n).map(|i| (0..=i).map(|k| binom(i, k) / binom(n, k) * c[k]).sum()).collect()
}

#[test]
fn conic_parabola_on_a_block_edge() {
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let r = section_blend(&b, &e, BlendSection::Conic { rho: 0.5 }, 3.0, 3.0, None);
    assert_valid("conic", &r);
    let (v, a) = vol_area(&r);
    assert_close("conic volume", v, 1985.0, 1e-9);
    assert_close("conic area", a, 967.0 + 15.0 * 2f64.sqrt() * (1.0 + 2f64.sqrt()).ln(), 1e-9);
}

#[test]
fn curvature_continuous_quartic_on_a_block_edge() {
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let r = section_blend(&b, &e, BlendSection::Curvature, 3.0, 3.0, None);
    assert_valid("g2", &r);
    let (v, a) = vol_area(&r);
    assert_close("g2 volume", v, 1991.0, 1e-9);
    assert_close("g2 area", a, 989.543_194_396_835_3, 1e-9);
}

#[test]
fn parabolic_blend_on_a_cylinder_rim() {
    let c = cylinder(5.0, 10.0);
    let e = top_rim(&c, 5.0, 10.0);
    let r = section_blend(&c, &e, BlendSection::Conic { rho: 0.5 }, 2.0, 2.0, None);
    assert_valid("parabolic rim", &r);
    let (v, a) = vol_area(&r);
    assert_close("parabolic rim volume", v, 766.129_728_455_431, 1e-9);
    assert_close("parabolic rim area", a, 446.199_358_258_659_23, 1e-9);
}

#[test]
fn elliptic_round_on_a_cylinder_rim_at_two_scales() {
    for scale in [1.0, 0.01] {
        let c = cylinder(5.0 * scale, 10.0 * scale);
        let e = top_rim(&c, 5.0 * scale, 10.0 * scale);
        let top = face_where(&c, |p| (p.z() - 10.0 * scale).abs() < 1e-9 * scale.max(1e-3));
        let r = section_blend(&c, &e, BlendSection::Elliptic, 1.0 * scale, 3.0 * scale, Some(&top));
        assert_valid("elliptic rim", &r);
        let (v, a) = vol_area(&r);
        assert_close("elliptic rim volume", v, 766.075_973_464_239_6 * scale.powi(3), 1e-9);
        assert_close("elliptic rim area", a, 448.137_747_251_428_27 * scale.powi(2), 1e-9);
        // The setbacks land where asked: the top is left a disk of radius 4 (scaled).
        let top_after = face_where(&r, |p| (p.z() - 10.0 * scale).abs() < 1e-9 * scale.max(1e-3));
        let (sp, _) = brep_gprop::surface_properties_eps(top_after.as_shape(), 1e-9, false).unwrap();
        assert_close("elliptic rim top", sp.mass(), PI * 16.0 * scale * scale, 1e-9);
    }
}

#[test]
fn asymmetric_round_follows_its_reference_face() {
    // Quarter ellipse at a square edge: removed section area d1·d2·(1 − π/4) either way round, but
    // the top keeps 20 − d_top of its length.
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let top = face_where(&b, |p| (p.z() - 10.0).abs() < 1e-9);
    let end = face_where(&b, |p| (p.x() - 20.0).abs() < 1e-9);
    for (rf, d_top) in [(&top, 1.0), (&end, 3.0)] {
        let r = section_blend(&b, &e, BlendSection::Elliptic, 1.0, 3.0, Some(rf));
        assert_valid("asymmetric", &r);
        let (v, _) = vol_area(&r);
        assert_close("asymmetric volume", v, 2000.0 - 10.0 * 3.0 * (1.0 - PI / 4.0), 1e-9);
        let top_after = face_where(&r, |p| (p.z() - 10.0).abs() < 1e-9);
        let (sp, _) = brep_gprop::surface_properties_eps(top_after.as_shape(), 1e-9, false).unwrap();
        assert_close("asymmetric top", sp.mass(), 10.0 * (20.0 - d_top), 1e-9);
    }
}

#[test]
fn elliptic_with_equal_setbacks_is_the_circular_round_at_any_angle() {
    // Regular hexagonal prism: its sides meet at 120°, so the round of radius r sets back r/√3.
    let hex: Vec<(f64, f64)> = (0..6).map(|k| {
        let t = PI / 3.0 * k as f64;
        (6.0 * t.cos(), 6.0 * t.sin())
    }).collect();
    let p = prism_xy(&hex, 10.0);
    let e = edge_at(&p, Pnt::new(6.0, 0.0, 5.0));
    let r_round = 1.5;
    let d = r_round / 3f64.sqrt();
    let ell = section_blend(&p, &e, BlendSection::Elliptic, d, d, None);
    let mut mk = MakeFillet::new(p.clone());
    mk.add_radius(r_round, &e);
    mk.build();
    assert!(mk.is_done());
    let circ = mk.shape().unwrap().clone();
    assert_valid("hex elliptic", &ell);
    let (ve, ae) = vol_area(&ell);
    let (vc, ac) = vol_area(&circ);
    assert_close("hex volume vs round", ve, vc, 1e-9);
    assert_close("hex area vs round", ae, ac, 1e-9);
}

#[test]
fn concave_conic_fills_an_inside_edge() {
    // L-shaped block, inside edge along y at (x, z) = (6, 4): a parabola with setbacks 2 adds the
    // corner's triangle less the parabolic segment, 2 − (2/3)·2, along 10.
    let pts = [(0.0, 0.0), (20.0, 0.0), (20.0, 4.0), (6.0, 4.0), (6.0, 12.0), (0.0, 12.0)];
    let l = prism_xy(&pts, 10.0);
    let v0 = vol_area(&l).0;
    let e = edge_at(&l, Pnt::new(6.0, 4.0, 5.0));
    let r = section_blend(&l, &e, BlendSection::Conic { rho: 0.5 }, 2.0, 2.0, None);
    assert_valid("concave conic", &r);
    assert_close("concave conic volume", vol_area(&r).0, v0 + 10.0 * (2.0 / 3.0), 1e-9);
    let r = section_blend(&l, &e, BlendSection::Curvature, 2.0, 2.0, None);
    assert_valid("concave g2", &r);
    // Quartic section on a square corner of setback d: the area between it and the corner is 0.1·d².
    assert_close("concave g2 volume", vol_area(&r).0, v0 + 10.0 * 0.1 * 4.0, 1e-9);
}

#[test]
fn bezier_section_with_zero_end_curvature() {
    // fillet/polynomial-round-with-zero-end-curvature: the degree-7 section
    // X(t) = t − 9/5 t⁵ + 2t⁶ − 4/7 t⁷, Y(t) = 2t³ − t⁴, (x, y) = (10 − 3X(1) + 3X(t), 3Y(t)),
    // on the upright edge at (10, 0) of the block [0,10]×[0,8]×[0,6].
    let b = MakeBox::new(10.0, 8.0, 6.0).solid().unwrap().as_shape().clone();
    let e = edge_at(&b, Pnt::new(10.0, 0.0, 3.0));
    let bottom = face_where(&b, |p| p.y().abs() < 1e-9);
    let xc = [0.0, 1.0, 0.0, 0.0, 0.0, -9.0 / 5.0, 2.0, -4.0 / 7.0];
    let yc = [0.0, 0.0, 0.0, 2.0, -1.0, 0.0, 0.0, 0.0];
    let a1: f64 = xc.iter().sum();
    let (bx, by) = (bernstein(&xc), bernstein(&yc));
    // Contact coordinates: along y = 0 away from the edge, a = 1 − X/X(1); along x = 10, b = Y.
    let poles: Vec<(f64, f64)> = bx.iter().zip(&by).map(|(&x, &y)| (1.0 - x / a1, y)).collect();
    let sec = BlendSection::Bezier { poles, weights: None };
    let r = section_blend(&b, &e, sec, 3.0 * a1, 3.0, Some(&bottom));
    assert_valid("polynomial", &r);
    let (v, a) = vol_area(&r);
    assert_close("polynomial volume", v, 475.663_636_363_636_4, 1e-9);
    assert_close("polynomial area", a, 369.925_974_025_974, 1e-9);
}

#[test]
fn section_blend_refuses_what_it_cannot_make() {
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let mut mk = MakeFillet::new(b.clone());
    assert!(mk.add_section(BlendSection::Conic { rho: 1.2 }, 3.0, 3.0, &e, None).is_err());
    assert!(mk.add_section(BlendSection::Conic { rho: 0.5 }, -1.0, 3.0, &e, None).is_err());
    // A tangent-free Bézier is not a blend.
    let kinked = BlendSection::Bezier { poles: vec![(1.0, 0.0), (0.5, 0.5), (0.0, 1.0)], weights: None };
    assert!(mk.add_section(kinked, 3.0, 3.0, &e, None).is_err());
    // Setbacks past the faces.
    let mut mk = MakeFillet::new(b.clone());
    mk.add_section(BlendSection::Curvature, 30.0, 3.0, &e, None).unwrap();
    mk.build();
    assert!(!mk.is_done());
}

fn ball(r: f64) -> Shape {
    MakeOneAxis::sphere(r).solid().unwrap().as_shape().clone()
}

/// The positive octant of the spherical wall 2 ≤ |p| ≤ 8.
fn hollow_octant() -> Shape {
    let shell = Cut::new(ball(8.0), ball(2.0));
    assert!(shell.is_done() && !shell.has_errors());
    let oct = Common::new(shell.shape().clone(), MakeBox::new(9.0, 9.0, 9.0).solid().unwrap().as_shape().clone());
    assert!(oct.is_done() && !oct.has_errors());
    oct.shape().clone()
}

fn octant_round(vs: VariableSection) -> Shape {
    // fillet/spherical-octant-variable-round: the +z radial edge between x = 0 and y = 0, balls of
    // radius r = z/√2 centred r from both planes, run out to both spheres.
    let o = hollow_octant();
    let e = edge_where(&o, |p| p.x().abs() < 1e-9 && p.y().abs() < 1e-9 && p.z() > 1.0);
    let (Some(c), a, _) = bt::curve_transformed(&e).unwrap() else { panic!() };
    let z_first = c.value(a).unwrap().z();
    let (r_first, r_last) = if z_first < 5.0 { (2.0, 8.0) } else { (8.0, 2.0) };
    let mut mk = MakeFillet::new(o);
    mk.add_variable_linear(r_first / 2f64.sqrt(), r_last / 2f64.sqrt(), &e);
    mk.set_variable_section(1, vs).unwrap();
    mk.build();
    assert!(mk.is_done(), "octant round failed: {:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

#[test]
fn variable_round_as_the_envelope_of_its_balls() {
    let r = octant_round(VariableSection::Envelope);
    assert_valid("octant envelope", &r);
    let (v, a) = vol_area(&r);
    // 168Ω and 68Ω + 30P, Ω = π − √3β, P = 3π/2 − 2 atan(1/√2) + β, β = acos(1/√3).
    let beta = (1.0 / 3f64.sqrt()).acos();
    let omega = PI - 3f64.sqrt() * beta;
    let perim = 1.5 * PI - 2.0 * (1.0 / 2f64.sqrt()).atan() + beta;
    assert_close("octant envelope volume", v, 168.0 * omega, 1e-9);
    assert_close("octant envelope area", a, 68.0 * omega + 30.0 * perim, 1e-9);
    // OCCT's circles square to the spine cut deeper: the balls poke through them. (Its tool, swept
    // past the spheres, used to get caps wound clockwise in (u, v) and the cut left the solid open.)
    let occt = octant_round(VariableSection::SpineNormal);
    assert_valid("octant spine-normal", &occt);
    let (v_occt, _) = vol_area(&occt);
    assert!(v_occt < v - 1e-3, "spine-normal {v_occt} vs envelope {v}");
}

#[test]
fn envelope_needs_a_linear_radius_on_a_straight_edge() {
    let c = cylinder(5.0, 10.0);
    let e = top_rim(&c, 5.0, 10.0);
    let mut mk = MakeFillet::new(c);
    mk.add_variable_linear(1.0, 2.0, &e);
    mk.set_variable_section(1, VariableSection::Envelope).unwrap();
    mk.build();
    assert!(!mk.is_done());
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let mut mk = MakeFillet::new(b);
    mk.add_variable(1.0, 2.0, &e); // OCCT's S-shaped law
    mk.set_variable_section(1, VariableSection::Envelope).unwrap();
    mk.build();
    assert!(!mk.is_done());
}



#[test]
fn fillet_shape_modes_are_occts_circle() {
    // OCCT 8.0.2 golden (BRepFilletAPI_MakeFillet(box 20×10×10, mode).Add(3, top/end edge)): all three
    // ChFi3d_FilletShape modes approximate the same circular section and give the same solid.
    for mode in [FilletShape::Rational, FilletShape::QuasiAngular, FilletShape::Polynomial] {
        let b = block();
        let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
        let mut mk = MakeFillet::with_shape(b, mode);
        mk.add_radius(3.0, &e);
        mk.build();
        assert!(mk.is_done());
        let (v, a) = vol_area(mk.shape().unwrap());
        assert_close("mode volume", v, 1_980.685_834_705_77, 1e-11);
        assert_close("mode area", a, 983.261_056_745_001, 1e-11);
    }
}

/// A 20 × 10 × 10 block whose upright edges are rounded with radius 3, on all corners or on one.
fn rounded_block(corners: usize) -> Shape {
    let b = block();
    let mut mk = MakeFillet::new(b.clone());
    let at = [(20.0, 10.0), (0.0, 10.0), (0.0, 0.0), (20.0, 0.0)];
    for (x, y) in &at[..corners] {
        mk.add_radius(3.0, &edge_at(&b, Pnt::new(*x, *y, 5.0)));
    }
    mk.build();
    assert!(mk.is_done(), "{:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

/// What a curvature-continuous blend of setback 1 takes from a square edge: the area, and how far its
/// centroid is from either face.
const G2_AREA: f64 = 0.1;
const G2_CENTROID: f64 = 10.0 / 63.0;

#[test]
fn a_run_of_lines_and_arcs_is_one_blend() {
    // Whichever of its edges are named, the run around the rounded corner is the same.
    let s = rounded_block(1);
    let run = [Pnt::new(20.0, 3.5, 10.0), Pnt::new(17.0 + 4.5f64.sqrt(), 7.0 + 4.5f64.sqrt(), 10.0), Pnt::new(8.5, 10.0, 10.0)];
    let v0 = vol_area(&s).0;
    let blend = |named: usize, sec: Option<BlendSection>| {
        let mut mk = MakeFillet::new(s.clone());
        for (_, p) in run.iter().enumerate().filter(|(i, _)| named >> i & 1 == 1) {
            let e = edge_at(&s, *p);
            match &sec {
                Some(c) => mk.add_section(c.clone(), 1.0, 1.0, &e, None).unwrap(),
                None => mk.add_radius(1.0, &e),
            }
        }
        mk.build();
        assert!(mk.is_done(), "edges {named:03b}: {:?}", mk.last_error());
        assert_valid("run", mk.shape().unwrap());
        vol_area(mk.shape().unwrap())
    };
    let round = blend(0b111, None);
    let smooth = v0 - G2_AREA * (7.0 + 17.0 + 0.5 * PI * (3.0 - G2_CENTROID));
    for named in 1..8 {
        let (v, a) = blend(named, Some(BlendSection::Elliptic));
        assert_close("elliptic run volume", v, round.0, 1e-9);
        assert_close("elliptic run area", a, round.1, 1e-9);
        assert_close("g2 run volume", blend(named, Some(BlendSection::Curvature)).0, smooth, 1e-9);
    }
}

#[test]
fn a_blend_goes_all_around_a_rounded_block() {
    let s = rounded_block(4);
    let r = section_blend(&s, &edge_at(&s, Pnt::new(10.0, 0.0, 10.0)), BlendSection::Curvature, 1.0, 1.0, None);
    assert_valid("around", &r);
    let v = vol_area(&s).0 - G2_AREA * (2.0 * (14.0 + 4.0) + 2.0 * PI * (3.0 - G2_CENTROID));
    assert_close("around volume", vol_area(&r).0, v, 1e-9);
}

#[test]
fn a_blend_goes_all_around_the_floor_of_a_pocket() {
    // The rounded block sunk 6 deep into a larger one: along the floor the blend adds material.
    let tool = rounded_block(4);
    let big = MakeBox::from_corners(&Pnt::new(-5.0, -5.0, -5.0), &Pnt::new(25.0, 15.0, 6.0)).solid().unwrap().as_shape().clone();
    let s = Cut::new(big, tool).shape().clone();
    let r = section_blend(&s, &edge_at(&s, Pnt::new(10.0, 0.0, 0.0)), BlendSection::Curvature, 1.0, 1.0, None);
    assert_valid("floor", &r);
    let v = vol_area(&s).0 + G2_AREA * (2.0 * (14.0 + 4.0) + 2.0 * PI * (3.0 - G2_CENTROID));
    assert_close("floor volume", vol_area(&r).0, v, 1e-9);
}

#[test]
fn blends_on_opposite_edges_do_not_overlap() {
    // The ends of the block are 10 wide, so two blends fit there up to a setback of 5.
    let b = block();
    let up = |d: f64| {
        let mut mk = MakeFillet::new(b.clone());
        for (x, y) in [(20.0, 0.0), (20.0, 10.0)] {
            mk.add_section(BlendSection::Curvature, d, d, &edge_at(&b, Pnt::new(x, y, 5.0)), None).unwrap();
        }
        mk.build();
        mk
    };
    let r = up(5.0);
    assert!(r.is_done(), "{:?}", r.last_error());
    assert_valid("touching", r.shape().unwrap());
    assert_close("touching volume", vol_area(r.shape().unwrap()).0, 2000.0 - 2.0 * G2_AREA * 25.0 * 10.0, 1e-9);
    for d in [5.001, 5.5, 8.0] {
        assert!(!up(d).is_done(), "a setback of {d} overlaps");
    }
}

/// The edges of `s` whose both ends satisfy `pred`.
fn edges_where(s: &Shape, pred: impl Fn(&Pnt) -> bool) -> Vec<Edge> {
    let ends = |e: &Edge| {
        let (a, b) = top_exp::vertices(e, false);
        [bt::pnt(&a), bt::pnt(&b)]
    };
    edges(s).into_iter().filter(|e| ends(e).iter().all(&pred)).collect()
}

fn blend_all(s: &Shape, es: &[Edge], sec: &BlendSection, d: f64) -> MakeFillet {
    let mut mk = MakeFillet::new(s.clone());
    for e in es {
        mk.add_section(sec.clone(), d, d, e, None).unwrap();
    }
    mk.build();
    assert!(mk.is_done(), "{:?}", mk.last_error());
    mk
}

/// How many vertices lie off every plane of the block: the points in the middle of creased corners.
fn free_points(s: &Shape, size: [f64; 3]) -> usize {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut map);
    let inside = |x: f64, l: f64| x > 1e-6 && x < l - 1e-6;
    (1..=map.extent())
        .map(|i| bt::pnt(&to_vertex(map.find_key(i)).unwrap()))
        .filter(|p| inside(p.x(), size[0]) && inside(p.y(), size[1]) && inside(p.z(), size[2]))
        .count()
}

/// What is taken off a cube of side 1 at the corner where three curvature-continuous blends of setback 1
/// meet: 1 − ∫ of the patch `X = (f(v)·f(u), f(v)·g(u), g(v))`, by the divergence theorem in polar form:
/// the volume under it is ∫ f(v)²·g'(v) dv times twice the section's area in (f, g).
fn corner_taken() -> f64 {
    let f = |t: f64| 1.0 - (1.0 - t).powi(4) - 2.0 * t * (1.0 - t).powi(3);
    let n = 20000;
    let (mut area, mut height) = (0.0, 0.0);
    for i in 0..n {
        let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        let m = 0.5 * (a + b);
        // f rises where g(t) = f(1 − t) falls.
        area += f(1.0 - m) * (f(b) - f(a));
        height += f(m).powi(2) * (f(1.0 - a) - f(1.0 - b));
    }
    1.0 - area * height
}

#[test]
fn three_smooth_blends_meet_in_one_patch() {
    let b = block();
    let origin = |p: &Pnt| p.x().hypot(p.y()).hypot(p.z()) < 1e-6;
    let three: Vec<Edge> = edges(&b)
        .into_iter()
        .filter(|e| {
            let (p, q) = top_exp::vertices(e, false);
            origin(&bt::pnt(&p)) || origin(&bt::pnt(&q))
        })
        .collect();
    assert_eq!(three.len(), 3);
    let mk = blend_all(&b, &three, &BlendSection::Curvature, 2.0);
    let r = mk.shape().unwrap();
    assert_valid("corner", r);
    assert_eq!(free_points(r, [20.0, 10.0, 10.0]), 0, "no creases are left");
    assert_eq!(faces(r).len(), 10);
    let want = 2000.0 - G2_AREA * 4.0 * (18.0 + 8.0 + 8.0) - 8.0 * corner_taken();
    assert_close("corner volume", vol_area(r).0, want, 1e-8);
}

#[test]
fn a_block_smooth_all_around() {
    let b = block();
    let mk = blend_all(&b, &edges(&b), &BlendSection::Curvature, 2.0);
    let r = mk.shape().unwrap();
    assert_valid("block", r);
    assert_eq!(free_points(r, [20.0, 10.0, 10.0]), 0);
    assert_eq!(faces(r).len(), 6 + 12 + 8);
    let want = 2000.0 - G2_AREA * 4.0 * 4.0 * (16.0 + 6.0 + 6.0) - 8.0 * 8.0 * corner_taken();
    assert_close("block volume", vol_area(r).0, want, 1e-8);
}

#[test]
fn the_circular_section_gives_the_octant_of_the_ball() {
    let b = block();
    let mk = blend_all(&b, &edges(&b), &BlendSection::Elliptic, 2.0);
    let r = mk.shape().unwrap();
    assert_valid("ball corners", r);
    let want = 16.0 * 6.0 * 6.0
        + 2.0 * 2.0 * (16.0 * 6.0 * 2.0 + 6.0 * 6.0)
        + PI * 4.0 * (16.0 + 6.0 + 6.0)
        + 4.0 / 3.0 * PI * 8.0;
    assert_close("ball corners", vol_area(r).0, want, 1e-8);
}

#[test]
fn smooth_blends_meet_in_the_bottom_of_a_pocket() {
    let b = block();
    let tool = MakeBox::from_corners(&Pnt::new(4.0, 2.0, 4.0), &Pnt::new(16.0, 8.0, 12.0)).solid().unwrap().as_shape().clone();
    let s = Cut::new(b, tool).shape().clone();
    let low = |p: &Pnt| p.x() > 3.0 && p.x() < 17.0 && p.y() > 1.0 && p.y() < 9.0;
    let es: Vec<Edge> = edges_where(&s, low).into_iter().filter(|e| edge_mid(e).z() < 9.9).collect();
    assert_eq!(es.len(), 8);
    let mk = blend_all(&s, &es, &BlendSection::Curvature, 1.5);
    let r = mk.shape().unwrap();
    assert_valid("pocket", r);
    assert_eq!(faces(r).len(), faces(&s).len() + 8 + 4);
    let a = 1.5f64;
    let want = vol_area(&s).0
        + G2_AREA * a * a * (2.0 * 9.0 + 2.0 * 3.0 + 4.0 * 4.5)
        + 4.0 * a.powi(3) * corner_taken();
    assert_close("pocket volume", vol_area(r).0, want, 1e-8);
}

#[test]
fn a_block_of_any_size_smooth_all_around() {
    let taken = corner_taken();
    for (x, y, z) in [(20.0, 10.0, 10.0), (20.0, 12.0, 9.0), (7.3, 31.0, 4.9)] {
        for d in [0.05, 0.5, 1.0, 1.9, 2.0, 2.1, 2.4] {
            let b = MakeBox::new(x, y, z).solid().unwrap().as_shape().clone();
            let mk = blend_all(&b, &edges(&b), &BlendSection::Curvature, d);
            let r = mk.shape().unwrap();
            let name = format!("{x} x {y} x {z}, {d}");
            assert_valid(&name, r);
            assert_eq!(faces(r).len(), 26, "{name}");
            let want = x * y * z - 4.0 * G2_AREA * d * d * (x + y + z - 6.0 * d) - 8.0 * d.powi(3) * taken;
            assert_close(&name, vol_area(r).0, want, 1e-8);
        }
    }
}

#[test]
fn a_smooth_blend_ends_on_slanted_faces() {
    // The upright edges of a wedge with a sloping end: x runs from 0 to 20 − z.
    let pts = [(0.0, 0.0), (20.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
    let s = prism_xy(&pts, 8.0);
    // Along y = 0, z = 0 the blend ends on the slope at 45°, whose foot moves in with y.
    let e = edge_at(&s, Pnt::new(10.0, 0.0, 0.0));
    let mk = blend_all(&s, &[e], &BlendSection::Curvature, 2.0);
    let r = mk.shape().unwrap();
    assert_valid("slope", r);
    assert_eq!(faces(r).len(), 7);
    // The section's centroid lies 2·10/63 from each face.
    let want = vol_area(&s).0 - G2_AREA * 4.0 * (20.0 - 2.0 * G2_CENTROID);
    assert_close("slope volume", vol_area(r).0, want, 1e-8);
}

#[test]
fn three_slanted_edges_meet_in_one_patch() {
    // The corner of a cube cut off: a regular pyramid whose tip has three square corners, and whose
    // foot has edges at 60°. All three edges at the tip.
    let s = prism_xy(&[(0.0, 0.0), (9.0, 0.0), (0.0, 9.0)], 9.0);
    let up = edges(&s).into_iter().filter(|e| edge_mid(e).distance(&Pnt::new(0.0, 0.0, 4.5)) < 1e-6);
    let foot = [edge_at(&s, Pnt::new(4.5, 0.0, 0.0)), edge_at(&s, Pnt::new(0.0, 4.5, 0.0))];
    let es: Vec<Edge> = up.chain(foot).collect();
    assert_eq!(es.len(), 3);
    let mk = blend_all(&s, &es, &BlendSection::Curvature, 1.5);
    let r = mk.shape().unwrap();
    assert_valid("wedge corner", r);
    assert_eq!(faces(r).len(), 5 + 3 + 1);
    let (d, c) = (1.5f64, 1.5 * G2_CENTROID);
    let want = vol_area(&s).0 - G2_AREA * d * d * (7.5 + 2.0 * (7.5 - c)) - d.powi(3) * corner_taken();
    assert_close("wedge corner volume", vol_area(r).0, want, 1e-8);
}

#[test]
fn curvature_goes_on_over_the_sides_of_the_patch() {
    use occt_geom::GeomSurface;
    let b = block();
    let mk = blend_all(&b, &edges(&b), &BlendSection::Curvature, 2.0);
    let mut patches = 0;
    for f in faces(mk.shape().unwrap()) {
        let s = bt::surface(&f).0.unwrap();
        if !matches!(&*s, Surface::Bezier(_)) {
            continue;
        }
        patches += 1;
        for i in 1..=20 {
            let t = i as f64 / 20.0;
            // Across each side: the blend beside it is straight that way, so the patch must neither
            // turn off that direction nor bend.
            for (u, v) in [(t, 1.0), (0.0, t), (1.0, t)] {
                let d = s.d2(u, v).unwrap();
                let (across, bend) = if v == 1.0 && u > 0.0 && u < 1.0 { (d.d1v, d.d2v) } else { (d.d1u, d.d2u) };
                let big = [across.x(), across.y(), across.z()].map(f64::abs);
                let m = across.magnitude();
                assert!(big.iter().any(|x| (x - m).abs() < 1e-12), "leaves along the blend");
                assert!(bend.crossed(&across).magnitude() < 1e-10, "bends at the seam");
            }
        }
    }
    assert_eq!(patches, 8);
}

#[test]
fn a_hole_in_the_way_is_not_covered() {
    // A narrow hole through the block, inside the space of the blend: nothing wrong may come out.
    let b = block();
    let tool = MakeBox::from_corners(&Pnt::new(5.0, 0.5, -1.0), &Pnt::new(6.0, 1.0, 11.0)).solid().unwrap().as_shape().clone();
    let s = Cut::new(b, tool).shape().clone();
    let e = edge_at(&s, Pnt::new(10.0, 0.0, 0.0));
    let mut mk = MakeFillet::new(s.clone());
    mk.add_section(BlendSection::Curvature, 2.0, 2.0, &e, None).unwrap();
    mk.build();
    if mk.is_done() {
        let r = mk.shape().unwrap();
        assert_valid("hole", r);
        let v = vol_area(r).0;
        let whole = 2000.0 - G2_AREA * 4.0 * 20.0;
        assert!(v < whole - 4.5 && v > whole - 5.0, "{v}");
    }
}

/// Each patch meets its blends without a turn and without a jump in curvature: along the direction of
/// the blend beside a side, the patch does not bend there, whatever it is measured against.
fn assert_goes_on(label: &str, r: &Shape, dirs: &[Vec3], want: usize) {
    use occt_geom::GeomSurface;
    let mut patches = 0;
    for f in faces(r) {
        let s = bt::surface(&f).0.unwrap();
        if !matches!(&*s, Surface::Bezier(_)) {
            continue;
        }
        patches += 1;
        let mut worst = [[0.0f64; 2]; 3];
        for (side, w) in worst.iter_mut().enumerate() {
            // The blend that suits the whole side.
            let mut best = [f64::INFINITY; 2];
            for e in dirs {
                let mut off = [0.0f64; 2];
                for i in 1..=20 {
                    let t = i as f64 / 20.0;
                    let (u, v) = [(t, 1.0), (0.0, t), (1.0, t)][side];
                    let d = s.d2(u, v).unwrap();
                    let n = d.d1u.crossed(&d.d1v).normalized().unwrap();
                    let (g11, g12, g22) = (d.d1u.dot(&d.d1u), d.d1u.dot(&d.d1v), d.d1v.dot(&d.d1v));
                    let (l, m, k) = (d.d2u.dot(&n), d.d2uv.dot(&n), d.d2v.dot(&n));
                    let (a, b) = (e.dot(&d.d1u), e.dot(&d.d1v));
                    let det = g11 * g22 - g12 * g12;
                    let (x, y) = ((a * g22 - b * g12) / det, (b * g11 - a * g12) / det);
                    let bend = ((x * l + y * m) / g11.sqrt()).hypot((x * m + y * k) / g22.sqrt());
                    off = [off[0].max(n.dot(e).abs()), off[1].max(bend)];
                }
                if off[0] < best[0] {
                    best = off;
                }
            }
            *w = best;
        }
        assert!(worst.iter().all(|w| w[0] < 1e-9 && w[1] < 1e-8), "{label}: {worst:?}");
    }
    assert_eq!(patches, want, "{label}");
}

fn directions(s: &Shape) -> Vec<Vec3> {
    edges(s)
        .iter()
        .map(|e| {
            let (p, q) = top_exp::vertices(e, false);
            Vec3::from_points(&bt::pnt(&p), &bt::pnt(&q)).normalized().unwrap()
        })
        .collect()
}

fn ngon(n: usize, r: f64) -> Vec<(f64, f64)> {
    (0..n).map(|i| (2.0 * PI / n as f64 * i as f64).sin_cos()).map(|(s, c)| (r * c, r * s)).collect()
}

#[test]
fn blends_meet_in_one_patch_at_any_angles() {
    let shapes = [
        ("six sides", prism_xy(&ngon(6, 10.0), 8.0)),
        ("three sides", prism_xy(&ngon(3, 10.0), 8.0)),
        ("twelve sides", prism_xy(&ngon(12, 20.0), 8.0)),
        ("uneven", prism_xy(&[(0.0, 0.0), (20.0, 0.0), (15.0, 12.0), (3.0, 9.0)], 8.0)),
    ];
    for (label, s) in &shapes {
        let (n, corners) = (edges(s).len(), edges(s).len() / 3 * 2);
        for d in [0.2, 1.0, 1.8] {
            let mk = blend_all(s, &edges(s), &BlendSection::Curvature, d);
            let r = mk.shape().unwrap();
            assert_valid(label, r);
            assert_eq!(faces(r).len(), faces(s).len() + n + corners, "{label} {d}");
            assert_goes_on(label, r, &directions(s), corners);
            // All but what the corners take is known, and they take little.
            let (v, whole) = (vol_area(r).0, vol_area(s).0);
            assert!(v < whole && v > whole - 0.5 * d * d * directions(s).len() as f64 * 25.0, "{label} {d}: {v} of {whole}");
        }
    }
}

#[test]
fn blends_of_unlike_sizes_meet_in_one_patch() {
    let b = block();
    let near = |e: &Edge| {
        let (p, q) = top_exp::vertices(e, false);
        [p, q].iter().any(|v| bt::pnt(v).distance(&Pnt::new(0.0, 0.0, 0.0)) < 1e-6)
    };
    let at: Vec<Edge> = edges(&b).into_iter().filter(near).collect();
    let mut mk = MakeFillet::new(b.clone());
    for (e, d) in at.iter().zip([1.0, 1.5, 2.5]) {
        mk.add_section(BlendSection::Curvature, d, d, e, None).unwrap();
    }
    mk.build();
    let r = mk.shape().unwrap();
    assert_valid("sizes", r);
    assert_eq!(faces(r).len(), 6 + 3 + 1);
    assert_goes_on("sizes", r, &directions(&b), 1);
}

#[test]
fn a_corner_with_unlike_angles_and_what_came_of_it() {
    // A six-sided prism: 120° between the walls, 90° at the top.
    let pts: Vec<(f64, f64)> = (0..6).map(|i| (PI / 3.0 * i as f64).sin_cos()).map(|(s, c)| (10.0 * c, 10.0 * s)).collect();
    let s = prism_xy(&pts, 8.0);
    let at: Vec<Edge> = edges(&s)
        .into_iter()
        .filter(|e| {
            let (p, q) = top_exp::vertices(e, false);
            [p, q].iter().any(|v| bt::pnt(v).distance(&Pnt::new(10.0, 0.0, 8.0)) < 1e-6)
        })
        .collect();
    assert_eq!(at.len(), 3);
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(&s, ShapeEnum::Vertex, &mut map);
    // Circular sections have curvature where they touch the faces: there the creases stay.
    for (sec, want) in [(BlendSection::Curvature, 1), (BlendSection::Elliptic, 0)] {
        let mk = blend_all(&s, &at, &sec, 1.0);
        assert_valid("prism", mk.shape().unwrap());
        let n: usize = (1..=map.extent()).map(|i| mk.generated(map.find_key(i)).len()).sum();
        assert_eq!(n, want);
    }
    let b = block();
    let mk = blend_all(&b, &edges(&b), &BlendSection::Curvature, 1.0);
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(&b, ShapeEnum::Vertex, &mut map);
    assert!((1..=8).all(|i| mk.generated(map.find_key(i)).len() == 1));
    assert!(edges(&b).iter().all(|e| mk.generated(e.as_shape()).len() == 1));
    assert!(faces(&b).iter().all(|f| mk.modified(f.as_shape()).len() == 1));
}

/// A block with its upright edges smooth, `d` far.
fn smooth_block(size: (f64, f64, f64), d: f64) -> Shape {
    let b = MakeBox::new(size.0, size.1, size.2).solid().unwrap().as_shape().clone();
    let up: Vec<Edge> = edges(&b).into_iter().filter(|e| (edge_mid(e).z() - 0.5 * size.2).abs() < 1e-6).collect();
    blend_all(&b, &up, &BlendSection::Curvature, d).shape().unwrap().clone()
}

/// The length of the outline of such a block in its plane, and how far its direction turns: 2π.
fn outline_length(size: (f64, f64, f64), d: f64) -> f64 {
    let at = |t: f64| {
        let s = 1.0 - t;
        let a = s.powi(4) + 2.0 * t * s.powi(3);
        let b = t.powi(4) + 2.0 * s * t.powi(3);
        (a * d, b * d)
    };
    let n = 20000;
    let corner: f64 = (0..n)
        .map(|i| {
            let (p, q) = (at(i as f64 / n as f64), at((i + 1) as f64 / n as f64));
            (p.0 - q.0).hypot(p.1 - q.1)
        })
        .sum();
    2.0 * (size.0 + size.1) - 8.0 * d + 4.0 * corner
}

#[test]
fn a_smooth_blend_around_smooth_walls() {
    let size = (40.0, 26.0, 14.0);
    let s = smooth_block(size, 8.0);
    let len = outline_length(size, 8.0);
    for (sec, area, centroid) in [
        (BlendSection::Curvature, G2_AREA, G2_CENTROID),
        // The circular round: 1 − π/4, with its centroid by Pappus.
        (BlendSection::Elliptic, 1.0 - PI / 4.0, (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0)),
    ] {
        for z in [14.0, 0.0] {
            let d = 2.0;
            let top = edges_where(&s, |p| (p.z() - z).abs() < 1e-6);
            assert_eq!(top.len(), 8);
            let mk = blend_all(&s, &top, &sec, d);
            let r = mk.shape().unwrap();
            assert_valid("rim", r);
            assert_eq!(faces(r).len(), faces(&s).len() + 8);
            // Pappus along the outline: each step of it takes the section, shorter by how far it turns.
            let want = vol_area(&s).0 - area * d * d * (len - 2.0 * PI * centroid * d);
            assert_close("rim volume", vol_area(r).0, want, 1e-7);
        }
        let both = edges_where(&s, |p| p.z().abs() < 1e-6 || (p.z() - 14.0).abs() < 1e-6);
        let both: Vec<Edge> = both.into_iter().filter(|e| (edge_mid(e).z() - 7.0).abs() > 1.0).collect();
        assert_eq!(both.len(), 16);
        let mk = blend_all(&s, &both, &sec, 1.0);
        let r = mk.shape().unwrap();
        assert_valid("both rims", r);
        let want = vol_area(&s).0 - 2.0 * area * (len - 2.0 * PI * centroid);
        assert_close("both rims volume", vol_area(r).0, want, 1e-7);
        assert!(both.iter().all(|e| mk.generated(e.as_shape()).len() == 1));
    }
}

#[test]
fn a_smooth_blend_around_the_floor_of_a_smooth_pocket() {
    let size = (40.0, 26.0, 14.0);
    let big = MakeBox::from_corners(&Pnt::new(-5.0, -5.0, -5.0), &Pnt::new(45.0, 31.0, 14.0)).solid().unwrap().as_shape().clone();
    let s = Cut::new(big, smooth_block(size, 8.0)).shape().clone();
    let floor = edges_where(&s, |p| p.z().abs() < 1e-6 && p.x() > -1.0 && p.x() < 41.0 && p.y() > -1.0 && p.y() < 27.0);
    assert_eq!(floor.len(), 8);
    let mk = blend_all(&s, &floor, &BlendSection::Curvature, 2.0);
    let r = mk.shape().unwrap();
    assert_valid("floor", r);
    let want = vol_area(&s).0 + G2_AREA * 4.0 * (outline_length(size, 8.0) - 4.0 * PI * G2_CENTROID);
    assert_close("floor volume", vol_area(r).0, want, 1e-7);
}

#[test]
fn a_blend_around_smooth_walls_is_right_or_refused() {
    // The outline bends most in the middle of its corners; a setback beyond that has no blend there.
    let size = (30.0, 20.0, 12.0);
    for corner in [2.0, 5.0, 9.9] {
        let s = smooth_block(size, corner);
        let len = outline_length(size, corner);
        let top = edges_where(&s, |p| (p.z() - 12.0).abs() < 1e-6);
        let mut made = 0;
        for k in 1..=12 {
            let d = 0.09 * k as f64 * corner;
            let mut mk = MakeFillet::new(s.clone());
            for e in &top {
                mk.add_section(BlendSection::Curvature, d, d, e, None).unwrap();
            }
            mk.build();
            if !mk.is_done() {
                continue;
            }
            made += 1;
            let r = mk.shape().unwrap();
            assert_valid("rim", r);
            let want = vol_area(&s).0 - G2_AREA * d * d * (len - 2.0 * PI * G2_CENTROID * d);
            assert_close(&format!("corner {corner}, {d}"), vol_area(r).0, want, 1e-7);
        }
        assert!((3..12).contains(&made), "corner {corner}: {made}");
    }
}

#[test]
fn a_blend_around_smooth_walls_with_a_hole_beside_it() {
    let size = (40.0, 26.0, 14.0);
    let s = smooth_block(size, 8.0);
    // Straight down, 1 from the front wall, and one in the middle.
    let near = MakeBox::from_corners(&Pnt::new(18.0, 1.0, -1.0), &Pnt::new(20.0, 3.0, 15.0)).solid().unwrap().as_shape().clone();
    let far = MakeBox::from_corners(&Pnt::new(18.0, 11.0, -1.0), &Pnt::new(20.0, 13.0, 15.0)).solid().unwrap().as_shape().clone();
    for (tool, fits) in [(near, false), (far, true)] {
        let h = Cut::new(s.clone(), tool).shape().clone();
        let top: Vec<Edge> = edges_where(&h, |p| (p.z() - 14.0).abs() < 1e-6)
            .into_iter()
            .filter(|e| !(17.0..21.0).contains(&edge_mid(e).x()) || !(0.5..14.0).contains(&edge_mid(e).y()))
            .collect();
        assert_eq!(top.len(), 8);
        let mut mk = MakeFillet::new(h.clone());
        for e in &top {
            mk.add_section(BlendSection::Curvature, 2.0, 2.0, e, None).unwrap();
        }
        mk.build();
        assert_eq!(mk.is_done(), fits);
    }
}

#[test]
fn a_blend_around_an_ellipse() {
    use occt_geom::Ellipse;
    let (a, b, h) = (15.0, 8.0, 10.0);
    let ax2 = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let e = MakeEdge::curve(&Arc::new(occt_geom::Curve::Ellipse(Ellipse::new(ax2, a, b).unwrap()))).unwrap().edge().unwrap().clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e).unwrap();
    let w = mw.wire().unwrap().clone();
    let ax3 = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let f = MakeFace::surface_wire(&Arc::new(Surface::Plane(Plane::new(ax3))), &w, true).unwrap().face_result().unwrap().clone();
    let s = MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, h), false, true).unwrap().shape;
    let n = 200000;
    let len: f64 = (0..n)
        .map(|i| {
            let t = 2.0 * PI * (i as f64 + 0.5) / n as f64;
            (a * t.sin()).hypot(b * t.cos()) * 2.0 * PI / n as f64
        })
        .sum();
    for z in [h, 0.0] {
        let rim = edge_where(&s, |p| (p.z() - z).abs() < 1e-7);
        let mk = blend_all(&s, &[rim], &BlendSection::Curvature, 2.0);
        let r = mk.shape().unwrap();
        assert_valid("ellipse", r);
        assert_eq!(faces(r).len(), 4);
        assert_close("ellipse volume", vol_area(r).0, PI * a * b * h - G2_AREA * 4.0 * (len - 4.0 * PI * G2_CENTROID), 1e-7);
    }
}

#[test]
fn a_smooth_blend_around_the_foot_of_a_boss() {
    // The foot's edges come out of a Boolean, close to the outline of the walls but not on it.
    let (size, plate) = ((40.0, 26.0, 14.0), (60.0, 50.0, 5.0));
    let up = |s: &Shape, v: (f64, f64, f64)| {
        let mut t = Trsf::new();
        t.set_translation(&Vec3::new(v.0, v.1, v.2));
        s.moved(&Location::new(&t))
    };
    for corner in [3.0, 8.0] {
        let boss = up(&smooth_block(size, corner), (10.0, 12.0, 4.0));
        let base = MakeBox::new(plate.0, plate.1, plate.2).solid().unwrap().as_shape().clone();
        let s = Fuse::new(base, boss).shape().clone();
        let foot: Vec<Edge> = edges_where(&s, |p| (p.z() - 5.0).abs() < 1e-6 && p.x() > 9.0 && p.x() < 51.0 && p.y() > 11.0 && p.y() < 39.0);
        assert_eq!(foot.len(), 8);
        let len = outline_length(size, corner);
        for d in [0.1, 1.0, 4.0] {
            let mk = blend_all(&s, &foot, &BlendSection::Curvature, d);
            let r = mk.shape().unwrap();
            assert_valid("foot", r);
            assert_eq!(faces(r).len(), faces(&s).len() + 8);
            let want = vol_area(&s).0 + G2_AREA * d * d * (len + 2.0 * PI * G2_CENTROID * d);
            assert_close("foot volume", vol_area(r).0, want, 1e-7);
        }
    }
}
