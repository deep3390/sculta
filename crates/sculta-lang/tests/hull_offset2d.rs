//! `hull(...)` / `| hull()` (3D convex hull) and `offset2d(points, d)` (2D polygon offset).
use sculta_core::{MeshInvariants, Scene};
use sculta_lang::{eval_script, Dialect};

fn inv(src: &str, part: &str) -> MeshInvariants {
    let mut s = Scene::new();
    s.strict_manifold = true;
    let obs = eval_script(&mut s, Dialect::Pipe, src).unwrap_or_else(|e| panic!("failed:\n{src}\nerr: {e}"));
    assert!(obs.ok, "{}", obs.text);
    MeshInvariants::compute(s.get_part(part).expect("part exists"))
}

fn err(src: &str) -> String {
    let mut s = Scene::new();
    eval_script(&mut s, Dialect::Pipe, src).expect_err("expected an error")
}

#[test]
fn hull_of_points_and_meshes() {
    // cube corners plus interior and on-face points -> exactly the unit cube
    let m = inv("p = hull([(0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1),(0.5,0.5,0.5),(0.5,0.5,1),(0,0.5,0.5)])", "p");
    assert!(m.watertight && m.non_manifold_edges == 0 && (m.volume - 1.0).abs() < 1e-12);
    // a 6x6x6 grid: heavily coplanar and collinear input
    let g = inv("p = hull([(i % 6, floor(i / 6) % 6, floor(i / 36)) for i in range(216)])", "p");
    assert!(g.watertight && (g.volume - 125.0).abs() < 1e-9);
    // capsule from two spheres, and the pipe form
    let c = inv("p = hull(sphere(3), sphere(3, at=(10, 0, 0)))", "p");
    let s1 = inv("p = sphere(3)", "p");
    assert!(c.watertight && c.volume > s1.volume && (c.size[0] - 16.0).abs() < 1e-6);
    let bc = inv("p = box(10, 10, 2) | add(cyl(2, 20)) | hull()", "p");
    assert!(bc.watertight && (bc.size[2] - 20.0).abs() < 1e-9 && bc.genus == 0);
}

#[test]
fn hull_errors() {
    assert!(err("p = hull([(0,0,0),(1,0,0),(0,1,0)])").contains("at least 4"));
    assert!(err("p = hull([(0,0,0),(1,0,0),(0,1,0),(1,1,0)])").contains("coplanar"));
    assert!(err("p = hull([(0,0,0),(1,0,0),(2,0,0),(3,0,0)])").contains("collinear"));
    assert!(err("p = hull([1, 2])").contains("expected meshes"));
    // a variable named `hull` still works, and hull's operands are consumed (no lint clash with the result)
    let v = inv("hull = 2\np = box(hull, 1, 1)", "p");
    assert!((v.size[0] - 2.0).abs() < 1e-12);
    for src in ["a = box(1, 1, 1)\nb = a | hull()", "a = box(1, 1, 1)\nd = sphere(1, at=(3, 0, 0))\nc = hull(a, d)"] {
        let mut s = Scene::new();
        eval_script(&mut s, Dialect::Pipe, src).unwrap();
        let lint = s.lint(sculta_core::invariants::LintOptions::default());
        assert!(lint.findings.iter().all(|f| f.code != "PART_INTERSECTION"), "{src}: {:?}", lint.findings);
    }
}

#[test]
fn offset2d_round_miter_inward() {
    let sq = "[(0, 0), (10, 0), (10, 10), (0, 10)]";
    // extrude the offset outline to measure its area (height 1)
    let r = inv(&format!("p = extrude2d(offset2d({sq}, 1, segs=32), 0, 1)"), "p");
    let want = 100.0 + 40.0 + std::f64::consts::PI;
    assert!((r.volume - want).abs() < 2e-3, "{} vs {want}", r.volume);
    let m = inv(&format!("p = extrude2d(offset2d({sq}, 1, join=\"miter\"), 0, 1)"), "p");
    assert!((m.volume - 144.0).abs() < 1e-9);
    let i = inv(&format!("p = extrude2d(offset2d({sq}, -2), 0, 1)"), "p");
    assert!((i.volume - 36.0).abs() < 1e-9);
    // a wall: outer minus inner offset
    let w = inv(&format!("p = extrude2d({sq}, 0, 1, holes=[offset2d({sq}, -1)])"), "p");
    assert!((w.volume - 36.0).abs() < 1e-9);
}

#[test]
fn offset2d_errors_instead_of_bad_outlines() {
    let l = "[(0, 0), (10, 0), (10, 2), (2, 2), (2, 10), (0, 10)]";
    assert!(err(&format!("a = offset2d({l}, -1.5)")).contains("collapses"));
    assert!(err("a = offset2d([(0, 0), (10, 0), (10, 10), (0, 10)], -5)").contains("collapses"));
    assert!(err("a = offset2d([(0, 0), (10, 10), (10, 0), (0, 5)], 1)").contains("self-intersects"));
    assert!(err("a = offset2d([(0, 0), (10, 0), (10, 10)], 1, join=\"bevel\")").contains("join must be"));
}
