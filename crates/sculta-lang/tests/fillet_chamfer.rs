//! `fillet()` / `chamfer()`: named bevels that never silently degrade.
use sculta_core::Scene;
use sculta_lang::{eval_script, Dialect};

fn vol(src: &str, part: &str) -> f64 {
    let mut s = Scene::new();
    s.strict_manifold = true;
    eval_script(&mut s, Dialect::Pipe, src).unwrap_or_else(|e| panic!("failed:\n{src}\nerr: {e}"));
    sculta_core::MeshInvariants::compute(s.get_part(part).expect("part exists")).volume
}

fn err(src: &str) -> String {
    let mut s = Scene::new();
    eval_script(&mut s, Dialect::Pipe, src).expect_err("expected an error")
}

#[test]
fn fillet_and_chamfer_aliases() {
    let r = vol("units(\"mm\")\np = box(40, 20, 30) | fillet(top_rim, 3)", "p");
    let b = vol("units(\"mm\")\np = box(40, 20, 30) | bevel(top_rim, 3, segs=8)", "p");
    assert!((r - b).abs() < 1e-9, "fillet == bevel(segs=8): {r} vs {b}");
    let c = vol("units(\"mm\")\np = box(40, 20, 30) | chamfer(top_rim, 3)", "p");
    let c1 = vol("units(\"mm\")\np = box(40, 20, 30) | bevel(top_rim, 3)", "p");
    assert!((c - c1).abs() < 1e-9);
    assert!(c < r, "a chamfer removes more than a round");
    // functional form
    let f = vol("units(\"mm\")\nb = box(40, 20, 30)\np = fillet(b, top_rim, 3)", "p");
    assert!((f - r).abs() < 1e-9);
    assert!(err("p = box(4, 2, 3) | chamfer(top_rim, 0.3, segs=4)").contains("use fillet"));
    assert!(err("p = box(4, 2, 3) | fillet(top_rim, 0.3, segs=1)").contains("segs >= 2"));
    // a fillet never silently degrades to a chamfer
    assert!(err("p = box(20, 20, 10) | fillet(all, 2)").contains("cannot be rounded"));
    // the new names are built-ins: macros cannot shadow them
    assert!(err("def fillet(a) = a").contains("built-in"));
    assert!(err("def len(a) = a").contains("built-in"));
}
