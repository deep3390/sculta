//! Lists in Sculta-Pipe: indexing, `+` concatenation, `len()`, `for x in <list>`,
//! multi-clause comprehensions, and `flat()` over nested lists of meshes.
use sculta_core::Scene;
use sculta_lang::{eval_script, Dialect};

fn size(src: &str, part: &str) -> [f64; 3] {
    let mut s = Scene::new();
    s.strict_manifold = true;
    let obs = eval_script(&mut s, Dialect::Pipe, src).unwrap_or_else(|e| panic!("failed:\n{src}\nerr: {e}"));
    assert!(obs.ok, "{}", obs.text);
    let sz = s.get_part(part).expect("part exists").aabb().size();
    [sz.x, sz.y, sz.z]
}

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
fn indexing_positive_negative_nested_and_on_calls() {
    assert_eq!(size("a = [1, 2, 3]\np = box(a[0], a[-1], a[1])", "p"), [1.0, 3.0, 2.0]);
    assert_eq!(size("m = [(1, 2), (3, 4)]\np = box(m[1][0], m[-2][1], 1)", "p"), [3.0, 2.0, 1.0]);
    assert_eq!(size("p = box([5, 6][1], 1, 1)", "p"), [6.0, 1.0, 1.0]);
    // a list-comprehension result can be indexed directly
    assert_eq!(size("p = box([i * 2 for i in range(4)][3], 1, 1)", "p"), [6.0, 1.0, 1.0]);
}

#[test]
fn indexing_errors_are_loud() {
    assert!(err("a = [1, 2]\nb = a[2]").contains("out of range for a list of length 2"));
    assert!(err("a = [1, 2]\nb = a[-3]").contains("out of range"));
    assert!(err("a = [1, 2]\nb = a[0.5]").contains("whole number"));
    assert!(err("a = 3\nb = a[0]").contains("only lists can be indexed"));
}

#[test]
fn concat_and_len() {
    assert_eq!(size("a = [1, 2] + [3] + []\np = box(len(a), a[2], len(\"abcd\"))", "p"), [3.0, 3.0, 4.0]);
    assert!(err("a = [1] + 3").contains("cannot mix a list and a number"));
    assert!(err("a = [1] - [1]").contains("not defined for lists"));
    assert!(err("a = len(3)").contains("expected a list or string"));
}

#[test]
fn for_over_list_and_multi_clause() {
    // iterate a list literal and a list variable
    assert!((vol("p = [box(w, 1, 1) | move(w * 10, 0, 0) for w in [1, 2, 3]] | flat()", "p") - 6.0).abs() < 1e-9);
    assert!((vol("ws = [2, 4]\np = [box(w, 1, 1) | move(w * 10, 0, 0) for w in ws] | flat()", "p") - 6.0).abs() < 1e-9);
    // triangular: the inner clause depends on the outer variable -> 0 + 1 + 2 = 3 cubes
    assert!(
        (vol("p = [box(1, 1, 1) | move(i * 10, j * 10, 0) for i in range(3) for j in range(i)] | flat()", "p") - 3.0).abs()
            < 1e-9
    );
    // range x list
    assert!(
        (vol("p = [box(1, 1, h) | move(i * 10, h * 10, 0) for i in range(2) for h in [1, 2]] | flat()", "p") - 6.0).abs()
            < 1e-9
    );
}

#[test]
fn empty_outer_loop_and_variable_restore() {
    // empty outer iterable: inner clause never evaluated, parsing resumes after ']'
    assert_eq!(size("a = [box(1, 1, 1) for i in range(0) for j in range(4)]\np = box(2, 1, 1)", "p"), [2.0, 1.0, 1.0]);
    // loop variables are restored after the comprehension (success path)
    assert_eq!(size("i = 7\na = [i + j for i in range(2) for j in [1, 2]]\np = box(i, len(a), 1)", "p"), [7.0, 4.0, 1.0]);
    // an error inside a clause is reported (variables are restored on that path by the same code)
    assert!(err("a = [x[0] for j in range(2) for x in [1, 2]]").contains("only lists can be indexed"));
}

#[test]
fn nested_lists_flatten() {
    let src = "p = [[box(i + j + 1, 1, 1) | move(i * 10, j * 10, 0) for j in range(2)] for i in range(2)] | flat()";
    assert!((vol(src, "p") - 8.0).abs() < 1e-9);
    // nested lists also work as a cutter list
    let cut = "c = [[cyl(1, 30) | move(x, y, 0) for x in [-5, 5]] for y in [-5, 5]]\np = box(20, 20, 4) | cut(c)";
    let v = vol(cut, "p");
    assert!(v < 20.0 * 20.0 * 4.0 - 40.0, "4 holes cut, vol={v}");
}

#[test]
fn comprehension_errors_and_limits() {
    assert!(err("a = [i for i in 5]").contains("needs range(...) or a list"));
    assert!(err("a = [i for i in]").contains("after 'in'"));
    assert!(err("a = [i for in range(2)]").contains("loop variable"));
    assert!(err("a = [i for i range(2)]").contains("expected 'in'"));
    assert!(err("a = [i + j for i in range(400) for j in range(400)]").contains("exceed limit"));
    assert!(err("a = [i for i in range(600)]").contains("exceeds limit"));
}

#[test]
fn tuple_unpacking_in_for() {
    // `for (x, y) in pts` and `for x, y in pts` bind each item's fields
    let src = "pts = [(10, 1), (20, 2), (30, 3)]\nw = [x * y for (x, y) in pts]\np = box(w[0] + w[1] + w[2], 1, 1)";
    assert_eq!(size(src, "p")[0], 140.0);
    let src = "pts = [(10, 1), (20, 2)]\nw = [x + y for x, y in pts if y > 1]\np = box(w[0], len(w), 1)";
    assert_eq!(size(src, "p"), [22.0, 1.0, 1.0]);
    // unpacking a list of meshes' placements, as in a real part (ears on both sides, mirrored by angle)
    let src = "e = [box(2, 1, 1) | rot(0, 0, a) | move(0, s * 5, 0) for (s, a) in [(1, 0), (-1, 180)]]\np = union(e)";
    assert_eq!(size(src, "p"), [2.0, 11.0, 1.0]);
    // loop variables are restored afterwards, including on error
    let src = "x = 7\ny = 8\nw = [x for (x, y) in [(1, 2)]]\np = box(x, y, w[0])";
    assert_eq!(size(src, "p"), [7.0, 8.0, 1.0]);
    // mistakes are one-line errors
    assert!(err("w = [x for (x, y) in [(1, 2, 3)]]").contains("cannot unpack 3 values into 2 names"));
    assert!(err("w = [x for (x, y) in [1, 2]]").contains("needs a list of tuples/lists"));
    assert!(err("w = [x for (x, x) in [(1, 2)]]").contains("listed twice"));
    assert!(err("w = [x for (x, y in [(1, 2)]]").contains("expected ')'"));
    assert!(err("w = [x for x, in [(1, 2)]]").contains("expected loop variable name"));
}
