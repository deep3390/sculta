//! Comparisons, `and` / `or` / `not` (short-circuit), `a if c else b` (lazy) and comprehension `if` filters.
use sculta_core::Scene;
use sculta_lang::{eval_script, Dialect};

/// Value of `x` via the box size `p = box(x, 1, 1)`.
fn x(expr_and_setup: &str) -> f64 {
    let src = format!("{expr_and_setup}\np = box(__X__, 1, 1)").replace("__X__", "x_");
    let mut s = Scene::new();
    eval_script(&mut s, Dialect::Pipe, &src).unwrap_or_else(|e| panic!("failed:\n{src}\nerr: {e}"));
    s.get_part("p").expect("part exists").aabb().size().x
}

fn err(src: &str) -> String {
    let mut s = Scene::new();
    eval_script(&mut s, Dialect::Pipe, src).expect_err("expected an error")
}

#[test]
fn comparisons_and_chaining() {
    assert_eq!(x("x_ = 2 if 1 < 2 else 9"), 2.0);
    assert_eq!(x("x_ = 2 if 1 < 2 < 3 else 9"), 2.0);
    assert_eq!(x("x_ = 2 if 1 < 3 < 2 else 9"), 9.0);
    assert_eq!(x("x_ = 1 if 2 >= 2 and 2 <= 2 and 2 == 2 and 2 != 3 else 9"), 1.0);
    assert_eq!(x("x_ = 1 if \"ab\" == \"ab\" and [1, (2, 3)] == [1, (2, 3)] and [1] != [1, 2] else 9"), 1.0);
    assert_eq!(x("x_ = 1 if not 3 < 2 else 9"), 1.0);
    assert!(err("a = 1 == \"a\"").contains("different types"));
    assert!(err("a = box(1, 1, 1) == 1").contains("meshes cannot be compared"));
    assert!(err("a = [1] < [2]").contains("need two numbers"));
}

#[test]
fn conditional_is_lazy_and_nests() {
    // the untaken branch is never evaluated (it would fail)
    assert_eq!(x("a = [1, 2]\nx_ = a[5] if len(a) > 5 else 3"), 3.0);
    assert_eq!(x("a = [1, 2]\nx_ = 4 if len(a) == 2 else a[7]"), 4.0);
    // right-nested chains
    assert_eq!(x("x_ = 1 if 3 < 2 else 4 if 2 == 2 else 7"), 4.0);
    assert_eq!(x("x_ = 1 if 3 < 2 else 4 if 2 == 5 else 7"), 7.0);
    // inside calls, macros and pipes
    assert_eq!(x("def f(v) = v * 2 if v > 0 else 1\nx_ = f(3) + f(-2)"), 7.0);
    let mut s = Scene::new();
    eval_script(&mut s, Dialect::Pipe, "big = 1\np = box(2, 2, 2) | move(5, 0, 0) if big else sphere(1)").unwrap();
    assert!((s.get_part("p").expect("part exists").aabb().size().x - 2.0).abs() < 1e-9);
    assert!(err("a = 1 if 2").contains("expected 'else'"));
    assert!(err("a = 1 if 1 else").contains("missing expression after 'else'"));
}

#[test]
fn and_or_short_circuit() {
    assert_eq!(x("a = [1]\nx_ = 1 if len(a) > 3 and a[3] > 0 else 5"), 5.0);
    assert_eq!(x("a = [1]\nx_ = 6 if len(a) == 1 or a[9] > 0 else 0"), 6.0);
    assert_eq!(x("x_ = 1 if 0 or 0 or 1 and 1 else 2"), 1.0);
    assert!(err("a = [1]\nb = 1 if len(a) == 1 and a[9] else 0").contains("out of range"));
}

#[test]
fn comprehension_filters() {
    assert_eq!(x("x_ = len([i for i in range(10) if i % 3 == 0])"), 4.0);
    assert_eq!(x("x_ = len([(i, j) for i in range(4) if i > 0 for j in range(4) if j < i])"), 6.0);
    assert_eq!(x("x_ = len([1 if i > 2 else 0 for i in range(5)])"), 5.0);
    assert_eq!(x("x_ = [i for i in [5, 6, 7] if i != 6][1]"), 7.0);
    assert!(err("a = [i for i in range(3) if]").contains("missing condition"));
}

#[test]
fn keywords_stay_usable_where_they_were() {
    // `if`/`else`/`and`/`or` used to be syntax errors after an expression, so nothing that parsed before changes
    assert_eq!(x("x_ = 3"), 3.0);
    assert!(err("def if(a) = a").contains("built-in"));
    // variables an older script named after a keyword, or names that merely start with one, still read back
    assert_eq!(x("if = 4\nx_ = if"), 4.0);
    assert_eq!(x("and = 5\nx_ = and"), 5.0);
    assert_eq!(x("not = 6\nx_ = not"), 6.0);
    assert_eq!(x("hull = 2\nlen = 7\nx_ = len"), 7.0);
    assert_eq!(x("notch = 2\norder = 3\nelsewhere = 4\nx_ = notch + order + elsewhere"), 9.0);
    // with no such variable, an expression starting with `if` is the clear error
    assert!(err("a = box(if 1 else 2, 1, 1)").contains("missing expression before 'if'"));
}
