//! Offset of a simple 2D polygon by a signed distance (`d > 0` grows, `d < 0` shrinks).
//!
//! Method (raw curve + positive winding, as in Clipper and GEOS):
//! 1. Build the raw offset curve: every edge moved by `d`, joined at corners that open a gap by a round arc
//!    (or a miter tip, clipped at 4 x |d| from the corner), and at the other corners through the corner itself.
//! 2. Split the raw curve at all of its self-intersections.
//! 3. Keep a piece only if it bounds the region the raw curve winds around positively (winding 0 on its right,
//!    so 1 on its left), evaluated exactly at the piece's midpoint; everything else is overlap.
//! 4. Stitch the kept pieces into loops.
//!
//! The result must be exactly one simple loop: if the offset splits the outline into pieces or opens a hole,
//! that is an error naming what happened, never a guessed answer. Output vertices are checked to lie at |d|
//! from the input (within one arc chord's sagitta; >= |d| for miter tips).

use std::collections::{HashMap, HashSet};

/// Upper bound on input points and on raw-curve points.
pub const MAX_OFFSET_POINTS: usize = 20_000;

type P = (f64, f64);

fn signed_area(p: &[P]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % n];
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        * 0.5
}

fn seg_dist(p: P, a: P, b: P) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 { (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
    let (qx, qy) = (a.0 + t * dx, a.1 + t * dy);
    ((p.0 - qx).powi(2) + (p.1 - qy).powi(2)).sqrt()
}

fn orient(a: P, b: P, c: P) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

/// Parameters (t on ab, u on cd) of a proper crossing of two segments, if any.
fn crossing(a: P, b: P, c: P, d: P) -> Option<(f64, f64)> {
    let r = (b.0 - a.0, b.1 - a.1);
    let s = (d.0 - c.0, d.1 - c.1);
    let den = r.0 * s.1 - r.1 * s.0;
    if den.abs() < 1e-300 {
        return None;
    }
    let qp = (c.0 - a.0, c.1 - a.1);
    let t = (qp.0 * s.1 - qp.1 * s.0) / den;
    let u = (qp.0 * r.1 - qp.1 * r.0) / den;
    let e = 1e-12;
    if t > e && t < 1.0 - e && u > e && u < 1.0 - e {
        Some((t, u))
    } else {
        None
    }
}

/// Index of an edge that crosses or touches a non-neighbouring edge of the closed polyline, if any.
fn find_self_intersection(p: &[P], le: f64) -> Option<usize> {
    let n = p.len();
    for i in 0..n {
        let (a, b) = (p[i], p[(i + 1) % n]);
        for j in (i + 2)..n {
            if (j + 1) % n == i {
                continue;
            }
            let (c, d) = (p[j], p[(j + 1) % n]);
            if seg_dist(c, a, b) <= le || seg_dist(d, a, b) <= le || seg_dist(a, c, d) <= le || seg_dist(b, c, d) <= le {
                return Some(i);
            }
            let (o1, o2, o3, o4) = (orient(a, b, c), orient(a, b, d), orient(c, d, a), orient(c, d, b));
            // strict: a point on the other segment's line (o == 0) is a touch, which the distance test above decides
            if o1 * o2 < 0.0 && o3 * o4 < 0.0 {
                return Some(i);
            }
        }
    }
    None
}

/// Winding number of the closed polyline `c` just to the right of a piece at its point `p`: a ray from `p` along the
/// piece's right normal `r`, counting every segment it crosses except `skip` (the segments the piece lies on).
/// Exact at `p` itself, so raw segments lying closer together than any probe offset are still told apart.
fn winding_right_of(p: P, r: P, c: &[P], skip: &[usize]) -> i32 {
    let m = c.len();
    // local frame: u along the ray, v along the segment (right-handed)
    let local = |q: P| -> P {
        let (x, y) = (q.0 - p.0, q.1 - p.1);
        (x * r.0 + y * r.1, -x * r.1 + y * r.0)
    };
    let mut w = 0;
    for i in 0..m {
        if skip.contains(&i) {
            continue;
        }
        let (a, b) = (local(c[i]), local(c[(i + 1) % m]));
        if (a.1 <= 0.0) != (b.1 <= 0.0) {
            let u = a.0 + (b.0 - a.0) * (-a.1) / (b.1 - a.1);
            if u > 0.0 {
                w += if b.1 > a.1 { 1 } else { -1 };
            }
        }
    }
    w
}

/// Offset `poly` (a simple polygon, either winding, no repeated closing point) by `d`.
/// `segs_per_quarter` = arc segments per 90 degrees of a round corner (clamped 1..=64); `miter` uses sharp tips,
/// clipped flat where a tip would reach further than 4 x |d| from its corner (the usual miter limit).
/// The output keeps the input's winding.
pub fn offset_polygon(poly: &[(f64, f64)], d: f64, segs_per_quarter: usize, miter: bool) -> Result<Vec<(f64, f64)>, String> {
    if !d.is_finite() {
        return Err("offset distance must be finite".into());
    }
    let mut pts: Vec<P> = Vec::with_capacity(poly.len());
    for &p in poly {
        if !(p.0.is_finite() && p.1.is_finite()) {
            return Err("polygon has non-finite coordinates".into());
        }
        if pts.last().is_some_and(|q: &P| q.0 == p.0 && q.1 == p.1) {
            continue;
        }
        pts.push(p);
    }
    while pts.len() > 1 && pts[0] == pts[pts.len() - 1] {
        pts.pop();
    }
    if pts.len() < 3 {
        return Err("offset2d needs a polygon of at least 3 distinct points".into());
    }
    if pts.len() > MAX_OFFSET_POINTS {
        return Err(format!("polygon of {} points exceeds limit ({MAX_OFFSET_POINTS})", pts.len()));
    }
    let (mut lo, mut hi) = (pts[0], pts[0]);
    for p in &pts {
        lo = (lo.0.min(p.0), lo.1.min(p.1));
        hi = (hi.0.max(p.0), hi.1.max(p.1));
    }
    let scale = ((hi.0 - lo.0).powi(2) + (hi.1 - lo.1).powi(2)).sqrt().max(d.abs());
    let eps = scale * 1e-9;
    let area = signed_area(&pts);
    if area.abs() <= eps * scale {
        return Err("polygon has zero area".into());
    }
    if find_self_intersection(&pts, eps).is_some() {
        return Err("input polygon self-intersects".into());
    }
    if d == 0.0 {
        return Ok(pts);
    }
    let cw = area < 0.0;
    if cw {
        pts.reverse(); // work counter-clockwise
    }
    let segs = segs_per_quarter.clamp(1, 64);
    let n = pts.len();
    let normal = |a: P, b: P| -> P {
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let l = (dx * dx + dy * dy).sqrt();
        (dy / l, -dx / l) // outward for CCW
    };

    // 1. raw offset curve. Edge i runs pts[i] -> pts[i + 1].
    const MITER_LIMIT: f64 = 4.0;
    let mut raw: Vec<P> = Vec::new();
    for i in 0..n {
        let prev = pts[(i + n - 1) % n];
        let cur = pts[i];
        let next = pts[(i + 1) % n];
        let n1 = normal(prev, cur);
        let n2 = normal(cur, next);
        let turn = orient(prev, cur, next); // > 0: convex corner (CCW)
        let cosang = (n1.0 * n2.0 + n1.1 * n2.1).clamp(-1.0, 1.0);
        let gap = (turn > 0.0 && d > 0.0) || (turn < 0.0 && d < 0.0);
        let start = (cur.0 + n1.0 * d, cur.1 + n1.1 * d); // end of the previous edge's offset
        let end = (cur.0 + n2.0 * d, cur.1 + n2.1 * d); // start of this edge's offset
        if cosang > 1.0 - 1e-12 {
            // straight through
        } else if gap && !miter {
            let a0 = n1.1.atan2(n1.0);
            let mut sweep = n2.1.atan2(n2.0) - a0;
            while sweep > std::f64::consts::PI {
                sweep -= 2.0 * std::f64::consts::PI;
            }
            while sweep < -std::f64::consts::PI {
                sweep += 2.0 * std::f64::consts::PI;
            }
            let k = ((sweep.abs() / std::f64::consts::FRAC_PI_2) * segs as f64).ceil().max(1.0) as usize;
            for s in 0..k {
                let a = a0 + sweep * (s as f64 / k as f64);
                raw.push((cur.0 + a.cos() * d, cur.1 + a.sin() * d));
            }
        } else if gap {
            // the tip lies on the bisector at |d| / cos(half angle) from the corner
            let half_cos = ((1.0 + cosang) * 0.5).sqrt();
            raw.push(start);
            if half_cos * MITER_LIMIT >= 1.0 {
                let s = d / (1.0 + cosang);
                raw.push((cur.0 + (n1.0 + n2.0) * s, cur.1 + (n1.1 + n2.1) * s));
            } else {
                // clip the tip with the line perpendicular to the bisector at MITER_LIMIT x |d| from the corner
                // (as GEOS does): walk along each offset edge until that line
                let (bx, by) = ((n1.0 + n2.0) * d.signum(), (n1.1 + n2.1) * d.signum());
                let bl = (bx * bx + by * by).sqrt();
                let v = (bx / bl, by / bl); // from the corner towards the tip
                let reach = MITER_LIMIT * d.abs();
                let walk = |from: P, dir: P| -> P {
                    let have = (from.0 - cur.0) * v.0 + (from.1 - cur.1) * v.1;
                    let t = (reach - have) / (dir.0 * v.0 + dir.1 * v.1);
                    (from.0 + dir.0 * t, from.1 + dir.1 * t)
                };
                raw.push(walk(start, (-n1.1, n1.0))); // along the previous edge's direction
                raw.push(walk(end, (-n2.1, n2.0))); // back along this edge's direction
            }
        } else {
            raw.push(start);
            raw.push(cur);
        }
        raw.push(end);
        if raw.len() > MAX_OFFSET_POINTS {
            return Err(format!("offset outline exceeds {MAX_OFFSET_POINTS} points; lower segs"));
        }
    }
    let m = raw.len();

    // 2. node the raw curve: split segments where they cross, and where a vertex of one lies on another
    //    (T-junctions and collinear overlaps are routine for outlines on a grid offset by round numbers)
    let mut verts: Vec<P> = raw.clone();
    let mut cuts: Vec<Vec<(f64, usize)>> = vec![Vec::new(); m];
    let param_on = |q: P, a: P, b: P| -> Option<f64> {
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let l2 = dx * dx + dy * dy;
        let near = |u: P, v: P| (u.0 - v.0).abs() <= eps && (u.1 - v.1).abs() <= eps;
        if l2 == 0.0 || near(q, a) || near(q, b) || seg_dist(q, a, b) > eps {
            return None;
        }
        Some((((q.0 - a.0) * dx + (q.1 - a.1) * dy) / l2).clamp(0.0, 1.0))
    };
    for i in 0..m {
        let (a, b) = (raw[i], raw[(i + 1) % m]);
        let (bx0, bx1) = (a.0.min(b.0) - eps, a.0.max(b.0) + eps);
        let (by0, by1) = (a.1.min(b.1) - eps, a.1.max(b.1) + eps);
        for j in (i + 1)..m {
            let (c, e) = (raw[j], raw[(j + 1) % m]);
            if c.0.max(e.0) < bx0 || c.0.min(e.0) > bx1 || c.1.max(e.1) < by0 || c.1.min(e.1) > by1 {
                continue;
            }
            for (q, id) in [(c, j), (e, (j + 1) % m)] {
                if let Some(t) = param_on(q, a, b) {
                    cuts[i].push((t, id));
                }
            }
            for (q, id) in [(a, i), (b, (i + 1) % m)] {
                if let Some(t) = param_on(q, c, e) {
                    cuts[j].push((t, id));
                }
            }
            if let Some((t, u)) = crossing(a, b, c, e) {
                let id = verts.len();
                verts.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
                cuts[i].push((t, id));
                cuts[j].push((u, id));
            }
        }
    }

    // coincident vertices (a crossing next to a T-junction, both halves of a doubled-back connector crossing the
    // same edge, ...) become one
    let mut alias: Vec<usize> = (0..verts.len()).collect();
    fn root(alias: &mut [usize], mut x: usize) -> usize {
        while alias[x] != x {
            alias[x] = alias[alias[x]];
            x = alias[x];
        }
        x
    }
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for v in 0..verts.len() {
        let key = ((verts[v].0 / eps).floor() as i64, (verts[v].1 / eps).floor() as i64);
        for gx in -1..=1 {
            for gy in -1..=1 {
                for &o in grid.get(&(key.0 + gx, key.1 + gy)).map(Vec::as_slice).unwrap_or(&[]) {
                    if (verts[o].0 - verts[v].0).abs() <= eps && (verts[o].1 - verts[v].1).abs() <= eps {
                        let (ra, rb) = (root(&mut alias, o), root(&mut alias, v));
                        alias[rb] = ra;
                    }
                }
            }
        }
        grid.entry(key).or_default().push(v);
    }

    // 3. pieces between merged vertices; overlapping pieces form one group with a net multiplicity
    let mut groups: HashMap<(usize, usize), (i32, Vec<usize>)> = HashMap::new();
    for (i, mut c) in cuts.into_iter().enumerate() {
        let mut chain: Vec<(f64, usize)> = vec![(0.0, i)];
        c.sort_by(|x, y| x.0.total_cmp(&y.0));
        chain.extend(c);
        chain.push((1.0, (i + 1) % m));
        for w in chain.windows(2) {
            let (ra, rb) = (root(&mut alias, w[0].1), root(&mut alias, w[1].1));
            if ra == rb {
                continue;
            }
            let (key, dir) = if ra < rb { ((ra, rb), 1) } else { ((rb, ra), -1) };
            let g = groups.entry(key).or_insert((0, Vec::new()));
            g.0 += dir;
            g.1.push(i);
        }
    }
    // keep the boundary of {winding > 0}, oriented with that region on its left
    let dist_to_poly = |p: P| -> f64 { (0..n).map(|k| seg_dist(p, pts[k], pts[(k + 1) % n])).fold(f64::INFINITY, f64::min) };
    let tol = scale * 1e-7 + 1e-12;
    let mut keys: Vec<(usize, usize)> = groups.keys().copied().collect();
    keys.sort_unstable();
    let mut next_of: HashMap<usize, usize> = HashMap::new();
    for (lo, hi) in keys {
        let (net, segs_on) = &groups[&(lo, hi)];
        let (pa, pb) = (verts[lo], verts[hi]);
        let len = ((pa.0 - pb.0).powi(2) + (pa.1 - pb.1).powi(2)).sqrt();
        let mid = ((pa.0 + pb.0) * 0.5, (pa.1 + pb.1) * 0.5);
        let right = ((pb.1 - pa.1) / len, -(pb.0 - pa.0) / len);
        let w_right = winding_right_of(mid, right, &raw, segs_on);
        let w_left = w_right + net;
        let edge = if w_right <= 0 && w_left > 0 {
            (lo, hi)
        } else if w_left <= 0 && w_right > 0 {
            (hi, lo)
        } else {
            continue;
        };
        if next_of.insert(edge.0, edge.1).is_some() {
            return Err(format!("offset {d} is degenerate here (the offset outline touches itself); try a slightly different distance"));
        }
    }

    // 4. stitch loops
    let mut starts: Vec<usize> = next_of.keys().copied().collect();
    starts.sort_unstable();
    let mut visited: HashSet<usize> = HashSet::new();
    let mut loops: Vec<Vec<P>> = Vec::new();
    for s in starts {
        if visited.contains(&s) {
            continue;
        }
        let mut lp = Vec::new();
        let mut cur = s;
        loop {
            if !visited.insert(cur) {
                if cur != s {
                    return Err(format!("offset {d} produced a non-simple outline; try a slightly different distance"));
                }
                break;
            }
            lp.push(verts[cur]);
            cur = *next_of
                .get(&cur)
                .ok_or_else(|| format!("offset {d} left an open outline (numerically degenerate); try a slightly different distance"))?;
        }
        loops.push(lp);
    }
    loops.retain(|l| l.len() >= 3 && signed_area(l).abs() > eps * scale);
    let pos = loops.iter().filter(|l| signed_area(l) > 0.0).count();
    let holes = loops.len() - pos;
    let mut res = match (pos, holes) {
        (1, 0) => loops.pop().ok_or("internal: missing loop")?,
        (0, 0) => return Err(format!("offset {d} collapses the polygon (it is thinner than 2 x |d| everywhere)")),
        (p, 0) => return Err(format!("offset {d} splits the outline into {p} separate pieces; offset2d returns one outline")),
        (_, h) => return Err(format!("offset {d} creates {h} hole(s) inside the outline; offset2d returns one outline without holes")),
    };

    // drop vertices that do not shape the outline: a hair from their predecessor (a miter clipped just below its
    // tip) or on the line through their neighbours (where a T-junction split a straight run)
    let mut k = 0;
    while res.len() > 3 && k < res.len() {
        let l = res.len();
        let (a, b, c) = (res[(k + l - 1) % l], res[k], res[(k + 1) % l]);
        let hair = (a.0 - b.0).abs() <= tol && (a.1 - b.1).abs() <= tol;
        if hair || seg_dist(b, a, c) <= tol {
            res.remove(k);
            k = k.saturating_sub(1);
        } else {
            k += 1;
        }
    }

    // verify: every vertex at |d| from the input (>= for miter tips), and a simple outline
    // a crossing on an arc's chord sits inside the true circle by at most the chord's sagitta
    let sagitta = d.abs() * (1.0 - (std::f64::consts::FRAC_PI_4 / segs as f64).cos());
    for p in &res {
        let dist = dist_to_poly(*p);
        let bad = dist < d.abs() - sagitta - tol || (!miter && dist > d.abs() + tol);
        if bad {
            return Err(format!(
                "internal check failed: offset vertex ({:.4}, {:.4}) sits {dist:.6} from the outline, expected {}",
                p.0,
                p.1,
                d.abs()
            ));
        }
    }
    if let Some(i) = find_self_intersection(&res, eps) {
        return Err(format!(
            "offset {d} self-intersects near ({:.4}, {:.4}) (numerically degenerate); try a slightly different distance",
            res[i].0, res[i].1
        ));
    }
    if cw {
        res.reverse();
    }
    Ok(res)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn area(p: &[P]) -> f64 {
        signed_area(p).abs()
    }

    #[test]
    fn square_round_and_miter() {
        let sq = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let r = offset_polygon(&sq, 1.0, 64, false).unwrap();
        let want = 100.0 + 40.0 + std::f64::consts::PI; // A + P d + pi d^2
        assert!((area(&r) - want).abs() < 1e-3, "{}", area(&r));
        let m = offset_polygon(&sq, 1.0, 8, true).unwrap();
        assert!((area(&m) - 144.0).abs() < 1e-9);
        let i = offset_polygon(&sq, -2.0, 8, false).unwrap();
        assert!((area(&i) - 36.0).abs() < 1e-9);
        let cw: Vec<P> = sq.iter().rev().copied().collect();
        assert!(signed_area(&offset_polygon(&cw, 1.0, 8, false).unwrap()) < 0.0);
    }

    #[test]
    fn global_trimming() {
        // L shape (4 mm and 2 mm arms): shrinking by 1.5 removes the thin arm, one piece remains
        let l = [(0.0, 0.0), (10.0, 0.0), (10.0, 4.0), (2.0, 4.0), (2.0, 10.0), (0.0, 10.0)];
        let s = offset_polygon(&l, -1.5, 16, false).unwrap();
        assert!(area(&s) > 6.0 && area(&s) < 9.0, "{}", area(&s));
        assert!(offset_polygon(&l, 3.0, 16, false).is_ok());
        // a C whose 1 mm opening closes when grown by 0.8 while the cavity stays: a hole -> error
        let c = [
            (0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (5.5, 10.0), (5.5, 8.0), (8.0, 8.0),
            (8.0, 2.0), (2.0, 2.0), (2.0, 8.0), (4.5, 8.0), (4.5, 10.0), (0.0, 10.0),
        ];
        assert!(offset_polygon(&c, 0.3, 8, false).is_ok());
        assert!(offset_polygon(&c, 0.8, 8, false).unwrap_err().contains("hole"));
        // a dumbbell whose 1 mm neck vanishes when shrunk by 0.6: two pieces -> error
        let db = [
            (0.0, 0.0), (4.0, 0.0), (4.0, 1.5), (6.0, 1.5), (6.0, 0.0), (10.0, 0.0),
            (10.0, 4.0), (6.0, 4.0), (6.0, 2.5), (4.0, 2.5), (4.0, 4.0), (0.0, 4.0),
        ];
        assert!(offset_polygon(&db, -0.6, 8, false).unwrap_err().contains("separate pieces"));
    }

    #[test]
    fn grid_coincidences() {
        // integer outlines offset by integers: offset edges overlap exactly and vertices land on other edges.
        // Expected areas from shapely's buffer (quad_segs = 16, mitre_limit = 4).
        let close = |p: &[P], want: f64| (area(p) - want).abs() <= want * 1e-3;
        // a U whose 2 mm notch closes exactly when grown by 1
        let u = [(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (4.0, 4.0), (4.0, 2.0), (2.0, 2.0), (2.0, 4.0), (0.0, 4.0)];
        let r = offset_polygon(&u, 1.0, 16, false).unwrap();
        assert!(close(&r, 46.704823), "{}", area(&r));
        assert!((area(&offset_polygon(&u, 1.0, 16, true).unwrap()) - 48.0).abs() < 1e-9);
        assert!(offset_polygon(&u, -1.0, 16, false).is_err());
        // a rectilinear outline with several 1 mm features
        let t = [
            (10.0, 1.0), (5.0, 1.0), (5.0, 2.0), (4.0, 2.0), (4.0, 5.0), (1.0, 5.0), (1.0, 9.0), (4.0, 9.0),
            (4.0, 6.0), (5.0, 6.0), (5.0, 9.0), (7.0, 9.0), (7.0, 6.0), (8.0, 6.0), (8.0, 3.0), (10.0, 3.0),
        ];
        assert!(close(&offset_polygon(&t, 1.0, 16, false).unwrap(), 80.228879));
        assert!((area(&offset_polygon(&t, 1.0, 16, true).unwrap()) - 82.0).abs() < 1e-9);
        assert!(offset_polygon(&t, -0.5, 16, true).unwrap_err().contains("separate pieces"));
    }

    #[test]
    fn long_miters_are_clipped() {
        // a 10 degree spike: its miter would reach ~11.5 x d, so it is cut flat at 4 x d from the corner
        let a = 10f64.to_radians();
        let spike = [(0.0, 0.0), (20.0, 0.0), (20.0 - 20.0 * a.cos(), 20.0 * a.sin())];
        let r = offset_polygon(&spike, 1.0, 8, true).unwrap();
        let v = ((a / 2.0).cos(), -(a / 2.0).sin()); // outward bisector at the (20, 0) corner
        let reach = r.iter().map(|p| (p.0 - 20.0) * v.0 + p.1 * v.1).fold(f64::MIN, f64::max);
        assert!((reach - 4.0).abs() < 1e-9, "{reach}");
    }

    #[test]
    fn bad_input_is_an_error() {
        let sq = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        assert!(offset_polygon(&sq, -5.0, 8, false).is_err());
        assert!(offset_polygon(&sq, -7.0, 8, false).unwrap_err().contains("collapses"));
        let bow = [(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 5.0)];
        assert!(offset_polygon(&bow, 1.0, 8, false).unwrap_err().contains("self-intersects"));
        assert!(offset_polygon(&[(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)], 1.0, 8, false).is_err());
        assert!(offset_polygon(&[(0.0, 0.0), (1.0, 0.0)], 1.0, 8, false).is_err());
    }
}
