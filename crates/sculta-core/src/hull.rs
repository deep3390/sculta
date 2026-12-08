//! 3D convex hull (incremental, robust to coplanar / duplicate input points).
//!
//! The visible region for each new point is grown from its farthest face across shared edges, so the
//! horizon is always one closed loop; the finished mesh is re-checked (every directed edge used once,
//! its twin present) and an error is returned instead of a broken mesh.

use crate::math::Vec3;
use crate::mesh::PolyMesh;
use std::collections::HashMap;

/// Upper bound on input points (keeps the O(n * faces) construction bounded).
pub const MAX_HULL_POINTS: usize = 200_000;

struct Tri {
    v: [usize; 3],
    n: Vec3,
    d: f64,
    alive: bool,
}

fn make_tri(pts: &[Vec3], a: usize, b: usize, c: usize) -> Option<Tri> {
    let n = (pts[b] - pts[a]).cross(pts[c] - pts[a]);
    let l = n.len();
    if !(l.is_finite() && l > 0.0) {
        return None;
    }
    let n = n / l;
    Some(Tri { v: [a, b, c], n, d: n.dot(pts[a]), alive: true })
}

/// Convex hull of `points` as a closed, outward-wound triangle mesh (faces tagged `hull`).
/// Errors on fewer than 4 points, non-finite input, or input with no volume (all points coplanar).
pub fn convex_hull(points: &[Vec3], op_id: u32) -> Result<PolyMesh, String> {
    if points.len() < 4 {
        return Err(format!("hull needs at least 4 points (got {})", points.len()));
    }
    if points.len() > MAX_HULL_POINTS {
        return Err(format!("hull input of {} points exceeds limit ({MAX_HULL_POINTS})", points.len()));
    }
    if points.iter().any(|p| !p.is_finite()) {
        return Err("hull input contains non-finite coordinates".into());
    }
    let pts = points;
    let mut lo = pts[0];
    let mut hi = pts[0];
    for p in pts {
        lo = lo.min(*p);
        hi = hi.max(*p);
    }
    let scale = (hi - lo).len();
    if scale <= 0.0 {
        return Err("hull input points are all identical".into());
    }
    let eps = scale * 1e-9;

    // Initial tetrahedron from extreme points.
    let i0 = (0..pts.len())
        .min_by(|&a, &b| pts[a].x.total_cmp(&pts[b].x))
        .ok_or("empty hull input")?;
    let far = |f: &dyn Fn(Vec3) -> f64| -> (usize, f64) {
        let mut best = (0usize, -1.0f64);
        for (i, p) in pts.iter().enumerate() {
            let v = f(*p);
            if v > best.1 {
                best = (i, v);
            }
        }
        best
    };
    let (i1, d1) = far(&|p| (p - pts[i0]).len());
    if d1 <= eps {
        return Err("hull input points are all identical".into());
    }
    let dir = (pts[i1] - pts[i0]) / d1;
    let (i2, d2) = far(&|p| {
        let v = p - pts[i0];
        (v - dir * v.dot(dir)).len()
    });
    if d2 <= eps {
        return Err("hull input points are collinear: the hull has no volume".into());
    }
    let n012 = (pts[i1] - pts[i0]).cross(pts[i2] - pts[i0]).normalized();
    let (i3, d3) = far(&|p| (p - pts[i0]).dot(n012).abs());
    if d3 <= eps {
        return Err("hull input points are coplanar: the hull has no volume".into());
    }

    let mut tris: Vec<Tri> = Vec::new();
    let mut edge: HashMap<(usize, usize), usize> = HashMap::new(); // directed edge -> tri
    let centroid = (pts[i0] + pts[i1] + pts[i2] + pts[i3]) / 4.0;
    let add = |tris: &mut Vec<Tri>, edge: &mut HashMap<(usize, usize), usize>, a: usize, b: usize, c: usize| -> Result<(), String> {
        let t = make_tri(pts, a, b, c).ok_or("hull produced a degenerate face")?;
        let id = tris.len();
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if edge.insert((u, v), id).is_some() {
                return Err("hull construction lost manifoldness (numerically degenerate input)".into());
            }
        }
        tris.push(t);
        Ok(())
    };
    for (a, b, c) in [(i0, i1, i2), (i0, i1, i3), (i0, i2, i3), (i1, i2, i3)] {
        // orient each face away from the simplex centroid
        let t = make_tri(pts, a, b, c).ok_or("hull produced a degenerate face")?;
        if t.n.dot(centroid) - t.d > 0.0 {
            add(&mut tris, &mut edge, a, c, b)?;
        } else {
            add(&mut tris, &mut edge, a, b, c)?;
        }
    }

    // Insert the remaining points, farthest from the centroid first (fewer wasted faces).
    let mut order: Vec<usize> = (0..pts.len()).filter(|&i| ![i0, i1, i2, i3].contains(&i)).collect();
    order.sort_by(|&a, &b| (pts[b] - centroid).len_sq().total_cmp(&(pts[a] - centroid).len_sq()));
    let mut visible = Vec::new();
    let mut stack = Vec::new();
    let mut mark: Vec<u32> = Vec::new();
    let mut stamp = 0u32;
    for p in order {
        let pp = pts[p];
        // farthest visible face
        let mut best = None;
        let mut best_d = eps;
        for (i, t) in tris.iter().enumerate() {
            if t.alive {
                let d = t.n.dot(pp) - t.d;
                if d > best_d {
                    best_d = d;
                    best = Some(i);
                }
            }
        }
        let Some(seed) = best else { continue };
        // grow the visible region across edges
        stamp += 1;
        mark.resize(tris.len(), 0);
        visible.clear();
        stack.clear();
        stack.push(seed);
        mark[seed] = stamp;
        while let Some(f) = stack.pop() {
            visible.push(f);
            let v = tris[f].v;
            for (u, w) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                if let Some(&g) = edge.get(&(w, u)) {
                    if mark[g] != stamp && tris[g].alive && tris[g].n.dot(pp) - tris[g].d > eps {
                        mark[g] = stamp;
                        stack.push(g);
                    }
                }
            }
        }
        // horizon: edges of visible faces whose twin is not visible
        let mut horizon = Vec::new();
        for &f in &visible {
            let v = tris[f].v;
            for (u, w) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                match edge.get(&(w, u)) {
                    Some(&g) if mark[g] == stamp => {}
                    Some(_) => horizon.push((u, w)),
                    None => return Err("hull construction lost manifoldness (numerically degenerate input)".into()),
                }
            }
        }
        for &f in &visible {
            tris[f].alive = false;
            let v = tris[f].v;
            for (u, w) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                edge.remove(&(u, w));
            }
        }
        for (u, w) in horizon {
            add(&mut tris, &mut edge, u, w, p)?;
        }
    }

    // Final check: closed 2-manifold, every directed edge has its twin.
    for &(u, w) in edge.keys() {
        if !edge.contains_key(&(w, u)) {
            return Err("hull construction left an open edge (numerically degenerate input)".into());
        }
    }

    let mut m = PolyMesh::new();
    let mut remap: HashMap<usize, usize> = HashMap::new();
    for t in tris.iter().filter(|t| t.alive) {
        let mut f = [0usize; 3];
        for (k, &vi) in t.v.iter().enumerate() {
            f[k] = *remap.entry(vi).or_insert_with(|| m.add_vert(pts[vi]));
        }
        m.add_face(smallvec::smallvec![f[0], f[1], f[2]], op_id, Some("hull"));
    }
    Ok(m)
}
