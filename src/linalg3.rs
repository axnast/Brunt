//! Small 3D vector and matrix helpers for element formulations.
//!
//! Deliberately minimal and dependency-free: the solver is the CPU reference,
//! and every helper here has an obvious flat-array equivalent for the GPU port.

/// 3-vector.
pub type V3 = [f64; 3];

/// Dot product.
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product.
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Euclidean norm.
#[inline]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// `a + b`.
#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// `a - b`.
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `s * a`.
#[inline]
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// Normalise, returning `None` for a near-zero vector.
#[inline]
pub fn normalize(a: V3) -> Option<V3> {
    let n = norm(a);
    if n < 1e-300 {
        None
    } else {
        Some(scale(a, 1.0 / n))
    }
}

/// Rotate `v` about the unit axis `axis` by angle `theta` (Rodrigues).
pub fn rotate_axis_angle(axis: V3, theta: f64, v: V3) -> V3 {
    let k = normalize(axis).expect("rotation axis must be non-zero");
    let (s, c) = theta.sin_cos();
    add(
        add(scale(v, c), scale(cross(k, v), s)),
        scale(k, dot(k, v) * (1.0 - c)),
    )
}

/// Skew-symmetric matrix of a vector, as a function producing `a x v`.
#[inline]
pub fn skew(a: V3) -> impl Fn(V3) -> V3 {
    move |v| cross(a, v)
}

/// Smallest eigenvector of a symmetric 3x3 matrix by Jacobi rotation.
///
/// Used for the local frame of a shell element, where the third axis is the
/// normal. Deterministic and dependency-free, which matters because the whole
/// run must be reproducible.
pub fn smallest_eigenvector_sym3(m: [[f64; 3]; 3]) -> V3 {
    let mut a = m;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    for _sweep in 0..32 {
        let mut off = 0.0;
        for i in 0..3 {
            for j in (i + 1)..3 {
                off += a[i][j] * a[i][j];
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..2 {
            for q in (p + 1)..3 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
                let (s, c) = theta.sin_cos();
                // A <- A G
                for k in 0..3 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                // A <- G^T A
                for k in 0..3 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                // V <- V G
                for k in 0..3 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }

    let mut best = 0;
    for i in 1..3 {
        if a[i][i] < a[best][best] {
            best = i;
        }
    }
    [v[0][best], v[1][best], v[2][best]]
}

/// Local frame of a quadrilateral from its corner coordinates.
///
/// `e3` is the normal: the smallest-eigenvalue direction of the surface second
/// moment about the centroid, which is robust for warped elements where a cross
/// product of the diagonals is not. `e1` is the 1-2 edge purged of its normal
/// component and normalised, so the frame is orthonormal and a constant global
/// strain maps to a constant local strain. Both normalisations are required;
/// without them the membrane patch test fails on any rotated element.
pub fn quad_frame(x: &[[f64; 3]; 4]) -> [[f64; 3]; 3] {
    let mut c = [0.0; 3];
    for p in x {
        for k in 0..3 {
            c[k] += 0.25 * p[k];
        }
    }
    let mut m = [[0.0f64; 3]; 3];
    for p in x {
        let d = sub(*p, c);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += d[i] * d[j];
            }
        }
    }
    let mut e3 = smallest_eigenvector_sym3(m);
    if e3[2] < 0.0 {
        e3 = [-e3[0], -e3[1], -e3[2]];
    }
    let edge = sub(x[1], x[0]);
    let d = dot(edge, e3);
    let e1 = normalize([edge[0] - d * e3[0], edge[1] - d * e3[1], edge[2] - d * e3[2]])
        .expect("degenerate element: edge 1-2 is parallel to the normal");
    let e2 = cross(e3, e1);
    [e1, e2, e3]
}

/// Number of eigenvalues of a symmetric matrix below `tol_rel * max_eigenvalue`.
///
/// Cyclic Jacobi on a dense symmetric matrix. Only used for small verification
/// patches, so the `O(n^3)` cost is irrelevant; production assembly never calls
/// this.
pub fn count_small_eigenvalues(a: &[f64], n: usize, tol_rel: f64) -> usize {
    let mut m = a.to_vec();
    for _sweep in 0..40 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                off += m[i * n + j] * m[i * n + j];
            }
        }
        if off < 1e-24 {
            break;
        }
        for p in 0..n.saturating_sub(1) {
            for q in (p + 1)..n {
                let apq = m[p * n + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = 0.5 * (2.0 * apq).atan2(m[q * n + q] - m[p * n + p]);
                let (s, c) = theta.sin_cos();
                for k in 0..n {
                    let akp = m[k * n + p];
                    let akq = m[k * n + q];
                    m[k * n + p] = c * akp - s * akq;
                    m[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = m[p * n + k];
                    let aqk = m[q * n + k];
                    m[p * n + k] = c * apk - s * aqk;
                    m[q * n + k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut max_diag = 0.0f64;
    for i in 0..n {
        max_diag = max_diag.max(m[i * n + i].abs());
    }
    if max_diag == 0.0 {
        return n;
    }
    let tol = tol_rel * max_diag;
    (0..n).filter(|&i| m[i * n + i].abs() < tol).count()
}

/// Assemble a 24x24 element stiffness matrix (row-major flat) from a 6x6
/// constitutive matrix and a 24x6 B-matrix, `K = B^T D B * weight`.
///
/// `b` is stored row-major as `b[row * 6 + col]`, `row` running over the 24
/// nodal dofs and `col` over the 6 generalised strains.
/// Solve `A x = b` for a symmetric positive-definite `A`, by Cholesky.
///
/// `a` is `n x n` row-major and is overwritten. Returns `None` if `A` is not
/// positive definite, which for these verification patches means the boundary
/// conditions left a mechanism rather than that the element is wrong.
#[allow(clippy::needless_range_loop)]
pub fn cholesky_solve(a: &mut [f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    // Lower triangle, in place.
    for j in 0..n {
        let mut d = a[j * n + j];
        for k in 0..j {
            d -= a[j * n + k] * a[j * n + k];
        }
        if d <= 0.0 {
            return None;
        }
        let l = d.sqrt();
        a[j * n + j] = l;
        for i in (j + 1)..n {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / l;
        }
    }
    // Forward substitution L y = b.
    let mut y = b.to_vec();
    for i in 0..n {
        let mut s = y[i];
        for k in 0..i {
            s -= a[i * n + k] * y[k];
        }
        y[i] = s / a[i * n + i];
    }
    // Back substitution L^T x = y.
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in (i + 1)..n {
            s -= a[k * n + i] * y[k];
        }
        y[i] = s / a[i * n + i];
    }
    Some(y)
}

#[allow(clippy::needless_range_loop)]
pub fn bt_d_b(b: &[f64], d: &[f64; 36], weight: f64, k: &mut [f64]) {
    // db = D * B, 6 x 24
    let mut db = vec![0.0; 6 * 24];
    for i in 0..6 {
        for j in 0..24 {
            let mut s = 0.0;
            for kk in 0..6 {
                s += d[i * 6 + kk] * b[j * 6 + kk];
            }
            db[i * 24 + j] = s;
        }
    }
    for i in 0..24 {
        for j in 0..24 {
            let mut s = 0.0;
            for kk in 0..6 {
                s += b[i * 6 + kk] * db[kk * 24 + j];
            }
            k[i * 24 + j] += s * weight;
        }
    }
}
