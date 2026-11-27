//! Numerics that reproduce the numpy calls used by the original implementation.

/// numpy's pairwise summation (`pairwise_sum` in `loops_utils.h`), so means are
/// bit-identical to `np.mean` on a contiguous float64 array.
fn pairwise_sum(a: &[f64]) -> f64 {
    const BLOCK: usize = 128;
    let n = a.len();
    if n < 8 {
        let mut res = 0.0;
        for &x in a {
            res += x;
        }
        res
    } else if n <= BLOCK {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise_sum(&a[..n2]) + pairwise_sum(&a[n2..])
    }
}

/// `np.sum`.
pub fn sum(a: &[f64]) -> f64 {
    pairwise_sum(a)
}

/// `np.mean` (NaN for an empty slice, as numpy does).
pub fn mean(a: &[f64]) -> f64 {
    if a.is_empty() {
        return f64::NAN;
    }
    pairwise_sum(a) / a.len() as f64
}

/// `np.median` (NaN for an empty slice).
pub fn median(a: &[f64]) -> f64 {
    if a.is_empty() {
        return f64::NAN;
    }
    let mut v = a.to_vec();
    v.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        mean(&[v[n / 2 - 1], v[n / 2]])
    }
}

/// `np.min`.
pub fn min(a: &[f64]) -> f64 {
    a.iter().copied().fold(f64::INFINITY, f64::min)
}

/// `np.max`.
pub fn max(a: &[f64]) -> f64 {
    a.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// `np.mean(arr <op> threshold)`: fraction of elements satisfying a predicate.
pub fn fraction<F: Fn(f64) -> bool>(a: &[f64], pred: F) -> f64 {
    if a.is_empty() {
        return f64::NAN;
    }
    a.iter().filter(|&&x| pred(x)).count() as f64 / a.len() as f64
}

/// Index of the first minimum (`np.argmin`).
pub fn argmin(a: &[f64]) -> usize {
    let mut best = 0;
    for (i, &x) in a.iter().enumerate() {
        if x < a[best] {
            best = i;
        }
    }
    best
}

/// Index of the first maximum (`np.argmax`).
pub fn argmax(a: &[f64]) -> usize {
    let mut best = 0;
    for (i, &x) in a.iter().enumerate() {
        if x > a[best] {
            best = i;
        }
    }
    best
}

/// `np.corrcoef(a, b)[0, 1]`: Pearson correlation, NaN when undefined, clipped to [-1, 1].
pub fn corrcoef(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    if n != b.len() || n < 2 {
        return f64::NAN;
    }
    let ma = mean(a);
    let mb = mean(b);
    let da: Vec<f64> = a.iter().map(|x| x - ma).collect();
    let db: Vec<f64> = b.iter().map(|x| x - mb).collect();
    let cov: f64 = da.iter().zip(&db).map(|(x, y)| x * y).sum::<f64>();
    let va: f64 = da.iter().map(|x| x * x).sum::<f64>();
    let vb: f64 = db.iter().map(|y| y * y).sum::<f64>();
    let r = cov / (va.sqrt() * vb.sqrt());
    if r.is_nan() { r } else { r.clamp(-1.0, 1.0) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic_stats() {
        assert_eq!(mean(&[1.0, 2.0, 3.0]), 2.0);
        assert_eq!(median(&[3.0, 1.0, 2.0, 4.0]), 2.5);
        assert!(mean(&[]).is_nan());
        let big: Vec<f64> = (0..1000).map(|i| i as f64 * 0.1).collect();
        assert!((mean(&big) - 49.95).abs() < 1e-9);
        assert!((corrcoef(&[1.0, 2.0, 3.0], &[2.0, 4.0, 6.0]) - 1.0).abs() < 1e-12);
        assert!(corrcoef(&[1.0, 1.0], &[2.0, 3.0]).is_nan());
        assert_eq!(argmin(&[3.0, 1.0, 1.0]), 1);
    }
}
