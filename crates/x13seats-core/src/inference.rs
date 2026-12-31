//! Fixed-design regression diagnostics, separate from the ARIMA likelihood.
use super::Result;
use nalgebra::{DMatrix, DVector};
use rand::{Rng, SeedableRng, rngs::StdRng};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy)]
pub enum Covariance<'a> {
    Classical,
    Hc0,
    Hc1,
    Hc2,
    Hc3,
    Hac(usize),
    Crv1(&'a [i32]),
    Crv2(&'a [i32]),
    Crv3(&'a [i32]),
    Bootstrap { draws: usize, seed: u64 },
}

#[derive(Debug)]
pub struct Regression {
    pub beta: DVector<f64>,
    pub rank: usize,
    pub covariance: DMatrix<f64>,
}

pub(crate) fn tolerance(x: &DMatrix<f64>, max: f64) -> f64 {
    f64::EPSILON * x.nrows().max(x.ncols()) as f64 * max
}

/// Moore-Penrose fit. Under aliasing the coefficients and covariance refer
/// to the minimum-norm solution, not separately identified effects.
pub fn regress(y: &[f64], columns: &[&[f64]], method: Covariance<'_>) -> Result<Regression> {
    use Covariance::*;
    let n = y.len();
    let k = columns.len();
    if n == 0
        || k == 0
        || columns
            .iter()
            .any(|x| x.len() != n || x.iter().any(|v| !v.is_finite()))
        || y.iter().any(|v| !v.is_finite())
    {
        return Err("expected aligned finite regression data".into());
    }
    let x = DMatrix::from_fn(n, k, |i, j| columns[j][i]);
    let svd = x
        .clone()
        .try_svd(true, true, f64::EPSILON, 1000)
        .ok_or("SVD did not converge")?;
    let tol = tolerance(&x, svd.singular_values[0]);
    let rank = svd.singular_values.iter().filter(|s| **s > tol).count();
    if rank == 0 || rank >= n {
        return Err("no design rank or residual degrees of freedom".into());
    }
    let basis = if matches!(method, Crv2(_) | Crv3(_)) {
        Some(svd.u.as_ref().unwrap().columns(0, rank).into_owned())
    } else {
        None
    };
    let pinv = svd.pseudo_inverse(tol)?;
    let beta = &pinv * DVector::from_column_slice(y);
    let e = DVector::from_column_slice(y) - &x * &beta;
    let df = (n - rank) as f64;
    let mut cov = DMatrix::zeros(k, k);
    match method {
        Classical => cov = (&pinv * pinv.transpose()) * (e.norm_squared() / df),
        Hc0 | Hc1 | Hc2 | Hc3 | Hac(_) => {
            let mut scores = pinv.clone();
            for i in 0..n {
                let mut r = e[i];
                if matches!(method, Hc2 | Hc3) {
                    let d = 1. - x.row(i).transpose().dot(&pinv.column(i));
                    if d <= 1e-12 {
                        return Err("unit leverage".into());
                    }
                    r /= if matches!(method, Hc2) { d.sqrt() } else { d };
                }
                scores.column_mut(i).scale_mut(r);
            }
            cov = &scores * scores.transpose();
            if matches!(method, Hc1) {
                cov.scale_mut(n as f64 / df);
            }
            if let Hac(lags) = method {
                if lags >= n {
                    return Err("HAC lag must be shorter than the series".into());
                }
                for lag in 1..=lags {
                    let c = scores.columns(lag, n - lag) * scores.columns(0, n - lag).transpose();
                    cov += (&c + c.transpose()) * (1. - lag as f64 / (lags + 1) as f64);
                }
            }
        }
        Crv1(ids) | Crv2(ids) | Crv3(ids) => {
            if ids.len() != n {
                return Err("cluster labels must align with observations".into());
            }
            let mut groups = BTreeMap::new();
            for (i, id) in ids.iter().enumerate() {
                groups.entry(id).or_insert_with(Vec::new).push(i);
            }
            let g = groups.len();
            if g < 2 {
                return Err("at least two clusters required".into());
            }
            for rows in groups.values() {
                let a = pinv.select_columns(rows);
                let mut residuals = e.select_rows(rows);
                if let Some(q) = &basis {
                    // H_gg = Q_g Q_g'. Work in the smaller coefficient space.
                    let block = q.select_rows(rows);
                    let eig = (block.transpose() * &block).symmetric_eigen();
                    let axes = block * eig.eigenvectors;
                    let mut z = axes.transpose() * &residuals;
                    for (v, lambda) in z.iter_mut().zip(eig.eigenvalues.iter()) {
                        let d = 1. - lambda;
                        if d <= 1e-12 {
                            return Err("singular cluster leverage".into());
                        }
                        *v /= if matches!(method, Crv2(_)) {
                            d.sqrt() * (1. + d.sqrt())
                        } else {
                            d
                        };
                    }
                    residuals += axes * z;
                }
                let score = a * residuals;
                cov += &score * score.transpose();
            }
            let g = g as f64;
            if matches!(method, Crv1(_)) {
                cov.scale_mut(g / (g - 1.) * (n - 1) as f64 / df);
            }
            if matches!(method, Crv3(_)) {
                cov.scale_mut((g - 1.) / g);
            }
        }
        Bootstrap { draws, seed } => {
            if draws < 2 {
                return Err("need at least two bootstrap draws".into());
            }
            let mut rng = StdRng::seed_from_u64(seed);
            let mut mean = DVector::zeros(k);
            let mut sample = DVector::zeros(n);
            let center = e.mean();
            for b in 1..=draws {
                for v in sample.iter_mut() {
                    *v = e[rng.random_range(0..n)] - center;
                }
                let delta = &pinv * &sample - &mean;
                mean += &delta / (b as f64);
                cov += (&delta * delta.transpose()) * ((b - 1) as f64 / b as f64);
            }
            cov.scale_mut(1. / (draws - 1) as f64);
        }
    }
    if !cov.iter().chain(beta.iter()).all(|v| v.is_finite()) {
        return Err("nonfinite regression result".into());
    }
    Ok(Regression {
        beta,
        rank,
        covariance: cov,
    })
}
