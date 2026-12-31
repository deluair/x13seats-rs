//! Additive STL with local linear fits and optional bisquare reweighting.
use super::Result;

#[derive(Clone, Copy, Debug)]
pub struct Stl {
    pub period: usize,
    pub seasonal: usize,
    pub trend: Option<usize>,
    pub low_pass: Option<usize>,
    pub inner: usize,
    pub outer: usize,
}

#[derive(Debug)]
pub struct Decomposition {
    pub seasonal: Vec<f64>,
    pub trend: Vec<f64>,
    pub remainder: Vec<f64>,
    pub weights: Vec<f64>,
}

impl Stl {
    pub fn new(period: usize, robust: bool) -> Self {
        Self {
            period,
            seasonal: 7,
            trend: None,
            low_pass: None,
            inner: if robust { 2 } else { 5 },
            outer: if robust { 15 } else { 0 },
        }
    }

    pub fn fit(&self, y: &[f64]) -> Result<Decomposition> {
        let n = y.len();
        let p = self.period;
        if p < 2 || n / p < 2 || self.inner == 0 || y.iter().any(|v| !v.is_finite()) {
            return Err(
                "STL needs period >= 2, two finite cycles and a positive inner count".into(),
            );
        }
        let ns = self.seasonal;
        if ns < 3 || ns.is_multiple_of(2) {
            return Err("seasonal span must be odd and >= 3".into());
        }
        let nt = self
            .trend
            .unwrap_or_else(|| (1.5 * p as f64 / (1. - 1.5 / ns as f64)).ceil() as usize | 1);
        let nl = self.low_pass.unwrap_or((p + 1) | 1);
        if [nt, nl].iter().any(|k| *k <= p || k.is_multiple_of(2)) {
            return Err("trend and low-pass spans must be odd and exceed the period".into());
        }
        let mut seasonal = vec![0.; n];
        let mut trend = vec![0.; n];
        let mut weights = vec![1.; n];
        let mut work = vec![0.; n];
        let mut ext = vec![0.; n + 2 * p];
        let mut a = vec![0.; n + p + 1];
        let mut b = vec![0.; if p <= 6 { 0 } else { n + 2 }];
        let mut scratch = vec![0.; n.min(ns.max(nt).max(nl))];
        for step in 0..=self.outer {
            if step > 0 {
                for i in 0..n {
                    work[i] = (y[i] - (trend[i] + seasonal[i])).abs();
                }
                weights.copy_from_slice(&work);
                let (left, mid, _) = work.select_nth_unstable_by(n / 2, f64::total_cmp);
                let lower = if n.is_multiple_of(2) {
                    left.iter().copied().fold(0., f64::max)
                } else {
                    *mid
                };
                let scale = 3. * (*mid + lower);
                for w in &mut weights {
                    *w = if *w <= 0.001 * scale || scale == 0. {
                        1.
                    } else if *w > 0.999 * scale {
                        0.
                    } else {
                        (1. - (*w / scale).powi(2)).powi(2)
                    };
                }
            }
            let rw = (step > 0).then_some(weights.as_slice());
            for _ in 0..self.inner {
                for i in 0..n {
                    work[i] = y[i] - trend[i];
                }
                smooth(&work, &mut ext, p, ns, rw, &mut scratch);
                match p {
                    2 => low_pass::<2>(&ext, &mut a[..n]),
                    3 => low_pass::<3>(&ext, &mut a[..n]),
                    4 => low_pass::<4>(&ext, &mut a[..n]),
                    5 => low_pass::<5>(&ext, &mut a[..n]),
                    6 => low_pass::<6>(&ext, &mut a[..n]),
                    _ => {
                        moving(&ext, &mut a, p);
                        moving(&a, &mut b, p);
                        moving(&b, &mut a[..n], 3);
                    }
                }
                smooth(&a[..n], &mut work, 1, nl, None, &mut scratch);
                for i in 0..n {
                    seasonal[i] = ext[p + i] - work[i];
                    work[i] = y[i] - seasonal[i];
                }
                smooth(&work, &mut trend, 1, nt, rw, &mut scratch);
            }
        }
        for i in 0..n {
            work[i] -= trend[i];
            if !work[i].is_finite() {
                return Err("nonfinite STL result".into());
            }
        }
        Ok(Decomposition {
            seasonal,
            trend,
            remainder: work,
            weights,
        })
    }
}

// Convolve two length-P boxcars and a length-three boxcar in one
// symmetric pass for short cycles. Longer cycles use rolling sums.
fn low_pass<const P: usize>(x: &[f64], out: &mut [f64]) {
    for (y, w) in out.iter_mut().zip(x.windows(2 * P + 1)) {
        let mut total = w[0] + w[2 * P] + (3 * P - 2) as f64 * w[P];
        for j in 1..P {
            total += (3 * j) as f64 * (w[j] + w[2 * P - j]);
        }
        *y = total / (3 * P * P) as f64;
    }
}

fn moving(x: &[f64], out: &mut [f64], k: usize) {
    let mut s = x[..k].iter().sum::<f64>();
    out[0] = s / k as f64;
    for ((v, hi), lo) in out[1..].iter_mut().zip(&x[k..]).zip(x) {
        s += hi - lo;
        *v = s / k as f64;
    }
}

fn tricube(r: f64, h: f64) -> f64 {
    if r > 0.999 * h {
        0.
    } else if r <= 0.001 * h {
        1.
    } else {
        (1. - (r / h).powi(3)).powi(3)
    }
}

// Full, unweighted centered windows have zero first moment. Apply their
// shared kernel in chronological order even for strided seasonal subseries.
fn short_kernel<const H: usize>(x: &[f64], out: &mut [f64], stride: usize, weights: &[f64]) {
    let w: &[f64; H] = weights.try_into().unwrap();
    let margin = (H - 1) * stride;
    for (v, row) in out.iter_mut().zip(x[stride..].windows(2 * margin + 1)) {
        let mut value = w[H - 1] * row[margin];
        for j in 0..H - 1 {
            value += w[j] * (row[j * stride] + row[2 * margin - j * stride]);
        }
        *v = value;
    }
}

fn centered(x: &[f64], out: &mut [f64], stride: usize, kernel: &mut [f64]) {
    let h = kernel.len() / 2;
    for (j, w) in kernel.iter_mut().enumerate() {
        *w = tricube(j.abs_diff(h) as f64, h as f64);
    }
    let scale = kernel.iter().sum::<f64>();
    if (2..=6).contains(&h) {
        let w = &mut kernel[1..=h];
        for v in w.iter_mut() {
            *v /= scale;
        }
        return match h {
            2 => short_kernel::<2>(x, out, stride, w),
            3 => short_kernel::<3>(x, out, stride, w),
            4 => short_kernel::<4>(x, out, stride, w),
            5 => short_kernel::<5>(x, out, stride, w),
            _ => short_kernel::<6>(x, out, stride, w),
        };
    }
    let center = kernel[h] / scale;
    for (v, z) in out.iter_mut().zip(&x[h * stride..]) {
        *v = center * z;
    }
    for (j, &w) in kernel.iter().enumerate().take(h).skip(1) {
        let c = w / scale;
        let left = &x[j * stride..];
        let right = &x[(2 * h - j) * stride..];
        for ((v, a), b) in out.iter_mut().zip(left).zip(right) {
            *v += c * (a + b);
        }
    }
}

fn smooth(
    x: &[f64],
    out: &mut [f64],
    stride: usize,
    span: usize,
    rw: Option<&[f64]>,
    scratch: &mut [f64],
) {
    let pad = (out.len() - x.len()) / 2;
    let half = span / 2;
    let fast = rw.is_none() && span <= x.len() / stride;
    if fast {
        let margin = half * stride;
        centered(
            x,
            &mut out[pad + margin..pad + x.len() - margin],
            stride,
            &mut scratch[..span],
        );
    }
    for phase in 0..stride {
        let n = (x.len() - phase).div_ceil(stride);
        let width = n.min(span);
        let mut estimate = |t: isize| {
            let start = (t.max(0) as usize).saturating_sub(half).min(n - width);
            let end = start + width - 1;
            let radius = (t.abs_diff(start as isize).max(t.abs_diff(end as isize))
                + span.saturating_sub(n) / 2) as f64;
            let w = &mut scratch[..width];
            let mut mass = 0.;
            for (j, v) in w.iter_mut().enumerate() {
                let k = start + j;
                *v = tricube(t.abs_diff(k as isize) as f64, radius)
                    * rw.map_or(1., |r| r[phase + k * stride]);
                mass += *v;
            }
            if mass <= 0. {
                return None;
            }
            let mut mean = 0.;
            for (j, v) in w.iter_mut().enumerate() {
                *v /= mass;
                mean += *v * (start + j + 1) as f64;
            }
            let var = w
                .iter()
                .enumerate()
                .map(|(j, v)| v * ((start + j + 1) as f64 - mean).powi(2))
                .sum::<f64>();
            if var.sqrt() > 0.001 * (n - 1) as f64 {
                let slope = (t as f64 + 1. - mean) / var;
                for (j, v) in w.iter_mut().enumerate() {
                    *v *= 1. + slope * ((start + j + 1) as f64 - mean);
                }
            }
            Some(
                w.iter()
                    .enumerate()
                    .map(|(j, v)| v * x[phase + (start + j) * stride])
                    .sum::<f64>(),
            )
        };
        let left = if fast { half } else { n };
        let right = if fast { n - half } else { n };
        for i in (0..left).chain(right..n) {
            let index = phase + i * stride;
            out[pad + index] = estimate(i as isize).unwrap_or(x[index]);
        }
        if pad != 0 {
            out[phase] = estimate(-1).unwrap_or(out[phase + stride]);
            let last = phase + n * stride;
            out[last + stride] = estimate(n as isize).unwrap_or(out[last]);
        }
    }
}
