use super::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Ramadan,
    ChineseNewYear,
}

#[derive(Clone, Debug)]
pub struct Holiday {
    pub kind: Kind,
    /// Inclusive Gregorian dates encoded YYYYMMDD, in chronological order.
    pub windows: Vec<(u32, u32)>,
    /// Inclusive years for which the caller certifies complete coverage.
    pub years: (i32, i32),
}

fn date(code: u32) -> Result<(i32, u8, u8)> {
    let (y, m, d) = (
        (code / 10000) as i32,
        (code / 100 % 100) as u8,
        (code % 100) as u8,
    );
    if !(1..=9999).contains(&y) || !(1..=12).contains(&m) || d == 0 || d > days(y, m) {
        return Err(format!("invalid Gregorian date {code}").into());
    }
    Ok((y, m, d))
}
fn days(y: i32, m: u8) -> u8 {
    match m {
        2 => 28 + u8::from(y % 4 == 0 && (y % 100 != 0 || y % 400 == 0)),
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    }
}
impl Holiday {
    /// Fraction of each event in the period, centered by season on observations only.
    pub fn column(&self, start: Period, n: usize, forecast_years: u8) -> Result<UserRegressor> {
        let s = start.frequency().periods_per_year() as usize;
        let len = n
            .checked_add(s * forecast_years as usize)
            .ok_or("invalid length")?;
        if n < s
            || !(1..=9999).contains(&self.years.0)
            || self.years.1 > 9999
            || self.years.0 > start.year()
            || self.years.1 < start.shift(i64::try_from(len)? - 1)?.year()
        {
            return Err(format!(
                "{:?} calendar must cover observations and extensions",
                self.kind
            )
            .into());
        }
        let mut x = vec![0.; len];
        let mut covered = vec![false; (self.years.1 - self.years.0 + 1) as usize];
        let mut prev = 0;
        for &(first, last) in &self.windows {
            let (mut y, mut m, d) = date(first)?;
            let (ey, em, ed) = date(last)?;
            if first <= prev || first > last || 12 * (ey - y) + em as i32 - m as i32 > 2 {
                return Err("holiday windows must be ordered, disjoint and span at most three calendar months".into());
            }
            for year in y..=ey {
                if let Some(flag) = covered.get_mut((year - self.years.0) as usize) {
                    *flag = true;
                }
            }
            prev = last;
            let mut parts = [(0i64, 0u8); 3];
            let mut total = 0u16;
            for (j, part) in parts.iter_mut().enumerate() {
                let end = (y, m) == (ey, em);
                let count = if end { ed } else { days(y, m) } - if j == 0 { d - 1 } else { 0 };
                let index =
                    (y - start.year()) as i64 * s as i64 + ((m - 1) as usize / (12 / s)) as i64 + 1
                        - start.subperiod() as i64;
                *part = (index, count);
                total += count as u16;
                if end {
                    break;
                }
                if m == 12 {
                    y += 1;
                    m = 1;
                } else {
                    m += 1;
                }
            }
            for (index, count) in parts {
                if let Some(v) = x.get_mut(index as usize) {
                    *v += count as f64 / total as f64;
                }
            }
        }
        if let Some(i) = covered.iter().position(|v| !v) {
            return Err(format!(
                "missing {:?} window for {}",
                self.kind,
                self.years.0 + i as i32
            )
            .into());
        }
        for k in 0..s {
            let obs = x[k..n].iter().step_by(s);
            let mean = obs.clone().sum::<f64>() / obs.count() as f64;
            for v in x[k..].iter_mut().step_by(s) {
                *v -= mean;
            }
        }
        if x[..n].iter().all(|v| v.abs() < 1e-14) {
            return Err(format!("{:?} has no within-season variation", self.kind).into());
        }
        Ok(UserRegressor::new(
            UserRegressorType::Holiday,
            Series::new(start, &x),
        )?)
    }
}
