use super::*;

#[derive(Debug)]
pub struct Vintage {
    pub start: Period,
    pub adjusted: Vec<f64>,
    pub seasonal: Option<Vec<f64>>,
    pub transform: Option<x13::Transform>,
    pub warnings: Vec<x13::Warning>,
}
#[derive(Debug)]
pub struct Spread {
    pub period: Period,
    pub count: usize,
    pub adjusted: f64,
    pub seasonal: Option<f64>,
    pub change: Option<f64>,
}
#[derive(Debug)]
pub struct Revision {
    pub as_of: Period,
    pub period: Period,
    pub estimate: f64,
    pub final_estimate: f64,
    pub revision: f64,
}
impl Plan {
    fn vintage(&self, input: Series<'_>, offset: usize, len: usize) -> Result<Vintage> {
        let start = input.start().shift(offset as i64)?;
        let fit = self
            .fit(Series::new(start, &input.values()[offset..offset + len]))
            .map_err(|e| format!("vintage starting {start}, length {len}: {e}"))?;
        Ok(Vintage {
            start,
            adjusted: fit.seasonally_adjusted().values().to_vec(),
            seasonal: fit.seasonal().map(|x| x.values().to_vec()),
            transform: fit.model().map(|m| m.transform()),
            warnings: fit.warnings().to_vec(),
        })
    }

    /// Annual shifts, last span ends at the last observation. Ranges in
    /// original units for SA and its first difference, factor units for S.
    pub fn sliding(
        &self,
        input: Series<'_>,
        years: usize,
        count: usize,
    ) -> Result<(Vec<Vintage>, Vec<Spread>)> {
        let s = input.frequency().periods_per_year() as usize;
        if years < 2 || count < 2 || years.saturating_add(count - 1) > input.len() / s {
            return Err("need at least two overlapping spans within the series".into());
        }
        let len = years * s;
        let base = input.len() - len - (count - 1) * s;
        let mut fits = Vec::with_capacity(count);
        for i in 0..count {
            fits.push(self.vintage(input, base + i * s, len)?);
        }
        let mut spreads = vec![];
        for t in 0..input.len() - base {
            let first = ((t + 1).saturating_sub(len)).div_ceil(s);
            let last = (t / s).min(count - 1);
            if first >= last {
                continue;
            }
            let range = |get: fn(&Vintage, usize) -> Option<f64>| {
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                let mut n = 0;
                for (i, f) in fits.iter().enumerate().take(last + 1).skip(first) {
                    if let Some(v) = get(f, t - i * s) {
                        lo = lo.min(v);
                        hi = hi.max(v);
                        n += 1;
                    }
                }
                (n >= 2).then_some(hi - lo)
            };
            spreads.push(Spread {
                period: input.start().shift((base + t) as i64)?,
                count: last - first + 1,
                adjusted: range(|v, j| Some(v.adjusted[j])).unwrap(),
                seasonal: if fits[first..=last]
                    .iter()
                    .all(|v| v.transform == fits[first].transform && v.seasonal.is_some())
                {
                    range(|v, j| Some(v.seasonal.as_ref()?[j]))
                } else {
                    None
                },
                change: range(|v, j| Some(v.adjusted[j] - v.adjusted[j.checked_sub(1)?])),
            });
        }
        Ok((fits, spreads))
    }

    /// Stream expanding-window revisions for the last 'depth' periods
    /// of each vintage, measured against the full-sample estimate.
    pub fn history(
        &self,
        input: Series<'_>,
        initial: usize,
        depth: usize,
        mut emit: impl FnMut(Revision),
    ) -> Result<()> {
        if initial == 0 || initial >= input.len() || depth == 0 {
            return Err("invalid initial length or revision depth".into());
        }
        let full = self.vintage(input, 0, input.len())?;
        for len in initial..input.len() {
            let fit = self.vintage(input, 0, len)?;
            let as_of = input.start().shift(len as i64 - 1)?;
            for i in len.saturating_sub(depth)..len {
                let estimate = fit.adjusted[i];
                let final_estimate = full.adjusted[i];
                emit(Revision {
                    as_of,
                    period: input.start().shift(i as i64)?,
                    estimate,
                    final_estimate,
                    revision: final_estimate - estimate,
                });
            }
        }
        Ok(())
    }
}
