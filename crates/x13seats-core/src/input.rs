use super::{Period, Result};
use serde_json::Value;
use std::{fs, path::Path};

fn number(token: &str) -> Result<f64> {
    match token.trim() {
        "" | "." | "NA" | "N/A" | "null" => Ok(f64::NAN),
        s => {
            let v: f64 = s.parse()?;
            if v.is_infinite() {
                return Err("infinite observation".into());
            }
            Ok(v)
        }
    }
}

fn check_date(start: Period, offset: usize, token: &str) -> Result<()> {
    let period = start.shift(i64::try_from(offset)?)?;
    let month = 1 + (period.subperiod() - 1) * (12 / period.frequency().periods_per_year());
    let date = format!("{:04}-{month:02}-01", period.year());
    if token != date {
        return Err(format!("row {} expected {date}, got {token}", offset + 1).into());
    }
    Ok(())
}

/// Read a named observation column. Optional dates are ISO first-of-period
/// dates. Missing cells retain their time slots as NaNs.
pub fn read_column(
    path: impl AsRef<Path>,
    column: &str,
    date: Option<&str>,
    start: Period,
) -> Result<Vec<f64>> {
    let path = path.as_ref();
    let mut y = Vec::new();
    match path.extension().and_then(|x| x.to_str()) {
        Some("csv") => {
            let mut csv = csv::ReaderBuilder::new()
                .trim(csv::Trim::All)
                .from_path(path)?;
            let headers = csv.headers()?;
            let index = |name: &str| -> Result<usize> {
                let mut positions = headers.iter().enumerate().filter(|(_, h)| *h == name);
                let i = positions
                    .next()
                    .ok_or_else(|| format!("missing column {name}"))?
                    .0;
                if positions.next().is_some() {
                    return Err(format!("ambiguous column {name}").into());
                }
                Ok(i)
            };
            let value = index(column)?;
            let date = date.map(index).transpose()?;
            for row in csv.records() {
                let row = row?;
                if let Some(i) = date {
                    check_date(start, y.len(), &row[i])?;
                }
                y.push(number(&row[value])?);
            }
        }
        Some("json") => {
            let doc: Value = serde_json::from_reader(fs::File::open(path)?)?;
            for row in doc.as_array().ok_or("expected a JSON array of records")? {
                if let Some(name) = date {
                    check_date(
                        start,
                        y.len(),
                        row[name].as_str().ok_or("expected ISO date")?,
                    )?;
                }
                y.push(
                    match row
                        .get(column)
                        .ok_or_else(|| format!("missing JSON field {column}"))?
                    {
                        Value::Null => f64::NAN,
                        Value::String(s) => number(s)?,
                        v => v.as_f64().ok_or("expected a number or null")?,
                    },
                );
            }
        }
        _ => return Err("expected .csv or .json".into()),
    }
    if !y.iter().any(|x| x.is_finite()) {
        return Err("no observed values".into());
    }
    Ok(y)
}

/// Fill bounded gaps without changing the calendar. Intended for retrospective STL.
pub fn interpolate(x: &mut [f64]) -> Result<()> {
    if x.is_empty()
        || !x[0].is_finite()
        || !x[x.len() - 1].is_finite()
        || x.iter().any(|v| v.is_infinite())
    {
        return Err("interpolation requires finite endpoints and no infinities".into());
    }
    let mut last = 0;
    for i in 1..x.len() {
        if x[i].is_nan() {
            continue;
        }
        for k in last + 1..i {
            let t = (k - last) as f64 / (i - last) as f64;
            x[k] = (1. - t) * x[last] + t * x[i];
        }
        last = i;
    }
    Ok(())
}
