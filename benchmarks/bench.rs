use std::{
    hint::black_box,
    io::{self, Read, Write},
    time::Instant,
};
use x13seats_core::{Covariance, Method, Period, Plan, Result, Series, Stl, read_column, regress};

fn adjustments() -> Result<()> {
    let start = Period::monthly(1954, 7)?;
    let x = read_column(
        "data/FEDFUNDS.csv",
        "FEDFUNDS",
        Some("observation_date"),
        start,
    )?;
    if std::env::args().nth(1).as_deref() == Some("rank") {
        let intercept = vec![1.; x.len() - 1];
        let lag = &x[..x.len() - 1];
        let years: Vec<_> = (1..x.len())
            .map(|i| start.shift(i as i64).unwrap().year())
            .collect();
        for method in [Covariance::Crv2(&years), Covariance::Crv3(&years)] {
            let fit = regress(&x[1..], &[&intercept, lag, lag], method)?;
            println!(
                "{} {} {} {} {} {} {}",
                fit.rank,
                fit.beta[0],
                fit.beta[1],
                fit.beta[2],
                fit.covariance[(0, 0)],
                fit.covariance[(0, 1)],
                fit.covariance[(1, 1)]
            );
        }
        return Ok(());
    }
    for method in [Method::X11, Method::Seats] {
        let mut plan = Plan::new(method);
        plan.trading_days = false;
        plan.easter_days = None;
        let series = Series::new(start.shift(149)?, &x[149..]);
        for i in 0..11 {
            let t = Instant::now();
            let fit = black_box(plan.fit(black_box(series))?);
            let ns = t.elapsed().as_nanos();
            if i >= 2 {
                println!(
                    "{method:?} {ns} {:.17e} {} {} {} {}",
                    fit.seasonally_adjusted().values().iter().sum::<f64>(),
                    fit.outliers().len(),
                    fit.warnings().len(),
                    fit.seasonally_adjusted().values().last().unwrap(),
                    fit.diagnostics()
                        .x11()
                        .and_then(|d| d.quality().ok())
                        .map_or_else(|| "NA".to_owned(), |q| q.q().to_string())
                );
            }
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    if matches!(std::env::args().nth(1).as_deref(), Some("fit" | "rank")) {
        return adjustments();
    }
    let mut raw = Vec::new();
    io::stdin().read_to_end(&mut raw)?;
    let x: Vec<f64> = raw
        .as_chunks::<8>()
        .0
        .iter()
        .map(|v| f64::from_le_bytes(*v))
        .collect();
    let n = 6748;
    assert_eq!(raw.len(), 49 * n * 8);
    let stl = Stl::new(5, false);
    let mut out = io::BufWriter::new(io::stdout().lock());
    for i in 0..11 {
        let start = Instant::now();
        let fits = black_box(
            black_box(&x)
                .chunks_exact(n)
                .map(|series| stl.fit(series))
                .collect::<Result<Vec<_>>>()?,
        );
        let elapsed = start.elapsed().as_nanos() as u64;
        if i >= 2 {
            out.write_all(&elapsed.to_le_bytes())?;
        }
        if i == 10 {
            for fit in fits {
                for component in [fit.seasonal, fit.trend, fit.remainder] {
                    for value in component {
                        out.write_all(&value.to_le_bytes())?;
                    }
                }
            }
        }
    }
    out.flush()?;
    Ok(())
}
