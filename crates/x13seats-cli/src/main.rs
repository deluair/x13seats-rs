use std::{
    env,
    io::{self, Read},
};
use x13seats_core::*;

fn holiday(kind: Kind, file: &str) -> Result<Holiday> {
    let data = std::fs::read_to_string(file)?;
    let mut rows = data.lines();
    let (a, b) = rows
        .next()
        .and_then(|s| s.split_once(','))
        .ok_or("missing calendar years")?;
    let mut windows = vec![];
    for row in rows {
        let (start, end) = row.split_once(',').ok_or("expected YYYYMMDD,YYYYMMDD")?;
        windows.push((start.parse()?, end.parse()?));
    }
    Ok(Holiday {
        kind,
        years: (a.parse()?, b.parse()?),
        windows,
    })
}
fn cell(v: Option<f64>) -> String {
    v.map(|x| x.to_string()).unwrap_or_default()
}

fn seasonal_means(series: Series<'_>, se: &str) -> Result<()> {
    use Covariance::*;
    let p = series.frequency().periods_per_year() as usize;
    let mut columns = vec![vec![0.; series.len()]; p];
    let mut years = Vec::with_capacity(series.len());
    for (i, t) in series.periods()?.enumerate() {
        columns[t.subperiod() as usize - 1][i] = 1.;
        years.push(t.year());
    }
    let estimator = match se {
        "classical" => Classical,
        "hc0" => Hc0,
        "hc1" => Hc1,
        "hc2" => Hc2,
        "hc3" => Hc3,
        "crv1" => Crv1(&years),
        "crv2" => Crv2(&years),
        "crv3" => Crv3(&years),
        "bootstrap" => Bootstrap {
            draws: 999,
            seed: 13,
        },
        _ => Hac(se
            .strip_prefix("hac:")
            .ok_or("unknown covariance estimator")?
            .parse()?),
    };
    let fit = regress(
        series.values(),
        &columns.iter().map(Vec::as_slice).collect::<Vec<_>>(),
        estimator,
    )?;
    if fit.rank != p {
        return Err("unobserved season".into());
    }
    println!("season,mean,standard_error");
    for i in 0..p {
        println!(
            "{},{},{}",
            i + 1,
            fit.beta[i],
            fit.covariance[(i, i)].sqrt()
        );
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let method = args.next().unwrap_or_default();
    let mut plan = Plan::new(match method.as_str() {
        "x11" | "stl" | "means" => Method::X11,
        "seats" => Method::Seats,
        _=>return Err("usage: x13seats x11|seats|stl|means 12|4 YEAR PERIOD [--input FILE COLUMN] [--date COLUMN] [method options]".into())
    });
    let freq = args.next().ok_or("missing frequency")?;
    let year = args.next().ok_or("missing year")?.parse()?;
    let sub = args.next().ok_or("missing period")?.parse()?;
    let start = match freq.as_str() {
        "12" => Period::monthly(year, sub)?,
        "4" => Period::quarterly(year, sub)?,
        _ => return Err("frequency must be 12 or 4".into()),
    };
    let mut op = None;
    let mut file = None;
    let mut date = None;
    let mut linear = false;
    let mut robust = false;
    let mut span = 7;
    let mut se = String::from("classical");
    while let Some(opt) = args.next() {
        match opt.as_str() {
            "--input" if file.is_none() => {
                file = Some((
                    args.next().ok_or("missing path")?,
                    args.next().ok_or("missing column")?,
                ))
            }
            "--date" => date = Some(args.next().ok_or("missing date column")?),
            "--robust" if method == "stl" => robust = true,
            "--interpolate" if method == "stl" => linear = true,
            "--seasonal" if method == "stl" => span = args.next().ok_or("missing span")?.parse()?,
            "--se" if method == "means" => se = args.next().ok_or("missing estimator")?,
            _ if method == "stl" || method == "means" => {
                return Err(format!("invalid {method} option {opt}").into());
            }
            "--airline" => plan.airline = true,
            "--no-calendar" => {
                plan.trading_days = false;
                plan.easter_days = None;
            }
            "--ramadan" | "--cny" => {
                let kind = if opt == "--ramadan" {
                    Kind::Ramadan
                } else {
                    Kind::ChineseNewYear
                };
                let source = args.next().ok_or("missing calendar path or auto")?;
                if source == "auto" {
                    plan.automatic_holidays.push(kind);
                } else {
                    plan.holidays.push(holiday(kind, &source)?);
                }
            }
            "history" | "spans" if op.is_none() => {
                op = Some((
                    opt,
                    args.next().ok_or("missing length")?.parse()?,
                    args.next().ok_or("missing count")?.parse()?,
                ))
            }
            _ => return Err(format!("invalid option {opt}").into()),
        }
    }
    let mut x = if let Some((path, column)) = file {
        read_column(path, &column, date.as_deref(), start)?
    } else {
        if date.is_some() {
            return Err("--date requires --input".into());
        }
        let mut data = String::new();
        io::stdin().read_to_string(&mut data)?;
        data.split_whitespace()
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?
    };
    let gaps = x.iter().filter(|v| v.is_nan()).count();
    if gaps > 0 {
        eprintln!("missing observations {gaps}");
    }
    if linear {
        interpolate(&mut x)?;
    }
    let series = Series::new(start, &x);
    if method == "means" {
        return seasonal_means(series, &se);
    }
    if method == "stl" {
        let mut stl = Stl::new(series.frequency().periods_per_year() as usize, robust);
        stl.seasonal = span;
        let fit = stl.fit(&x)?;
        let periods = series.periods()?;
        println!("period,adjusted,seasonal,trend,irregular,weight");
        for (i, p) in periods.enumerate() {
            println!(
                "{p},{},{},{},{},{}",
                x[i] - fit.seasonal[i],
                fit.seasonal[i],
                fit.trend[i],
                fit.remainder[i],
                fit.weights[i]
            );
        }
        return Ok(());
    }
    if let Some((action, a, b)) = op {
        if action == "history" {
            println!("as_of,period,estimate,final,revision");
            return plan.history(series, a, b, |r| {
                println!(
                    "{},{},{},{},{}",
                    r.as_of, r.period, r.estimate, r.final_estimate, r.revision
                )
            });
        }
        let (fits, spreads) = plan.sliding(series, a, b)?;
        for f in fits {
            for w in f.warnings {
                eprintln!("{} {w:?}", f.start);
            }
        }
        println!("period,count,adjusted_range,seasonal_range,change_range");
        for r in spreads {
            println!(
                "{},{},{},{},{}",
                r.period,
                r.count,
                r.adjusted,
                cell(r.seasonal),
                cell(r.change)
            );
        }
        return Ok(());
    }
    let fit = plan.fit(series)?;
    for w in fit.warnings() {
        eprintln!("{w:?}");
    }
    if let Some(m) = fit.model() {
        eprintln!("model {:?} {:?}", m.model(), m.transform());
        eprintln!(
            "log likelihood {} {:?} {:?}",
            cell(m.log_likelihood()),
            m.information_criteria(),
            m.convergence()
        );
        for c in m.regression_coefficients() {
            eprintln!(
                "{} {} se {}",
                c.name(),
                c.estimate(),
                cell(c.standard_error())
            );
        }
        eprintln!("residual QS {:?}", qs(m.residuals(), series.frequency()));
    }
    if let Some(diag) = fit.diagnostics().x11() {
        match diag.quality() {
            Ok(q) => {
                let e = q.seasonal_evolution();
                let m = [
                    Some(q.m1()),
                    Some(q.m2()),
                    Some(q.m3()),
                    Some(q.m4()),
                    Some(q.m5()),
                    q.m6(),
                    Some(q.m7()),
                    e.map(|x| x.m8()),
                    e.map(|x| x.m9()),
                    e.map(|x| x.m10()),
                    e.map(|x| x.m11()),
                ];
                for (i, v) in m.iter().enumerate() {
                    eprintln!(
                        "M{} {}",
                        i + 1,
                        v.map_or_else(|| "NA".to_owned(), |x| x.to_string())
                    );
                }
                eprintln!("Q {} Q_without_M2 {}", q.q(), q.q_without_m2());
            }
            Err(reason) => eprintln!("quality unavailable {reason:?}"),
        }
    }
    let sa = fit.seasonally_adjusted().values();
    let diff = sa.windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>();
    eprintln!("SA difference QS {:?}", qs(&diff, series.frequency()));
    println!("period,adjusted,seasonal,trend,irregular");
    for (i, p) in series.periods()?.enumerate() {
        println!(
            "{p},{},{},{},{}",
            sa[i],
            cell(fit.seasonal().map(|s| s.values()[i])),
            cell(fit.trend_cycle().map(|s| s.values()[i])),
            fit.irregular().values()[i]
        );
    }
    Ok(())
}
