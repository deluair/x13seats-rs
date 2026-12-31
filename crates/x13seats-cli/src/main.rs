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

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let mut plan=Plan::new(match args.next().as_deref(){
        Some("x11")=>Method::X11,Some("seats")=>Method::Seats,
        _=>return Err("usage: x13seats x11|seats 12|4 YEAR PERIOD [--no-calendar] [--ramadan FILE] [--cny FILE] [history INITIAL DEPTH | spans YEARS COUNT] < values".into())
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
    while let Some(opt) = args.next() {
        match opt.as_str() {
            "--no-calendar" => {
                plan.trading_days = false;
                plan.easter_days = None;
            }
            "--ramadan" | "--cny" => plan.holidays.push(holiday(
                if opt == "--ramadan" {
                    Kind::Ramadan
                } else {
                    Kind::ChineseNewYear
                },
                &args.next().ok_or("missing calendar path")?,
            )?),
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
    let mut data = String::new();
    io::stdin().read_to_string(&mut data)?;
    let x = data
        .split_whitespace()
        .map(str::parse::<f64>)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let series = Series::new(start, &x);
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
        for c in m.regression_coefficients() {
            eprintln!("{} {}", c.name(), c.estimate());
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
