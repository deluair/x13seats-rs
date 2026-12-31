use std::{hint::black_box, time::Instant};
use x13seats_core::{Frequency, Method, Period, Plan, Series, qs};

fn main() {
    let x: Vec<f64> = include_str!("air.csv")
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    if std::env::args().nth(1).as_deref() == Some("fit") {
        let input = Series::new(Period::monthly(1949, 1).unwrap(), &x);
        for method in [Method::X11, Method::Seats] {
            let plan = Plan::new(method);
            for i in 0..12 {
                let t = Instant::now();
                let fit = black_box(plan.fit(black_box(input)).unwrap());
                let ns = t.elapsed().as_nanos();
                if i >= 3 {
                    println!(
                        "{method:?} {ns} {:.17e}",
                        fit.seasonally_adjusted().values().iter().sum::<f64>()
                    );
                }
            }
        }
        return;
    }
    let dx: Vec<_> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let rows: Vec<_> = dx
        .windows(128)
        .map(|w| <[f64; 128]>::try_from(w).unwrap())
        .cycle()
        .take(8192)
        .collect();
    let mut output = vec![(0., 0.); rows.len()];
    for r in 0..12 {
        let t = Instant::now();
        for (y, w) in output.iter_mut().zip(black_box(&rows)) {
            let q = qs(w, Frequency::Monthly).unwrap();
            *y = (q.statistic, q.p_value);
        }
        black_box(&output);
        let ns = t.elapsed().as_nanos();
        if r >= 3 {
            println!("{ns}");
        }
    }
    for (q, p) in output {
        println!("{q:.17e} {p:.17e}");
    }
}
