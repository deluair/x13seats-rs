use x13seats_core::*;

fn air() -> Vec<f64> {
    include_str!("../../../benchmarks/air.csv")
        .lines()
        .map(|x| x.parse().unwrap())
        .collect()
}

#[test]
fn monthly_and_quarterly_decompositions() -> Result<()> {
    let x = air();
    let q: Vec<f64> = x
        .as_chunks::<3>()
        .0
        .iter()
        .map(|row| row.iter().sum())
        .collect();
    for input in [
        Series::new(Period::monthly(1949, 1)?, &x),
        Series::new(Period::quarterly(1949, 1)?, &q),
    ] {
        for method in [Method::X11, Method::Seats] {
            let fit = Plan::new(method).fit(input)?;
            assert_eq!(fit.start(), input.start());
            assert_eq!(fit.seasonally_adjusted().len(), input.len());
            assert!(fit.model_selection().is_some());
            assert_eq!(fit.model().unwrap().transform(), x13::Transform::Log);
            assert!(fit.calendar_effects().is_some());
            for i in 0..input.len() {
                let sa = fit.seasonally_adjusted().values()[i];
                let reconstructed =
                    fit.trend_cycle().unwrap().values()[i] * fit.irregular().values()[i];
                assert!((sa / reconstructed - 1.).abs() < 1e-8);
            }
            if input.frequency() == Frequency::Monthly {
                assert!(
                    fit.outliers()
                        .iter()
                        .any(|o| o.period() == Period::monthly(1951, 5).unwrap()
                            && o.kind() == x13::regarima::OutlierType::Additive)
                );
                if matches!(method, Method::X11) {
                    let quality = fit.diagnostics().x11().unwrap().quality().unwrap();
                    let e = quality.seasonal_evolution().unwrap();
                    for value in [
                        quality.m1(),
                        quality.m2(),
                        quality.m3(),
                        quality.m4(),
                        quality.m5(),
                        quality.m6().unwrap(),
                        quality.m7(),
                        e.m8(),
                        e.m9(),
                        e.m10(),
                        e.m11(),
                        quality.q(),
                    ] {
                        assert!((0.0..=3.0).contains(&value));
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn cny_windows_and_coverage() -> Result<()> {
    // Hong Kong Observatory, first day of lunar month 1, 2023 and 2024.
    let mut h = Holiday {
        kind: Kind::ChineseNewYear,
        years: (2023, 2024),
        windows: vec![(20230122, 20230122), (20240210, 20240210)],
    };
    let start = Period::monthly(2023, 1)?;
    let c = h.column(start, 24, 0)?;
    assert_eq!(&c.values()[..2], &[0.5, -0.5]);
    assert_eq!(&c.values()[12..14], &[-0.5, 0.5]);
    assert!(h.column(start, 24, 1).is_err());
    assert!(h.column(Period::quarterly(2023, 1)?, 8, 0).is_err());
    h.windows[1].1 = 20240230;
    assert!(h.column(start, 24, 0).is_err());
    Ok(())
}

#[test]
fn qs_matches_scalar_over_incomplete_blocks() {
    let x = air();
    for f in [Frequency::Monthly, Frequency::Quarterly] {
        let s = f.periods_per_year() as usize;
        assert!(qs(&x[..2 * s], f).is_none());
        for n in 2 * s + 1..=x.len() {
            let y = &x[..n];
            let avg = y.iter().sum::<f64>() / n as f64;
            let cov = |k: usize| (k..n).map(|i| (y[i] - avg) * (y[i - k] - avg)).sum::<f64>();
            let q = if cov(s) < 0. {
                0.
            } else {
                (n * (n + 2)) as f64
                    * [s, 2 * s]
                        .iter()
                        .map(|&k| (cov(k).max(0.) / cov(0)).powi(2) / (n - k) as f64)
                        .sum::<f64>()
            };
            assert!((qs(y, f).unwrap().statistic - q).abs() < 1e-10);
        }
    }
}

#[test]
fn refits_use_only_available_observations() -> Result<()> {
    let x = air();
    let start = Period::monthly(1949, 1)?;
    let input = Series::new(start, &x);
    let plan = Plan::new(Method::X11);
    let (fits, spreads) = plan.sliding(input, 9, 4)?;
    assert_eq!(spreads[0].period, start.shift(12)?);
    assert_eq!(
        spreads[0].adjusted,
        (fits[0].adjusted[12] - fits[1].adjusted[0]).abs()
    );
    assert!(spreads[0].change.is_none());
    assert_eq!(spreads.last().unwrap().period, start.shift(131)?);
    let mut history = vec![];
    plan.history(input, 142, 2, |r| history.push(r))?;
    assert_eq!(history.len(), 4);
    let final_fit = plan.fit(input)?;
    for r in history {
        let end = if r.as_of == start.shift(141)? {
            142
        } else {
            143
        };
        let refit = plan.fit(Series::new(start, &x[..end]))?;
        let i = if r.period == r.as_of {
            end - 1
        } else {
            end - 2
        };
        assert_eq!(r.estimate, refit.seasonally_adjusted().values()[i]);
        assert_eq!(
            r.revision,
            final_fit.seasonally_adjusted().values()[i] - r.estimate
        );
    }
    Ok(())
}
