# x13seats-rs

Monthly and quarterly seasonal adjustment in Rust. Fit observations in memory, inspect model diagnostics, and measure how seasonal adjustments change as observations arrive. No Fortran runtime, temporary specification files or subprocesses in the library.

## Run

Build with stable Rust. Supply one finite observation per line in chronological order, without a header. Arguments after the method are frequency, start year and one-based month or quarter. CSV goes to stdout and diagnostics to stderr.

```sh
cargo build --release --bin x13seats
target/release/x13seats x11 12 1949 1 < benchmarks/air.csv
target/release/x13seats seats 12 1949 1 < benchmarks/air.csv
target/release/x13seats x11 12 1949 1 spans 9 4 < benchmarks/air.csv
target/release/x13seats x11 12 1949 1 history 132 12 < benchmarks/air.csv
```

Use `cargo add x13seats-core --git https://github.com/deluair/x13seats-rs` in a Rust project.

```rust
use x13seats_core::{Method, Period, Plan, Result, Series};

fn adjusted(values: &[f64]) -> Result<Vec<f64>> {
    let input = Series::new(Period::monthly(1949, 1)?, values);
    let fit = Plan::new(Method::Seats).fit(input)?;
    for warning in fit.warnings() {
        eprintln!("{warning:?}");
    }
    Ok(fit.seasonally_adjusted().values().to_vec())
}
```

## Statistical specification

The pinned [x13 engine](https://docs.rs/x13/0.1.0/x13/) supplies regARIMA, automatic outlier search, X-11, SEATS and quality measures. The workspace adds calendar windows, a reusable fitting plan, QS, sliding spans and revision analysis. The core re-exports `x13` for explicit models and filter choices.

- **Preprocessing.** Fit `g(y) = Xβ + z` with seasonal ARIMA errors `z`. Select orders and identity or log transform automatically. The default flow calendar includes six weekday contrasts, leap-year treatment and an eight-day Easter window. These terms are requested explicitly. Use `--no-calendar` to omit them.
- **Interventions.** The engine applies X-13's forward testing and backward deletion procedure for additive outliers, level shifts and temporary changes. At offset k from the event, the regressors are a pulse at zero, a step for k ≥ 0 and a geometric decay for k ≥ 0. This is the X-13 variant of joint outlier and model estimation.
- **Decomposition.** X-11 uses seasonal moving averages and Henderson trend filters with asymmetric endpoint weights. Its quality report includes M1–M11, Q and Q excluding M2 where defined. SEATS derives canonical component spectra and applies Wiener–Kolmogorov filters using Burman–Wilson recursions. The ideal gain for a component is its spectrum divided by the aggregate spectrum.
- **[QS](https://jdemetradocumentation.github.io/JDemetra-documentation/pages/theory/Tests_autocorrelation.html).** For demeaned stationary observations and period s, compute `n(n+2) Σ max(0,r[k])²/(n-k)` at k = s and 2s, returning zero if r[s] is negative. The two-degree chi-square upper tail is `exp(-QS/2)`. The CLI tests model residuals and first differences of adjusted levels. Insufficient length or zero variance gives no statistic.
- **Stability.** `spans 9 4` refits four nine-year windows shifted a year at a time. It reports max minus min across overlapping estimates for adjusted levels, seasonal components and first differences. Seasonal ranges are blank across incompatible transforms. `history 132 12` refits each prefix starting at 132 observations and reports full-sample minus vintage estimates for its last 12 periods. These revisions isolate extension and re-estimation effects with fixed source observations.

### Local holidays

Pass `--ramadan FILE` and/or `--cny FILE`. Each file starts with inclusive coverage years as `YYYY,YYYY`, followed by one inclusive Gregorian window per row as `YYYYMMDD,YYYYMMDD`. Supply ordered, disjoint windows covering every year through the forecast extension (one year for X-11, three for SEATS). Include events crossing the sample boundary. The caller determines local observance dates and the economic exposure window.

Each event contributes its fraction of days in each period. The column is centered separately by month or quarter using the observed span, including when projecting into forecasts. A holiday confined to the same quarter every year has no separately identifiable quarterly effect and is rejected.

## Performance

[Recorded results and checksums](benchmarks/results.json) on Apple M5 Max, rustc 1.98.1 and Apple Clang 21.0.0. Each median uses nine timed calls after three warmups. Input preparation, process launch and output formatting are excluded.

| QS and survival probability, 8,192 rows × 128 differences | Median (ms) | Time / Rust |
|---|---:|---:|
| Rust, release LTO | 0.501167 | 1.00× |
| Clang -O3, contraction disabled | 1.086000 | 2.17× |
| NumPy 2.6.0 and SciPy 1.18.1 | 0.987208 | 1.97× |

The workload repeats 16 overlapping windows of first differences from [R AirPassengers](https://raw.githubusercontent.com/wch/r-source/trunk/src/library/datasets/data/AirPassengers.R) 512 times. Rust uses eight independent accumulation lanes without heap allocation in QS. All three implementations agree exactly on every QS value. Survival probabilities are checked to relative tolerance 1e-12.

For one complete 144-month series, Rust median fit times were **9.723042 ms** for X-11 and **9.736709 ms** for SEATS, including automatic preprocessing. The cross-language speed ratios apply only to QS.

Run `scripts/verify.sh` with Cargo, rustfmt, Clippy, Clang, Git and uv to regenerate the measurements locally. No hosted workflows.

## Limits

The automatic plan requires consecutive finite observations. SEATS can reject unsupported model orders or inadmissible decompositions. Inspect warnings before using results. Both monthly examples flag residual seasonal spectral peaks. The tests check component identities, outlier detection, calendars, QS and vintage alignment. They do not establish full equivalence to Census X-13 or TRAMO-SEATS across production series.

MIT license. The [x13 dependency](https://github.com/waingro95/x13-rs) is independently maintained and dual-licensed under MIT or Apache-2.0.
