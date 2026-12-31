# x13seats-rs

Seasonally adjust monthly and quarterly series in Rust with regARIMA plus X-11 or SEATS, or use additive STL for equally spaced observations. Inspect diagnostics, compare overlapping spans and measure revisions as new observations arrive. The library runs in process without a Fortran runtime.

## Run

```sh
cargo build --release --locked --bin x13seats
target/release/x13seats stl 12 1954 7 --robust --input data/FEDFUNDS.csv FEDFUNDS --date observation_date
target/release/x13seats means 12 1954 7 --se hac:12 --input data/FEDFUNDS.csv FEDFUNDS --date observation_date
target/release/x13seats x11 12 1949 1 < benchmarks/air.csv
target/release/x13seats seats 12 1949 1 --airline < benchmarks/air.csv
target/release/x13seats x11 12 1949 1 spans 9 4 < benchmarks/air.csv
target/release/x13seats x11 12 1949 1 history 132 12 < benchmarks/air.csv
```

Arguments after the method are frequency (12 or 4), start year and one-based month or quarter. Output is CSV on stdout with diagnostics on stderr. Supply whitespace-delimited numbers on stdin or use `--input FILE COLUMN` with a headered CSV or a JSON array of records. For example, the first FEDFUNDS record is `{"observation_date":"1954-07-01","FEDFUNDS":0.80}`. Use `--date COLUMN` to require consecutive ISO first-of-period dates. Otherwise row order defines time.

Empty CSV cells, `NA`, `N/A`, `.`, `NaN` and JSON nulls retain their time slots. X-11 and SEATS estimate gaps using missing-value regressors. Every season needs observed data. STL requires complete data unless `--interpolate` is supplied for bounded linear interpolation. Interpolation uses future values. The means regression requires complete data. Infinity is invalid.

```rust
use x13seats_core::{Method, Period, Plan, Result, Series, Stl, read_column};

fn main() -> Result<()> {
    let start = Period::monthly(1954, 7)?;
    let y = read_column("data/FEDFUNDS.csv", "FEDFUNDS", Some("observation_date"), start)?;
    let components = Stl::new(12, true).fit(&y)?;
    let mut plan = Plan::new(Method::X11);
    plan.trading_days = false;
    plan.easter_days = None;
    let fit = plan.fit(Series::new(start, &y))?;
    println!("{:?} {:?}", components.trend.last(), fit.warnings());
    Ok(())
}
```

## Empirical results

[Input manifest and source checks](data/MANIFEST.md) · [Raw timings, host, checksums and numerical comparisons](benchmarks/results.json)

The [Federal Reserve's monthly effective federal funds rate](https://fred.stlouisfed.org/series/FEDFUNDS) is an average of daily rates. The STL figures use July 1954 through November 2026. X-11 and SEATS use December 1966 through November 2026 with automatic orders, transformation and outlier detection, omitting flow calendar effects. X-11 warned that the original series lacked seasonal spectral peaks. The last SEATS adjustment equals the reported rate. These fits illustrate the effect of the method and sample choice. They do not establish a seasonal pattern in policy rates.

<!-- measurements -->
| FEDFUNDS, monthly | Result |
|---|---:|
| Mean of 869 observations | 4.592232% |
| Minimum, first reached 2020-04 | 0.05% |
| Maximum, first reached 1981-06 | 19.10% |
| Observed, 2026-11 | 3.88% |
| Robust STL adjusted, 2026-11 | 3.592941% |

| Rust, last 720 months | Median ms | Outliers | Warnings | Last adjusted rate | Q |
|---|---:|---:|---:|---:|---:|
| X-11 | 1812.937083 | 25 | 1 | 3.883379% | 0.618194 |
| SEATS | 1773.042667 | 25 | 0 | 3.880000% | n/a |

| Full STL panel | Median ms | Time / Rust | Max absolute error vs Rust | Max component sum error |
|---|---:|---:|---:|---:|
| Rust | 3.512667 | 1.00× | 0 | 0 |
| Clang C | 4.463000 | 1.27× | 6.765e-15 | 3.075e-14 |
| Python statsmodels | 451.839500 | 128.63× | 7.161e-15 | 1.626e-13 |
<!-- /measurements -->

The speed ratios cover **one full nonrobust STL decomposition per industry**, using all 49 [value-weighted industry portfolios](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_49_ind_port.html) across 6,748 trading sessions. The 330,652 inputs are decimal returns. A five-session period measures an observation cycle. Exchange holidays interrupt weekday alignment. No series is tiled or resampled.

Each implementation uses local linear fits at every point, seasonal/trend/low-pass spans of 7/11/7 and five inner iterations. The single-threaded timings include fitting and allocating outputs, with input parsing, process launch and serialization outside the clock. Medians use nine runs after two warmups on the same Apple M5 Max. Rust uses release LTO and native CPU targeting. C uses Clang `-O3 -mcpu=native`. Python calls compiled [statsmodels STL](https://www.statsmodels.org/stable/generated/statsmodels.tsa.seasonal.STL.html). Rscript was absent from PATH.

The comparison checks every seasonal, trend and remainder value, their component sums and reconstruction at absolute tolerance `1e-10`. A separate untimed FEDFUNDS comparison checks robust STL, including the final bisquare weights. X-11 and SEATS timings are Rust only. No EViews, Census or standalone TRAMO equivalence is claimed.

## Methods and limits

- **STL** alternates detrending, smoothing each seasonal subseries with a one-cycle extension at each end, low-pass filtering and trend estimation. The low-pass filter applies two period-length averages, a three-point average and LOESS. Use `--seasonal N` for an odd span of at least three. `--robust` uses two inner iterations and 15 rounds of bisquare reweighting. The Rust API also accepts custom trend and low-pass spans and iteration counts. At least two complete cycles are required.
- **RegARIMA** uses the pinned [x13 engine](https://docs.rs/x13/0.1.0/x13/guide/coverage/index.html) for Automdl, identity/log selection, iterative forward and backward selection of additive outliers, level shifts and temporary changes, and model-based coefficient standard errors. `--airline` fixes orders at (0,1,1)(0,1,1). Model selection follows X-13 defaults. There is no separate TRAMO order search.
- **Calendar effects** default to six weekday contrasts, leap-year treatment and eight-day Easter. `--no-calendar` disables these. Add `--ramadan auto` for the full Saudi Umm al-Qura month or `--cny auto` for day one of Chinese month one. These [ICU4X](https://docs.rs/icu_calendar/2.4.0/icu_calendar/) conventions cover 1900–2100 including forecasts. Local and future observance may differ. Replace `auto` with a file for local dates. Start with inclusive coverage years `YYYY,YYYY`, then one ordered, disjoint, inclusive `YYYYMMDD,YYYYMMDD` window per row, covering each year through the forecast horizon. Each window spans at most three calendar months. Event fractions are centered by season using the sample and extended with the same means. The observed holiday block must have full SVD rank. A holiday confined to one quarter every year cannot identify a quarterly effect.
- **X-11** runs the B/C/D cascade with Henderson trends and the engine's asymmetric endpoint corrections. Forecasts extend the series by one year. M1–M11, Q and Q excluding M2 appear where defined. **SEATS** uses canonical Wiener–Kolmogorov extraction with three years of forecasts. The engine caps SEATS at 780 observations. The latest 360 FEDFUNDS months with automatic orders and no calendar failed canonical decomposition. Unsupported or inadmissible fits return errors without silently changing models.
- **Inference** uses `means --se classical|hc0|hc1|hc2|hc3|hac:L|crv1|crv2|crv3|bootstrap` for a separate OLS regression of levels on seasonal indicators. HAC uses Bartlett weights through lag L. Calendar-year clusters use the CR1S finite-sample adjustment, identity-target CR2 or inverse cluster leverage with (G−1)/G scaling for CR3. The residual bootstrap uses 999 independent draws with seed 13 and assumes exchangeable errors. The library's `regress` accepts general columns, cluster IDs and bootstrap parameters. It returns the SVD minimum-norm solution, rank and covariance. Aliased effects lack separate identification. These corrections do not change regARIMA likelihood inference.
- **Diagnostics** include [QS](https://jdemetradocumentation.github.io/JDemetra-documentation/pages/theory/Tests_autocorrelation.html) on residuals and first differences of adjusted levels. `spans YEARS COUNT` compares annual shifts using max minus min across overlapping estimates. Seasonal ranges are omitted across incompatible transforms. `history INITIAL DEPTH` reports final minus vintage estimates for the last DEPTH observations of each prefix, using fixed source data.

## Local verification

Run `./scripts/verify.sh` with stable Rust, rustfmt, Clippy, Clang and Python with NumPy, SciPy and statsmodels. Set `PYTHON` to the interpreter path if needed. The script checks formatting, lint, release tests, input hashes, numerical parity and recorded table consistency. Use `./scripts/verify.sh --record` to replace the timing snapshot and regenerate the tables. No hosted CI.

MIT for repository code. See the [data manifest](data/MANIFEST.md) for data attribution.
