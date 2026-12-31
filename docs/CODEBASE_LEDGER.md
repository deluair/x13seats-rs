# Codebase ledger

## Verified 2026-12-30

| Path | Responsibility and invariant |
|---|---|
| `crates/x13seats-core/src/lib.rs` | Plan assembles x13 0.1.0 Automdl or fixed airline orders, automatic transformation, AO/LS/TC and X-11 or SEATS. Missing cells stay aligned. Forecast coverage is one or three years respectively. QS uses total centered energy for both lags. |
| `holiday.rs` | Inclusive Gregorian windows. ICU4X Chinese New Year and Umm al-Qura Ramadan are optional conventions. Forecasts use seasonal means from the sample. Reject duplicate kinds, insufficient coverage, absent within-season variation and rank-deficient observed holiday blocks. |
| `input.rs` | Named CSV and JSON columns. Optional ISO first-of-period validation fails on gaps, duplicates or reordering. Opt-in interpolation only fills interior gaps. |
| `stl.rs` | Local linear STL. Seasonal extrapolation extends both ends one cycle. Symmetric kernels share coefficients only in full unweighted windows. The short-period low-pass convolution combines both moving averages and the three-point smoother. Robust steps recompute local weights. |
| `inference.rs` | Minimum-norm SVD regression. Rank threshold is machine epsilon × max(rows, columns) × largest singular value. Degrees of freedom use rank. CR2/CR3 apply adjustments through the smaller cluster Gram matrix. Reject singular cluster leverage. |
| `stability.rs` | Annual shifts preserve period alignment. Revisions are final minus vintage. Callbacks can receive earlier vintages before a later fit fails. |
| `crates/x13seats-cli/src/main.rs` | CSV to stdout. Model diagnostics and warnings to stderr. The means command estimates seasonal indicator regressions independently of ARIMA. |
| `benchmarks/` | Rust and C consume identical little-endian binary64 panels. Each engine times fitting internally. The previous repeated QS windows have been replaced by full STL decompositions. AirPassengers remains the integration fixture. |

### Evidence

- [Input manifest](../data/MANIFEST.md) identifies the rolling source URLs, snapshots, units and SHA-256 checks. FEDFUNDS matched the FRED CSV. Every industry return matched the October 2026 CRSP value-weighted table after unit conversion.
- [Recorded measurements](../benchmarks/results.json) retain raw runtimes, environment, hashes, output sums, absolute errors and separate Rust adjustment costs. The README tables are generated from that file. Use `scripts/verify.sh --record` for a deliberate refresh. The default run checks the recorded tables and recomputes parity.
- The release integration suite covers monthly and quarterly reconstruction, May 1951 AO, X-11 quality measures, calendar centering, QS scalar moments and vintage alignment. [AirPassengers](https://raw.githubusercontent.com/wch/r-source/trunk/src/library/datasets/data/AirPassengers.R) spans January 1949 to December 1960. Quarterly totals sum consecutive triples.
- Automatic Chinese New Year dates agreed with the [2023](https://www.hko.gov.hk/en/gts/time/calendar/pdf/files/2023e.pdf) and [2024](https://www.hko.gov.hk/en/gts/time/calendar/pdf/files/2024e.pdf) Hong Kong Observatory fixture. With June 1952 withheld, both airline fits returned a finite adjusted value with both automatic holiday kinds enabled. Spectral warnings remained visible.
- Independent statsmodels checks cover all panel components, monthly robust components and weights, seasonal indicator estimates, HC0–HC3, Bartlett HAC and CRV1. The annual clusters give diagonal within-year leverage for seasonal indicators. A separate aliased lag design compares CRV2/CRV3 against direct cluster eigendecomposition and NumPy's pseudoinverse. Bootstrap validation checks finite positive standard errors only.
- Manual STL comparisons included quarterly averages of monthly FEDFUNDS, two-cycle inputs, incomplete years and alternative odd seasonal spans. CSV and JSON produced identical robust monthly output. With one FEDFUNDS value set to JSON null, STL rejected the gap by default and accepted explicit interpolation. Removing a dated row triggered a calendar error. Both fixed airline fits estimated the gap and reported increased deviance.

### Open limits, 2026-12-30

- **High for equivalence claims.** The [engine coverage guide](https://docs.rs/x13/0.1.0/x13/guide/coverage/index.html) describes Automdl defaults and supported orders. No standalone TRAMO search or independent EViews/Census full-fit parity run. The holiday SVD check does not change the engine's internal GLS solver. Robust OLS standard errors do not apply to regARIMA likelihood coefficients.
- **Model dependent.** SEATS rejected the full 869-month FEDFUNDS span (780 maximum) and the latest 360 months (inadmissible canonical decomposition). The final 720 months fit both methods with flow calendar terms disabled. X-11 warned of no original seasonal spectral peaks. No automatic fallback or truncation.
- **Benchmark scope.** Rscript was absent on this host. The cross-language workload is unweighted STL in trading-session order. It is neither a weekday model nor a speed comparison for automatic SARIMA selection.
