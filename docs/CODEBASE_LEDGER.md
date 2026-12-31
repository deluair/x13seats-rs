# Codebase ledger

## Verified 2026-12-30

| Module | Responsibility and invariant |
|---|---|
| `crates/x13seats-core/src/lib.rs` | Plan assembles automatic regARIMA, AO/LS/TC and the decomposition via x13 0.1.0. QS uses total centered energy as the common autocorrelation denominator. |
| `holiday.rs` | Gregorian event-day fractions, observed-season centering, inclusive forecast coverage and rejection of unidentifiable effects. |
| `stability.rs` | Annual shifts preserve period alignment. Revision sign is final minus vintage. Callbacks may receive earlier vintages before a later fit fails. |
| `crates/x13seats-cli/src/main.rs` | Whitespace-delimited observations, CSV results and separate stderr diagnostics. |
| `benchmarks/` | Rust and C time in process. Python verifies all QS values and tails before writing [results](../benchmarks/results.json). |

### Local receipts

- `scripts/verify.sh` passed formatting, warning-free Clippy, release tests, native builds, parity, benchmark regeneration and workflow exclusion.
- Four integration tests in `crates/x13seats-core/tests/adjustment.rs` cover monthly and quarterly reconstruction, the May 1951 AO on the monthly input, M1–M11 availability, CNY centering, QS against scalar moments and vintage comparisons against direct fits.
- [AirPassengers source](https://raw.githubusercontent.com/wch/r-source/trunk/src/library/datasets/data/AirPassengers.R) supplies monthly totals from January 1949 through December 1960. Quarterly observations sum consecutive triples. Lunar month starts follow the Hong Kong Observatory calendars for [2023](https://www.hko.gov.hk/en/gts/time/calendar/pdf/files/2023e.pdf) and [2024](https://www.hko.gov.hk/en/gts/time/calendar/pdf/files/2024e.pdf).
- QS parity covers 16 distinct windows repeated across 8,192 rows. Full adjustment timings are Rust-only. The monthly residual spectral warning is retained. Independent full-series Census parity remains unverified.
