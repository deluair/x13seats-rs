# Input snapshots

Verified 2026-12-30. Counts exclude headers and include the date column. The staged files came from `/tmp/sota-data/`. All dates are unique and increasing. Neither panel has missing observations in the supplied rows.

| Committed file | Rows × columns | First and last observation | SHA-256 of committed bytes |
|---|---:|---|---|
| FEDFUNDS.csv | 869 × 2 | 1954-07-01 to 2026-11-01 | `7e5e2231b51b81124cf04ec3b8bb9c0fa789fa61a18d0de72560683ab8c02849` |
| ff49_daily_2000_2026.csv.gz | 6,748 × 50 | 2000-01-03 to 2026-10-30 | `7669d89f280866be3adf11494b3d513ef830010a17d441eb26cf6433fa458817` |

## Federal funds effective rate

Board of Governors, H.15, [FRED FEDFUNDS](https://fred.stlouisfed.org/series/FEDFUNDS), monthly averages of daily figures in percent, seasonally unadjusted. The December 1, 2026 release ends in November 2026. The staged CSV matched the [FRED download](https://fred.stlouisfed.org/graph/fredgraph.csv?id=FEDFUNDS) byte for byte. The download URL rolls forward.

## Industry portfolio returns

Kenneth R. French Data Library, [49 Industry Portfolios](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_49_ind_port.html), October 2026 CRSP database. [Daily archive](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/49_Industry_Portfolios_daily_CSV.zip) SHA-256 `40f34cf571d1f6ae4aed9474ef4445adfdd06a34f6bd826b5830853d50d68353`. Source data copyright Eugene F. Fama and Kenneth R. French. The repository's software license covers code only.

Compared the first (value-weighted) daily table from 2000 onward to the staged CSV. Dates, industry names and all 330,652 returns matched after dividing source percentages by 100 using decimal arithmetic. Neither source missing code (−99.99, −999) occurs in this slice. The staged CSV uses YYYYMMDD and eight decimal places. Its SHA-256 before `gzip -n -9` was `b33bf9a4eca813beae2462d85c132370d05588fb1cd495fec8c0e0e8a5021951`.
