//! In-memory seasonal adjustment, residual seasonality and vintage analysis.
pub use x13::{self, Adjustment, Frequency, Period, Series};
use x13::{RegArimaSpec, Spec, regarima::*, x11};
mod holiday;
pub use holiday::*;
mod stability;
pub use stability::*;

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

#[derive(Clone, Copy, Debug)]
pub enum Method {
    X11,
    Seats,
}

/// Automatic orders, transformation and AO/LS/TC search. Holidays use
/// Gregorian observation windows, in the same order as the returned user terms.
#[derive(Clone, Debug)]
pub struct Plan {
    pub method: Method,
    pub trading_days: bool,
    pub easter_days: Option<u8>,
    pub holidays: Vec<Holiday>,
}
impl Plan {
    pub fn new(method: Method) -> Self {
        Self {
            method,
            trading_days: true,
            easter_days: Some(8),
            holidays: vec![],
        }
    }
    pub fn fit(&self, series: Series<'_>) -> Result<Adjustment> {
        if series.is_empty() || series.values().iter().any(|v| !v.is_finite()) {
            return Err("expected a nonempty series of finite observations".into());
        }
        series.periods()?;
        let mut reg = RegArimaSpec::automatic_model()
            .with_transform(TransformSelection::automatic())
            .with_outliers(OutlierSpec::new().with_types(OutlierTypes::ALL));
        let mut cal = CalendarSpec::new();
        if self.trading_days {
            cal = cal.with_basis(CalendarBasis::FlowTradingDay(FlowTradingDay::new(
                TradingDayContrast::SixCoefficient,
            )));
        }
        if let Some(days) = self.easter_days {
            cal = cal.with_easter(Easter::new(days)?);
        }
        if self.trading_days || self.easter_days.is_some() {
            reg = reg.with_calendar(cal);
        }
        let years = match self.method {
            Method::X11 => 1,
            Method::Seats => 3,
        };
        let mut cols = Vec::new();
        for (i, h) in self.holidays.iter().enumerate() {
            if self.holidays[..i].iter().any(|other| other.kind == h.kind) {
                return Err("duplicate holiday calendar".into());
            }
            cols.push(h.column(series.start(), series.len(), years)?);
        }
        if !cols.is_empty() {
            reg = reg.with_user_regressors(&cols);
        }
        let spec = match self.method {
            Method::X11 => Spec::x11_regarima(reg, x11::Options::new()),
            Method::Seats => Spec::seats(reg),
        };
        Ok(x13::adjust(series, &spec)?)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Qs {
    pub statistic: f64,
    pub p_value: f64,
}

/// Positive seasonal autocorrelations of demeaned stationary data.
/// Returns None for insufficient data, zero variance or nonfinite moments.
pub fn qs(x: &[f64], frequency: Frequency) -> Option<Qs> {
    let s = frequency.periods_per_year() as usize;
    if x.len() <= 2 * s {
        return None;
    }
    let n = x.len() as f64;
    // Independent lanes let LLVM vectorize without reassociating scalar sums.
    let (blocks, tail) = x.as_chunks::<8>();
    let mut sums = [0.; 8];
    for row in blocks {
        for j in 0..8 {
            sums[j] += row[j];
        }
    }
    let mean = (sums.iter().sum::<f64>() + tail.iter().sum::<f64>()) / n;
    let moment = |lag: usize| {
        let (a, rest) = x[lag..].as_chunks::<8>();
        let (b, _) = x.as_chunks::<8>();
        let mut acc = [0.; 8];
        for (u, v) in a.iter().zip(b) {
            for j in 0..8 {
                acc[j] += (u[j] - mean) * (v[j] - mean);
            }
        }
        let mut sum = acc.iter().sum::<f64>();
        for (u, v) in rest.iter().zip(&x[8 * a.len()..]) {
            sum += (u - mean) * (v - mean);
        }
        sum
    };
    let energy = moment(0);
    let a = moment(s);
    let b = moment(2 * s);
    if !energy.is_finite() || energy == 0. || x.iter().all(|v| *v == x[0]) {
        return None;
    }
    let statistic = if a < 0. {
        0.
    } else {
        n * (n + 2.)
            * ((a / energy).powi(2) / (n - s as f64)
                + (b.max(0.) / energy).powi(2) / (n - (2 * s) as f64))
    };
    Some(Qs {
        statistic,
        p_value: (-0.5 * statistic).exp(),
    })
}
