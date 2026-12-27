//! F(1, df) upper tail through the regularized incomplete beta function.

fn log_gamma(mut x: f64) -> f64 {
    let mut correction = 0.0;
    while x < 8.0 {
        correction -= x.ln();
        x += 1.0;
    }
    let t = x.recip();
    let remainder = t * (1.0 / 12.0 + t * t * (-1.0 / 360.0 + t * t / 1260.0));
    correction + (x - 0.5) * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI).ln() + remainder
}

fn fraction(a: f64, b: f64, x: f64) -> f64 {
    let floor = |v: f64| {
        if v.abs() < 1e-100 {
            1e-100_f64.copysign(v)
        } else {
            v
        }
    };
    let mut c = 1.0;
    let mut d = floor(1.0 - (a + b) * x / (a + 1.0)).recip();
    let mut result = d;
    for m in 1..=200 {
        let m = f64::from(m);
        let twice = 2.0 * m;
        for coefficient in [
            m * (b - m) * x / ((a + twice - 1.0) * (a + twice)),
            -(a + m) * (a + b + m) * x / ((a + twice) * (a + twice + 1.0)),
        ] {
            d = floor(1.0 + coefficient * d).recip();
            c = floor(1.0 + coefficient / c);
            result *= d * c;
        }
        if (d * c - 1.0).abs() <= 1e-14 {
            break;
        }
    }
    result
}

pub(super) fn upper_tail(statistic: f64, df: f64) -> f64 {
    if statistic == 0.0 {
        return 1.0;
    }
    let a = 0.5 * df;
    let b = 0.5;
    let x = df / (df + statistic);
    let complement = statistic / (df + statistic);
    let log_x = if complement < 0.5 {
        (-complement).ln_1p()
    } else {
        x.ln()
    };
    let front =
        (log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a * log_x + b * complement.ln()).exp();
    let tail = if x < (a + 1.0) / (a + b + 2.0) {
        front * fraction(a, b, x) / a
    } else {
        1.0 - front * fraction(b, a, complement) / b
    };
    tail.clamp(f64::MIN_POSITIVE, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn agrees_with_r_f_tails() {
        for (f, df, p) in [
            (28.616_251_113_914_47, 16.0, 6.514_607_486_313_24e-5),
            (1.0, 1.0, 0.5),
            (0.0, 16.0, 1.0),
        ] {
            assert!((upper_tail(f, df) / p - 1.0).abs() < 2e-8);
        }
    }
}
