//! The original line protocol, backed by the same Rust functions as the library.
#[path = "genotype_math.rs"]
mod genotype_math;
use std::io::{self, BufRead, Write};

enum Primitive {
    Binomial(i32, i32),
    ApproximateBinomial(i32, i32, i32, i32),
    UnaryDouble(&'static str, f64),
    BinomialLog(i32, i32),
    FormatRange(i32, i32),
    FactorialLog(i32),
    Log10E,
}

impl Primitive {
    fn parse(line: &str) -> Result<Self, String> {
        let mut fields = line.split_ascii_whitespace();
        let name = fields.next();
        let mut integer = || {
            fields
                .next()
                .and_then(|s| s.parse::<i32>().ok())
                .ok_or_else(|| "invalid integer argument".to_owned())
        };
        let request = match name {
            Some("binomial") => Self::Binomial(integer()?, integer()?),
            Some("approx") => {
                Self::ApproximateBinomial(integer()?, integer()?, integer()?, integer()?)
            }
            Some(name @ ("log" | "exp" | "floor" | "ceil")) => {
                let hi = integer()? as u32;
                let lo = integer()? as u32;
                let value = f64::from_bits((u64::from(hi) << 32) | u64::from(lo));
                match name {
                    "exp" => {
                        Self::UnaryDouble("exp", value)
                    }
                    "log" => Self::UnaryDouble("log", value),
                    "floor" => Self::UnaryDouble("floor", value),
                    _ => Self::UnaryDouble("ceil", value),
                }
            }
            Some("binomialLog") => Self::BinomialLog(integer()?, integer()?),
            Some("formatRange") => Self::FormatRange(integer()?, integer()?),
            Some("factorialLog") => Self::FactorialLog(integer()?),
            Some("log10E") => Self::Log10E,
            _ => return Err("unknown genotype math operation".into()),
        };
        if fields.next().is_some() {
            return Err("unexpected genotype math argument".into());
        }
        Ok(request)
    }

    fn call(&self) -> Result<String, String> {
        use genotype_math::*;
        let bits = |x: f64| (x.to_bits() as i64).to_string();
        match *self {
            Self::Binomial(n, k) => binomial(n, k).map(|value| value.to_string()),
            Self::UnaryDouble(op, value) => unary_double(op, value).map(bits),
            Self::BinomialLog(n, k) => binomial_log(n, k).map(bits),
            Self::ApproximateBinomial(n, k, ploidy, count) => {
                approximate_binomial_diagnostic(n, k, ploidy, count)
            }
            Self::FormatRange(from, to) => Ok(format!("{from}-{to}")),
            Self::FactorialLog(n) if n < 0 => Err(format!(
                "org.apache.commons.math3.exception.NotPositiveException: must have n >= 0 for n!, got n = {}",
                grouped(n)
            )),
            Self::FactorialLog(n) => factorial_log(n as u32).map(bits),
            Self::Log10E => log10_e().map(bits),
        }
    }
}

fn serve() -> Result<(), String> {
    let mut output = io::BufWriter::new(io::stdout().lock());
    writeln!(output, "READY")
        .and_then(|_| output.flush())
        .map_err(|e| e.to_string())?;
    for line in io::stdin().lock().lines() {
        let reply = match Primitive::parse(&line.map_err(|e| e.to_string())?).and_then(|op| op.call()) {
            Ok(value) => format!("OK {value}"),
            Err(error) => format!("ERR {}", error.replace(['\r', '\n'], " ")),
        };
        writeln!(output, "{reply}")
            .and_then(|_| output.flush())
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn main() -> std::process::ExitCode {
    match serve() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            let _ = writeln!(
                io::stdout().lock(),
                "ERR {}",
                error.replace(['\r', '\n'], " ")
            );
            std::process::ExitCode::FAILURE
        }
    }
}
