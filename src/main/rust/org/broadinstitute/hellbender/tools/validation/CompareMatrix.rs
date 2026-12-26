//! GATK 4.7.0.0 CompareMatrix. Keep raw scores and statically binned scores separate.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::lang::double;
use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

pub const dimension: usize = 94; // QualityUtils.MAX_SAM_QUAL_SCORE + 1
type Matrix = Vec<[i64; dimension]>;

pub struct CompareMatrix {
    bin: Vec<u8>,
    mat: Matrix,
    binnedMat: Matrix,
}

#[cold]
pub(crate) fn out_of_bounds(index: i32, length: usize) -> Failure {
    Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}\nRust source: {}:{}", file!(), line!()))
}

#[inline]
fn index(value: u8, length: usize) -> HtsResult<usize> {
    if value as usize >= length {
        return Err(out_of_bounds(value as i8 as i32, length));
    }
    Ok(value as usize)
}

impl CompareMatrix {
    pub fn new(binning: &[u8]) -> Self {
        Self {
            bin: binning.to_owned(),
            mat: vec![[0; dimension]; dimension],
            binnedMat: vec![[0; dimension]; dimension],
        }
    }

    pub fn add(&mut self, first: &[u8], second: &[u8]) -> HtsResult<()> {
        if first.len() != second.len() {
            return Err(Failure(
                2,
                format!(
                    "The length of the quality scores are not the same for read {},{}",
                    first.len(),
                    second.len()
                ),
            ));
        }
        for (&x, &y) in first.iter().zip(second) {
            let i = index(x, dimension)?;
            let j = index(y, dimension)?;
            let cell = &mut self.mat[i][j];
            *cell = cell.wrapping_add(1);
            let bi = index(
                *self
                    .bin
                    .get(i)
                    .ok_or_else(|| out_of_bounds(i as i32, self.bin.len()))?,
                dimension,
            )?;
            let bj = index(
                *self
                    .bin
                    .get(j)
                    .ok_or_else(|| out_of_bounds(j as i32, self.bin.len()))?,
                dimension,
            )?;
            let cell = &mut self.binnedMat[bi][bj];
            *cell = cell.wrapping_add(1);
        }
        Ok(())
    }

    /// Overload of add(CompareMatrix): both input matrices are already binned.
    pub fn addMatrix(&mut self, other: &Self) -> &mut Self {
        for i in 0..dimension {
            for j in 0..dimension {
                self.mat[i][j] = self.mat[i][j].wrapping_add(other.mat[i][j]);
                self.binnedMat[i][j] = self.binnedMat[i][j].wrapping_add(other.binnedMat[i][j]);
            }
        }
        self
    }

    pub fn hasNonDiagonalElements(&self) -> bool {
        self.mat
            .iter()
            .enumerate()
            .any(|(i, row)| row.iter().enumerate().any(|(j, &v)| i != j && v != 0))
    }

    fn printSummary(out: &mut impl Write, matrix: &Matrix, name: &str) -> io::Result<()> {
        let mut deltaColumns = [0i64; 2 * dimension - 1];
        for (i, row) in matrix.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                let col = &mut deltaColumns[dimension - 1 + i - j];
                *col = col.wrapping_add(v);
            }
        }
        writeln!(out, "-----------{name} summary------------")?;
        let columnsSum = deltaColumns.iter().copied().fold(0i64, i64::wrapping_add);
        if columnsSum == deltaColumns[dimension - 1] {
            writeln!(out, "all {columnsSum} quality scores are the same")?;
        } else {
            writeln!(out, "diff\tcount\t%total")?;
            for (k, &count) in deltaColumns.iter().enumerate() {
                if count != 0 {
                    let percent = fixed(count as f64 * 100.0 / columnsSum as f64);
                    writeln!(
                        out,
                        "{}\t{count}\t{percent}",
                        k as i32 - (dimension as i32 - 1)
                    )?;
                }
            }
        }
        Ok(())
    }

    fn print(out: &mut impl Write, matrix: &Matrix, name: &str) -> io::Result<()> {
        writeln!(
            out,
            "---------{name} full matrix (non-zero entries) ----------"
        )?;
        writeln!(out, "QRead1\tQRead2\tdiff\tcount")?;
        for (i, row) in matrix.iter().enumerate() {
            for (j, &count) in row.iter().enumerate() {
                if count != 0 {
                    writeln!(out, "{i}\t{j}\t{}\t{count}", i as i32 - j as i32)?;
                }
            }
        }
        Ok(())
    }

    pub fn printOutResults(&self, outputFilename: Option<&str>) -> HtsResult<()> {
        if let Some(path) = outputFilename {
            let fail = |_| Failure(2, format!("unable to write to output file: {path}"));
            let mut out = BufWriter::new(File::create(path).map_err(fail)?);
            self.printOutput(&mut out)
                .and_then(|_| out.flush())
                .map_err(fail)
        } else {
            self.printOutput(&mut io::stdout().lock())
                .map_err(|e| Failure(3, e.to_string()))
        }
    }

    fn printOutput(&self, out: &mut impl Write) -> io::Result<()> {
        for (matrix, name) in [
            (&self.mat, "CompareMatrix"),
            (&self.binnedMat, "CompareMatrix-binned"),
        ] {
            Self::printSummary(out, matrix, name)?;
            writeln!(out)?;
            Self::print(out, matrix, name)?;
        }
        Ok(())
    }
}

// Java Formatter %.4f rounds decimal digits half up, including exponential forms.
fn fixed(number: f64) -> String {
    fixedDigits(number, 4)
}

pub(crate) fn fixedDigits(number: f64, places: usize) -> String {
    let text = double::toString(number);
    if !number.is_finite() {
        return text;
    }
    let value = text.trim_start_matches('-');
    let (mantissa, exponent) = value
        .split_once('E')
        .map(|(m, e)| (m, e.parse::<i32>().unwrap_or(0)))
        .unwrap_or((value, 0));
    let decimal = mantissa.find('.').unwrap_or(mantissa.len()) as i32 + exponent;
    let mut digits: Vec<_> = mantissa.bytes().filter(|b| *b != b'.').collect();
    if decimal < 1 {
        digits.splice(..0, std::iter::repeat_n(b'0', (1 - decimal) as usize));
    }
    let precision = decimal.max(1) as usize + places;
    let round = digits.get(precision).is_some_and(|b| *b >= b'5');
    digits.resize(precision, b'0');
    if round {
        let mut i = digits.len();
        while i > 0 && digits[i - 1] == b'9' {
            digits[i - 1] = b'0';
            i -= 1;
        }
        if i == 0 {
            digits.insert(0, b'1');
        } else {
            digits[i - 1] += 1;
        }
    }
    digits.insert(digits.len() - places, b'.');
    if number.is_sign_negative() {
        digits.insert(0, b'-');
    }
    String::from_utf8(digits).expect("decimal digits")
}
