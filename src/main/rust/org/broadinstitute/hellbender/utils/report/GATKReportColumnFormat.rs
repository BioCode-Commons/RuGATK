//! Width is measured in Java UTF-16 code units, including for non-ASCII values.
#![allow(non_snake_case)]
use std::io::{self, Write};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Alignment {
    LEFT,
    RIGHT,
}

#[derive(Clone, Copy)]
pub(crate) struct GATKReportColumnFormat {
    pub(super) width: i32,
    pub(super) alignment: Alignment,
}

impl GATKReportColumnFormat {
    pub(crate) fn new(width: i32, alignment: Alignment) -> Self {
        Self { width, alignment }
    }

    pub(crate) fn getWidth(&self) -> i32 {
        self.width
    }

    pub(crate) fn getAlignment(&self) -> Alignment {
        self.alignment
    }

    pub(crate) fn getNameFormat(&self) -> String {
        format!("%-{}s", self.width)
    }

    pub(crate) fn getValueFormat(&self) -> String {
        match self.alignment {
            Alignment::LEFT => self.getNameFormat(),
            Alignment::RIGHT => format!("%{}s", self.width),
        }
    }

    // Stream the same fixed-width field without allocating a format string for
    // each cell. A column name is always left-aligned, even for numeric values.
    pub(crate) fn writeName(&self, out: &mut impl Write, value: &str) -> io::Result<()> {
        self.write(out, value, Alignment::LEFT)
    }

    pub(crate) fn writeValue(&self, out: &mut impl Write, value: &str) -> io::Result<()> {
        self.write(out, value, self.getAlignment())
    }

    fn write(&self, out: &mut impl Write, value: &str, alignment: Alignment) -> io::Result<()> {
        let spaces = (self.getWidth().max(0) as usize).saturating_sub(value.encode_utf16().count());
        match alignment {
            Alignment::RIGHT => write!(out, "{:spaces$}{value}", ""),
            Alignment::LEFT => write!(out, "{value}{:spaces$}", ""),
        }
    }
}
