//! Width is measured in Java UTF-16 code units, including for non-ASCII values.
#![allow(non_snake_case)]
use std::io::{self, Write};

pub(crate) struct GATKReportColumnFormat {
    pub(super) width: usize,
    pub(super) right: bool,
}
impl GATKReportColumnFormat {
    pub(crate) fn getNameFormat(&self, out: &mut impl Write, value: &str) -> io::Result<()> {
        self.write(out, value, false)
    }
    pub(crate) fn getValueFormat(&self, out: &mut impl Write, value: &str) -> io::Result<()> {
        self.write(out, value, self.right)
    }
    fn write(&self, out: &mut impl Write, value: &str, right: bool) -> io::Result<()> {
        let spaces = self.width.saturating_sub(value.encode_utf16().count());
        if right {
            write!(out, "{:spaces$}{value}", "")
        } else {
            write!(out, "{value}{:spaces$}", "")
        }
    }
}
