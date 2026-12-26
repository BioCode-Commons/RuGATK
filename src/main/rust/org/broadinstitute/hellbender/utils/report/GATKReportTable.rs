//! Fixed-width GATK report tables. Consumers decode values by column name.
#![allow(non_snake_case)]
use crate::gatk_report_column::GATKReportColumn;
use crate::{
    failure::HtsResult,
    gatk_report_data_type::{GATKReportDataType, Value},
    text_formatting_utils::{getWordStarts, splitFixedWidth},
    variant_walker::native::user,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::io::{self, Write};
pub(crate) struct GATKReportTable {
    pub(crate) name: String,
    description: String,
    formats: Vec<String>,
    types: Vec<GATKReportDataType>,
    columns: Vec<String>,
    rows: Vec<Vec<String>>,
}
pub(crate) fn count(value: Option<&str>) -> HtsResult<usize> {
    value
        .and_then(|v| parseInt(&JStr::from(v)).ok())
        .and_then(|n| n.try_into().ok())
        .ok_or_else(|| user("Invalid GATK report header."))
}
impl GATKReportTable {
    pub(crate) fn read<'a>(lines: &mut impl Iterator<Item = &'a str>) -> HtsResult<Self> {
        let mut next = || {
            lines
                .next()
                .ok_or_else(|| user("Unexpected end of GATK report."))
        };
        let mut layout = next()?.split(':').skip(2);
        let width = count(layout.next())?;
        let n = count(layout.next())?;
        let formats: Vec<_> = layout.take(width).map(str::to_owned).collect();
        let types = formats
            .iter()
            .map(|f| GATKReportDataType::fromFormatString(f))
            .collect();
        let mut label = next()?.splitn(4, ':').skip(2);
        let name = label
            .next()
            .ok_or_else(|| user("Missing report table name."))?
            .to_owned();
        let description = label.next().unwrap_or_default().to_owned();
        let header = JStr::from(next()?);
        let starts = getWordStarts(&header);
        let columns = splitFixedWidth(&header, &starts)?;
        if columns.len() != width {
            return Err(user("GATK report column count mismatch."));
        }
        let mut rows = Vec::new();
        for _ in 0..n {
            rows.push(splitFixedWidth(&JStr::from(next()?), &starts)?);
        }
        let _ = lines.next();
        Ok(Self {
            name,
            description,
            formats,
            types,
            columns,
            rows,
        })
    }
    pub(crate) fn getColumnInfo(&self) -> &[String] {
        &self.columns
    }
    pub(crate) fn rows(&self) -> impl Iterator<Item = Row<'_>> {
        self.rows.iter().map(|values| Row {
            columns: &self.columns,
            types: &self.types,
            values,
        })
    }
    pub(crate) fn new(name: &str, description: &str, columns: &[(&str, &str)]) -> Self {
        Self {
            name: name.into(),
            description: description.into(),
            columns: columns.iter().map(|(c, _)| (*c).into()).collect(),
            formats: columns.iter().map(|(_, f)| (*f).into()).collect(),
            types: columns
                .iter()
                .map(|(_, f)| GATKReportDataType::fromFormatString(f))
                .collect(),
            rows: Vec::new(),
        }
    }
    /// Rows are supplied in GATK's typed column order before formatting.
    pub(crate) fn addRow(&mut self, values: Vec<String>) {
        debug_assert_eq!(values.len(), self.columns.len());
        self.rows.push(values);
    }
    pub(crate) fn write(&self, out: &mut impl Write) -> io::Result<()> {
        if self.formats.len() != self.columns.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Missing GATK column format",
            ));
        }
        let mut columns = self
            .columns
            .iter()
            .zip(&self.formats)
            .zip(&self.types)
            .map(|((n, f), &ty)| GATKReportColumn::new(n, f, ty))
            .collect::<Vec<_>>();
        for row in &self.rows {
            for (column, value) in columns.iter_mut().zip(row) {
                column.updateFormatting(value);
            }
        }
        write!(out, "#:GATKTable:{}:{}", columns.len(), self.rows.len())?;
        for column in &columns {
            write!(out, ":{}", column.getFormat())?;
        }
        writeln!(out, ":;")?;
        writeln!(out, "#:GATKTable:{}:{}", self.name, self.description)?;
        for (i, column) in columns.iter().enumerate() {
            if i != 0 {
                out.write_all(b"  ")?;
            }
            column.columnFormat.getNameFormat(out, column.name)?;
        }
        writeln!(out)?;
        for row in &self.rows {
            for (i, (column, value)) in columns.iter().zip(row).enumerate() {
                if i != 0 {
                    out.write_all(b"  ")?;
                }
                column.columnFormat.getValueFormat(out, value)?;
            }
            writeln!(out)?;
        }
        writeln!(out)
    }
}
pub(crate) struct Row<'a> {
    columns: &'a [String],
    types: &'a [GATKReportDataType],
    values: &'a [String],
}
impl<'a> Row<'a> {
    fn columnIndex(&self, name: &str) -> HtsResult<usize> {
        self.columns
            .iter()
            .position(|s| s == name)
            .ok_or_else(|| user(format!("Missing column: {name}")))
    }
    pub(crate) fn get(&self, name: &str) -> HtsResult<&'a str> {
        Ok(&self.values[self.columnIndex(name)?])
    }
    /// Keep the original spelling for fixed-width output and raw access.
    /// Decode a numeric cell at the consumer, without storing a second copy
    /// of every value in large recalibration reports.
    pub(crate) fn getObject(&self, name: &str) -> HtsResult<Value<'a>> {
        let i = self.columnIndex(name)?;
        let ty = self
            .types
            .get(i)
            .ok_or_else(|| user("Missing GATK column format"))?;
        ty.Parse(&self.values[i])
    }
}
