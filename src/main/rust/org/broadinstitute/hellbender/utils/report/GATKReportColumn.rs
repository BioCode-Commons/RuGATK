//! Layout and value formatting for a single GATK report column.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_report_column_format::{Alignment, GATKReportColumnFormat},
    gatk_report_data_type::GATKReportDataType,
    gatk_report_table::Cell,
};
use std::sync::OnceLock;

pub(crate) struct GATKReportColumn<'a> {
    pub(crate) name: &'a str,
    format: &'a str,
    dataType: GATKReportDataType,
    pub(crate) columnFormat: GATKReportColumnFormat,
    fixed: OnceLock<GATKReportColumnFormat>,
}

impl<'a> GATKReportColumn<'a> {
    pub(crate) fn fromFormat(name: &'a str, format: &'a str) -> Self {
        Self::new(name, format, GATKReportDataType::fromFormatString(format))
    }

    // Tables already resolved the format when adding the column.
    pub(crate) fn new(name: &'a str, format: &'a str, dataType: GATKReportDataType) -> Self {
        Self {
            name,
            format: if format.is_empty() { "%s" } else { format },
            dataType,
            columnFormat: GATKReportColumnFormat::new(
                name.encode_utf16().count() as i32,
                Alignment::RIGHT,
            ),
            fixed: OnceLock::new(),
        }
    }

    pub(crate) fn getColumnFormat(&self) -> &GATKReportColumnFormat {
        self.fixed.get_or_init(|| self.columnFormat)
    }

    pub(crate) fn getDataType(&self) -> GATKReportDataType {
        self.dataType
    }

    pub(crate) fn getColumnName(&self) -> &'a str {
        self.name
    }

    pub(crate) fn getFormat(&self) -> &'a str {
        if self.dataType == GATKReportDataType::Unknown {
            "%s"
        } else {
            self.format
        }
    }

    pub(crate) fn isRightAlign(value: Option<&str>) -> bool {
        let Some(value) = value else { return true };
        if matches!(value, "null" | "NA" | "Infinity" | "-Infinity" | "NaN") {
            return true;
        }
        // NumberUtils.isCreatable checks spelling only. Leading zeros without
        // a decimal point select the hex or octal branch before suffixes.
        let token = value.trim_matches(|c| c <= ' ');
        crate::number_utils::isCreatable(token)
    }

    pub(crate) fn formatValue(&self, value: &Cell<'_>) -> HtsResult<String> {
        if matches!(value, Cell::Null) {
            return Ok("null".into());
        }
        value.formatted(self.dataType, self.format)
    }

    pub(crate) fn updateFormatting(&mut self, value: &Cell<'_>) -> HtsResult<()> {
        if !matches!(value, Cell::Null) {
            let formatted = self.formatValue(value)?;
            Self::updateFormatted(&mut self.columnFormat, &formatted, self.format);
        }
        Ok(())
    }

    // The streaming table reader and writer already have the formatted value.
    pub(crate) fn updateFormatted(
        layout: &mut GATKReportColumnFormat,
        formatted: &str,
        format: &str,
    ) {
        if !formatted.is_empty() {
            Self::updateMaxWidth(layout, formatted);
            // Canonical numeric output (including NaN and infinities) is
            // always right-alignable. Other patterns may contain literals.
            if !matches!(format, "%d" | "%.2f" | "%.4f" | "%.8f" | "%f" | "%e" | "%E") {
                Self::updateFormat(layout, formatted);
            }
        }
    }

    fn updateMaxWidth(layout: &mut GATKReportColumnFormat, formatted: &str) {
        layout.width = layout.width.max(formatted.encode_utf16().count() as i32);
    }

    fn updateFormat(layout: &mut GATKReportColumnFormat, formatted: &str) {
        if layout.alignment == Alignment::RIGHT && !Self::isRightAlign(Some(formatted)) {
            layout.alignment = Alignment::LEFT;
        }
    }
}
