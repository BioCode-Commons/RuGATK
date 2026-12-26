//! Column alignment and maximum width for formatted BQSR fields.
#![allow(non_snake_case)]
use crate::gatk_report_column_format::GATKReportColumnFormat;
use crate::gatk_report_data_type::GATKReportDataType;
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

pub(crate) struct GATKReportColumn<'a> {
    pub(crate) name: &'a str,
    format: &'a str,
    dataType: GATKReportDataType,
    pub(crate) columnFormat: GATKReportColumnFormat,
}
impl<'a> GATKReportColumn<'a> {
    pub(crate) fn new(name: &'a str, format: &'a str, dataType: GATKReportDataType) -> Self {
        Self {
            name,
            format,
            dataType,
            columnFormat: GATKReportColumnFormat {
                width: name.encode_utf16().count(),
                right: true,
            },
        }
    }
    pub(crate) fn getFormat(&self) -> &str {
        if self.dataType == GATKReportDataType::Unknown {
            "%s"
        } else {
            self.format
        }
    }
    fn isRightAlign(value: &str) -> bool {
        if matches!(value, "null" | "NA" | "Infinity" | "-Infinity" | "NaN") {
            return true;
        }
        // Integer-like read-group labels may contain leading zeros. Match the
        // hexadecimal and octal recognition used in the Java column formatter.
        let token = value.trim_matches(|c| c <= ' ');
        let digits = token.strip_prefix(['+', '-']).unwrap_or(token);
        if let Some(hex) = digits
            .strip_prefix("0x")
            .or_else(|| digits.strip_prefix("0X"))
        {
            return !hex.is_empty() && hex.bytes().all(|c| c.is_ascii_hexdigit());
        }
        if digits.starts_with('0')
            && digits.as_bytes().get(1).is_some_and(u8::is_ascii_digit)
            && !digits.contains('.')
        {
            return digits.bytes().all(|c| matches!(c, b'0'..=b'7'));
        }
        if let Some(long) = digits.strip_suffix(['l', 'L']) {
            return !long.is_empty() && long.bytes().all(|c| c.is_ascii_digit());
        }
        !digits.is_empty()
            && digits.bytes().all(|c| {
                matches!(
                    c,
                    b'0'..=b'9' | b'.' | b'+' | b'-' | b'e' | b'E' | b'f' | b'F' | b'd' | b'D'
                )
            })
            && parseDouble(&JStr::from(token)).is_ok()
    }
    pub(crate) fn updateFormatting(&mut self, value: &str) {
        if value.is_empty() {
            return;
        }
        self.columnFormat.width = self.columnFormat.width.max(value.encode_utf16().count());
        if self.columnFormat.right && self.format == "%s" {
            self.columnFormat.right = Self::isRightAlign(value);
        }
    }
}
