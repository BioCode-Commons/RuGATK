//! Read v1.0 and v1.1 GATK reports on the local file system.
#![allow(non_snake_case)]
use crate::{
    bucket_utils_native::{fileName, openFile, unchecked},
    failure::HtsResult,
    gatk_report_table::{count, GATKReportTable},
    gatk_report_version::GATKReportVersion,
    variant_walker::native::user,
};
use std::collections::HashMap;
use std::io::{self, Read, Write};
pub(crate) struct GATKReport {
    tables: HashMap<String, GATKReportTable>,
}
impl GATKReport {
    pub(crate) fn fromFile(path: &str) -> HtsResult<Self> {
        // GATKReport(File) delegates through File.getPath(), after Unix
        // separator normalization. The String overload uses the raw name.
        Self::fromFilename(&fileName(path))
    }

    pub(crate) fn fromFilename(filename: &str) -> HtsResult<Self> {
        let mut input = openFile(filename)?;
        let mut bytes = Vec::new();
        input.read_to_end(&mut bytes).map_err(|e| {
            unchecked(&e).unwrap_or_else(|| user(
                "Could not read input covariates table file for base quality score recalibration"
            ))
        })?;
        Self::loadReport(&bytes)
    }

    pub(crate) fn loadReport(bytes: &[u8]) -> HtsResult<Self> {
        let text = String::from_utf8_lossy(bytes).replace("\r\n", "\n");
        let mut lines = text.split_terminator(['\r', '\n']);
        let header = lines.next().ok_or_else(|| {
            user("input covariates table file for base quality score recalibration is empty.")
        })?;
        let version = GATKReportVersion::fromHeader(header)?;
        if matches!(version, GATKReportVersion::V0_1 | GATKReportVersion::V0_2) {
            return Err(user("The GATK no longer supports reading legacy GATK Reports. Please use v1.0 or newer."));
        }
        let n = count(header.split(':').nth(2))?;
        let mut tables = HashMap::new();
        for _ in 0..n {
            let table = GATKReportTable::read(&mut lines)?;
            tables.insert(table.name.clone(), table);
        }
        Ok(Self { tables })
    }
    pub(crate) fn getTable(&self, name: &str) -> HtsResult<&GATKReportTable> {
        self.tables
            .get(name)
            .ok_or_else(|| user(format!("Missing GATK report table {name}")))
    }
    pub(crate) fn removeTable(&mut self, name: &str) -> HtsResult<GATKReportTable> {
        self.tables
            .remove(name)
            .ok_or_else(|| user(format!("Missing GATK report table {name}")))
    }
    pub(crate) fn fromTables(tables: impl IntoIterator<Item = GATKReportTable>) -> Self {
        Self {
            tables: tables.into_iter().map(|t| (t.name.clone(), t)).collect(),
        }
    }
    pub(crate) fn print(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(out, "#:GATKReport.v1.1:{}", self.tables.len())?;
        let mut tables = self.tables.values().collect::<Vec<_>>();
        tables.sort_by(|a, b| a.name.encode_utf16().cmp(b.name.encode_utf16()));
        for table in tables {
            table.write(out)?;
        }
        Ok(())
    }
    pub(crate) fn getReadGroups(&self) -> HtsResult<Vec<String>> {
        let mut groups = self
            .getTable("RecalTable0")?
            .rows()
            .map(|r| r.get("ReadGroup").map(str::to_owned))
            .collect::<HtsResult<Vec<_>>>()?;
        groups.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        groups.dedup();
        Ok(groups)
    }
}
