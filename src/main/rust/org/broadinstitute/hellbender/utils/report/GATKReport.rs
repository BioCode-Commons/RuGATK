//! GATK reports from files and input streams.
#![allow(non_snake_case)]
use crate::{
    bucket_utils_native::{fileName, openFile, unchecked},
    failure::{Failure, HtsResult},
    gatk_report_table::GATKReportTable,
    gatk_report_version::GATKReportVersion,
    variant_walker::native::user,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::collections::HashMap;
use std::io::{self, Read, Write};

pub(crate) struct GATKReport {
    version: GATKReportVersion,
    tables: HashMap<String, GATKReportTable>,
}

impl GATKReport {
    pub(crate) fn fromFile(path: &str) -> HtsResult<Self> {
        // File.getPath() normalizes path separators before the String overload
        // checks the path and its compressed-file extension.
        Self::fromFilename(&fileName(path))
    }

    pub(crate) fn fromFilename(filename: &str) -> HtsResult<Self> {
        Self::fromStream(openFile(filename)?)
    }

    pub(crate) fn fromStream(mut input: impl Read) -> HtsResult<Self> {
        let mut bytes = Vec::new();
        input.read_to_end(&mut bytes).map_err(|error| {
            unchecked(&error).unwrap_or_else(|| {
                user("Could not read input covariates table file for base quality score recalibration")
            })
        })?;
        Self::loadReport(&bytes)
    }

    pub(crate) fn loadReport(bytes: &[u8]) -> HtsResult<Self> {
        let text = String::from_utf8_lossy(bytes);
        // BufferedReader.readLine treats CRLF as one terminator. Preserve
        // bare CR and LF without allocating a normalized copy of the report.
        let mut rest = text.as_ref();
        let mut lines = std::iter::from_fn(|| {
            if rest.is_empty() {
                return None;
            }
            let Some(end) = rest.find(['\r', '\n']) else {
                return Some(std::mem::take(&mut rest));
            };
            let line = &rest[..end];
            let cr = rest.as_bytes()[end] == b'\r';
            rest = &rest[end + 1..];
            if cr {
                rest = rest.strip_prefix('\n').unwrap_or(rest);
            }
            Some(line)
        });
        let header = lines.next().ok_or_else(|| {
            user("input covariates table file for base quality score recalibration is empty.")
        })?;
        let version = GATKReportVersion::fromHeader(header)?;
        if version.equals(GATKReportVersion::V0_1) || version.equals(GATKReportVersion::V0_2) {
            return Err(user("The GATK no longer supports reading legacy GATK Reports. Please use v1.0 or newer."));
        }
        let count = header
            .trim_end_matches(':')
            .split(':')
            .nth(2)
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 2 out of bounds for length 2"
                        .into(),
                )
            })?;
        let n = parseInt(&JStr::from(count)).map_err(|e| Failure(3, e.to_string()))?;
        let mut tables = HashMap::new();
        for _ in 0..n {
            let table = GATKReportTable::readWithVersion(&mut lines, version)?;
            tables.insert(table.name.clone(), table);
        }
        Ok(Self { version, tables })
    }

    pub(crate) fn getTable(&self, name: &str) -> HtsResult<&GATKReportTable> {
        self.tables.get(name).ok_or_else(|| {
            Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Table is not in GATKReport: {name}"
            ))
        })
    }
    pub(crate) fn removeTable(&mut self, name: &str) -> HtsResult<GATKReportTable> {
        self.tables
            .remove(name)
            .ok_or_else(|| user(format!("Missing GATK report table {name}")))
    }
    pub(crate) fn fromTables(tables: impl IntoIterator<Item = GATKReportTable>) -> Self {
        Self {
            version: GATKReportVersion::V1_1,
            tables: tables.into_iter().map(|t| (t.name.clone(), t)).collect(),
        }
    }

    pub(crate) fn getVersion(&self) -> GATKReportVersion {
        self.version
    }

    pub(crate) fn print(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(
            out,
            "#:GATKReport.{}:{}",
            self.getVersion().toString(),
            self.tables.len()
        )?;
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
