//! FilterMutectCalls per-filter error table.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, pileup_summary_native::writeField, variant_walker::native::user};
use rupicard_jdk::java::lang::{double, math};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

pub const THRESHOLD_METADATA_TAG: &str = "threshold";
pub const SENSITIVITY_METADATA_TAG: &str = "sensitivity";
pub const FDR_METADATA_TAG: &str = "fdr";

pub struct FilterStats<'a> {
    filterName: &'a str,
    falsePositiveCount: f64,
    falseDiscoveryRate: f64,
    falseNegativeCount: f64,
    falseNegativeRate: f64,
}

/// MathUtils.roundToNDecimalPlaces followed by the JDK's Double.toString.
/// For a zero denominator GATK rounds NaN to zero via Math.round.
fn rounded(value: f64, multiplier: f64) -> String {
    let a = value.abs();
    let ulp = if a == f64::MAX {
        a - a.next_down()
    } else if !a.is_finite() {
        a
    } else {
        a.next_up() - a
    };
    double::toString(math::round_f64((value + ulp) * multiplier) as f64 / multiplier)
}
impl<'a> FilterStats<'a> {
    pub fn new(
        filterName: &'a str,
        falsePositiveCount: f64,
        falseDiscoveryRate: f64,
        falseNegativeCount: f64,
        falseNegativeRate: f64,
    ) -> Self {
        Self {
            filterName,
            falsePositiveCount,
            falseDiscoveryRate,
            falseNegativeCount,
            falseNegativeRate,
        }
    }
    pub fn getFilterName(&self) -> &str {
        self.filterName
    }
    pub fn getFalsePositiveCount(&self) -> f64 {
        self.falsePositiveCount
    }
    pub fn getFalseDiscoveryRate(&self) -> f64 {
        self.falseDiscoveryRate
    }
    pub fn getFalseNegativeCount(&self) -> f64 {
        self.falseNegativeCount
    }
    pub fn getFalseNegativeRate(&self) -> f64 {
        self.falseNegativeRate
    }
    fn composeLine(&self, writer: &mut impl Write) -> io::Result<()> {
        writeField(writer, self.getFilterName())?;
        for value in [
            self.getFalsePositiveCount(),
            self.getFalseDiscoveryRate(),
            self.getFalseNegativeCount(),
            self.getFalseNegativeRate(),
        ] {
            write!(writer, "\t{}", rounded(value, 100.))?;
        }
        writeln!(writer)
    }
    pub fn writeM2FilterSummary(
        filterStats: &[Self],
        outputTable: &Path,
        clusteringMetadata: &[(String, String)],
        threshold: f64,
        totalCalls: f64,
        expectedTruePositives: f64,
        expectedFalsePositives: f64,
        expectedFalseNegatives: f64,
    ) -> HtsResult<()> {
        let write = || -> io::Result<()> {
            let mut writer = BufWriter::new(File::create(outputTable)?);
            let mut metadata = |key: &str, value: &str| -> io::Result<()> {
                writeField(&mut writer, &format!("#<METADATA>{key}={value}"))?;
                writeln!(writer)
            };
            for (k, v) in clusteringMetadata {
                metadata(k, v)?;
            }
            metadata(THRESHOLD_METADATA_TAG, &rounded(threshold, 1000.))?;
            metadata(
                FDR_METADATA_TAG,
                &rounded(expectedFalsePositives / totalCalls, 1000.),
            )?;
            metadata(
                SENSITIVITY_METADATA_TAG,
                &rounded(
                    expectedTruePositives / (expectedTruePositives + expectedFalseNegatives),
                    1000.,
                ),
            )?;
            // Even if all counts are zero, TableWriter.close emits the header.
            writeln!(writer, "filter\tFP\tFDR\tFN\tFNR")?;
            for stats in filterStats {
                stats.composeLine(&mut writer)?;
            }
            writer.flush()
        };
        write().map_err(|_| {
            user(format!(
                "Encountered an IO exception while writing to {}.",
                outputTable.display()
            ))
        })
    }
}
