#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_report_table::GATKReportTable, variant_walker::native::user};
pub(crate) struct QuantizationInfo {
    pub(crate) quantizedQuals: [u8; 94],
    empiricalQualCounts: [i64; 94],
    quantizationLevels: i32,
}
impl QuantizationInfo {
    pub(crate) fn new(table: &mut crate::recalibration_tables::ReportTable, levels: usize) -> Self {
        let mut counts = [0i64; 94];
        for datum in table.values_mut() {
            let quality = datum.getEmpiricalQuality(datum.reportedQuality) as usize;
            counts[quality] = counts[quality].wrapping_add(datum.numObservations);
        }
        Self {
            quantizedQuals: crate::qual_quantizer::quantize(&counts, levels),
            empiricalQualCounts: counts,
            quantizationLevels: levels as i32,
        }
    }
    pub(crate) fn generateReportTable(&self) -> GATKReportTable {
        let mut table = GATKReportTable::new(
            "Quantized",
            "Quality quantization map",
            &[
                ("QualityScore", "%d"),
                ("Count", "%d"),
                ("QuantizedScore", "%d"),
            ],
        );
        for q in 0..self.quantizedQuals.len() {
            table.addRow(vec![
                q.to_string(),
                self.empiricalQualCounts[q].to_string(),
                self.quantizedQuals[q].to_string(),
            ]);
        }
        table
    }
    pub(crate) fn initializeQuantizationTable(table: &GATKReportTable) -> HtsResult<Self> {
        let mut quals = [0; 94];
        let mut counts = [0; 94];
        let mut levels = 0;
        let mut n = 0;
        for (i, row) in table.rows().enumerate() {
            if i >= 94 {
                return Err(user("Too many quality quantization rows."));
            }
            quals[i] = row
                .get("QuantizedScore")?
                .parse()
                .map_err(|_| user("Invalid quantized score."))?;
            counts[i] = row
                .get("Count")?
                .parse()
                .map_err(|_| user("Invalid quantized count."))?;
            if i == 0 || quals[i] != quals[i - 1] {
                levels += 1;
            }
            n += 1;
        }
        if n != 94 {
            return Err(user("Incomplete quality quantization table."));
        }
        Ok(Self {
            quantizedQuals: quals,
            empiricalQualCounts: counts,
            quantizationLevels: levels,
        })
    }
    pub(crate) fn quantizeQualityScores(&mut self, levels: i32) {
        if levels == 0 {
            // GATK noQuantization stops before MAX_SAM_QUAL_SCORE, leaving
            // index 93 at its report value.
            for q in 0..93 {
                self.quantizedQuals[q] = q as u8
            }
            self.quantizationLevels = 93;
        } else if levels > 0 && levels != self.quantizationLevels {
            self.quantizedQuals =
                crate::qual_quantizer::quantize(&self.empiricalQualCounts, levels as usize);
        }
    }
}
