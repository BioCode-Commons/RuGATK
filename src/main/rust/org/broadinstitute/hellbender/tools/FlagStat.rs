//! Flag statistics from GATK 4.7.0.0 tools/FlagStat.java.

use noodles_sam::{self as sam, alignment::Record};
use std::io;

#[derive(Default)]
struct FlagStatus {
    total: u64,
    failed_qc: u64,
    duplicates: u64,
    mapped: u64,
    paired: u64,
    read1: u64,
    read2: u64,
    proper: u64,
    both_mapped: u64,
    singletons: u64,
    different_contig: u64,
    different_contig_q5: u64,
}

impl FlagStatus {
    fn add(&mut self, record: &dyn Record, header: &sam::Header) -> io::Result<()> {
        let flags = record.flags()?;
        self.total += 1;
        self.failed_qc += u64::from(flags.is_qc_fail());
        self.duplicates += u64::from(flags.is_duplicate());
        let mapped = !flags.is_unmapped()
            && record.reference_sequence_id(header).is_some()
            && record.alignment_start().transpose()?.is_some();
        self.mapped += u64::from(mapped);
        if !flags.is_segmented() {
            return Ok(());
        }
        self.paired += 1;
        if flags.is_last_segment() {
            self.read2 += 1;
        } else if flags.is_first_segment() {
            self.read1 += 1;
        }
        self.proper += u64::from(flags.is_properly_segmented());
        if mapped {
            let mate_mapped = !flags.is_mate_unmapped()
                && record.mate_reference_sequence_id(header).is_some()
                && record.mate_alignment_start().transpose()?.is_some();
            if mate_mapped {
                self.both_mapped += 1;
                if record.reference_sequence_id(header).transpose()?
                    != record.mate_reference_sequence_id(header).transpose()?
                {
                    self.different_contig += 1;
                    // HTSJDK preserves MAPQ 255; noodles represents it as None.
                    let mapq = record
                        .mapping_quality()
                        .transpose()?
                        .map(u8::from)
                        .unwrap_or(255);
                    self.different_contig_q5 += u64::from(mapq >= 5);
                }
            } else {
                self.singletons += 1;
            }
        }
        Ok(())
    }

    fn report(&self) -> String {
        // Java divides two floats, then promotes to double to multiply by 100.
        let percent = |n: u64| format!("{:.2}", f64::from(n as f32 / self.total as f32) * 100.0);
        [
            format!("{} in total", self.total),
            format!("{} QC failure", self.failed_qc),
            format!("{} duplicates", self.duplicates),
            format!("{} mapped ({}%)", self.mapped, percent(self.mapped)),
            format!("{} paired in sequencing", self.paired),
            format!("{} read1", self.read1),
            format!("{} read2", self.read2),
            format!(
                "{} properly paired ({}%)",
                self.proper,
                percent(self.proper)
            ),
            format!("{} with itself and mate mapped", self.both_mapped),
            format!(
                "{} singletons ({}%)",
                self.singletons,
                percent(self.singletons)
            ),
            format!(
                "{} with mate mapped to a different chr",
                self.different_contig
            ),
            format!(
                "{} with mate mapped to a different chr (mapQ>=5)",
                self.different_contig_q5
            ),
        ]
        .join("\n")
    }
}

pub fn run(args: &[String]) -> Result<(), String> {
    let mut stats = FlagStatus::default();
    let output =
        crate::read_walker::visit(args, &mut |record, header, _| stats.add(record, header))?;
    crate::read_walker::emit_result(output, &stats.report())
}
