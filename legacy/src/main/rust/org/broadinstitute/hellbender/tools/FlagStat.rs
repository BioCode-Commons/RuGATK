//! Flag statistics from GATK 4.7.0.0 tools/FlagStat.java.

use crate::{reference_types::HtsResult, sam_record_read::ReadData};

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
    fn add(&mut self, r: &mut ReadData) -> HtsResult<()> {
        self.total += 1;
        self.failed_qc += u64::from(r.flags() & 0x200 != 0);
        self.duplicates += u64::from(r.flags() & 0x400 != 0);
        self.mapped += u64::from(r.mapped()?);
        if r.flags() & 1 == 0 {
            return Ok(());
        }
        self.paired += 1;
        if r.flags() & 0x80 != 0 {
            self.read2 += 1;
        } else if r.flags() & 0x40 != 0 {
            self.read1 += 1;
        }
        self.proper += u64::from(r.flags() & 2 != 0);
        if r.mapped()? {
            if r.mate_mapped()? {
                self.both_mapped += 1;
                if !r.sameContig()? {
                    self.different_contig += 1;
                    self.different_contig_q5 += u64::from(r.getMappingQuality()? >= 5);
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
    execute(args).map_err(|e| e.1)
}
pub(crate) fn execute(args: &[String]) -> crate::reference_types::HtsResult<()> {
    let mut stats = FlagStatus::default();
    let output = crate::read_walker::visit(args, &mut |record, _| stats.add(record))?;
    crate::read_walker::emit_result(output, &stats.report())
}
