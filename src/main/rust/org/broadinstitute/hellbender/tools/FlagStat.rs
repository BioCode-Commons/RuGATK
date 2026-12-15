//! Flag statistics from GATK 4.7.0.0 tools/FlagStat.java.

#![allow(non_snake_case)]

use crate::{reference_types::HtsResult, sam_record_read::ReadData};
use jni::{objects::JString, JNIEnv};

pub(crate) const SUMMARY: &str = "Accumulate flag statistics given a BAM file, e.g. total number of reads with QC failure flag set, number of\nduplicates, percentage mapped etc. and output summary to standard output (and optionally to a file).";

#[derive(Default, PartialEq, Eq)]
pub struct FlagStatus {
    readCount: i64,
    QC_failure: i64,
    duplicates: i64,
    mapped: i64,
    paired_in_sequencing: i64,
    read1: i64,
    read2: i64,
    properly_paired: i64,
    with_itself_and_mate_mapped: i64,
    singletons: i64,
    with_mate_mapped_to_a_different_chr: i64,
    with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5: i64,
}

impl FlagStatus {
    fn add(&mut self, r: &mut ReadData) -> HtsResult<()> {
        self.readCount = self.readCount.wrapping_add(1);
        self.QC_failure = self
            .QC_failure
            .wrapping_add(i64::from(r.flags() & 0x200 != 0));
        self.duplicates = self
            .duplicates
            .wrapping_add(i64::from(r.flags() & 0x400 != 0));
        let mapped = r.mapped()?;
        self.mapped = self.mapped.wrapping_add(i64::from(mapped));
        if r.flags() & 1 == 0 {
            return Ok(());
        }
        self.paired_in_sequencing = self.paired_in_sequencing.wrapping_add(1);
        if r.flags() & 0x80 != 0 {
            self.read2 = self.read2.wrapping_add(1);
        } else if r.flags() & 0x40 != 0 {
            self.read1 = self.read1.wrapping_add(1);
        }
        self.properly_paired = self
            .properly_paired
            .wrapping_add(i64::from(r.flags() & 2 != 0));
        if mapped {
            if r.mate_mapped()? {
                self.with_itself_and_mate_mapped = self.with_itself_and_mate_mapped.wrapping_add(1);
                if !r.sameContig()? {
                    self.with_mate_mapped_to_a_different_chr =
                        self.with_mate_mapped_to_a_different_chr.wrapping_add(1);
                    self.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5 = self
                        .with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5
                        .wrapping_add(i64::from(r.getMappingQuality()? >= 5));
                }
            } else {
                self.singletons = self.singletons.wrapping_add(1);
            }
        }
        Ok(())
    }

    pub fn merge(&mut self, that: &Self) -> &mut Self {
        self.readCount = self.readCount.wrapping_add(that.readCount);
        self.QC_failure = self.QC_failure.wrapping_add(that.QC_failure);
        self.duplicates = self.duplicates.wrapping_add(that.duplicates);
        self.mapped = self.mapped.wrapping_add(that.mapped);
        self.paired_in_sequencing = self
            .paired_in_sequencing
            .wrapping_add(that.paired_in_sequencing);
        self.read1 = self.read1.wrapping_add(that.read1);
        self.read2 = self.read2.wrapping_add(that.read2);
        self.properly_paired = self.properly_paired.wrapping_add(that.properly_paired);
        self.with_itself_and_mate_mapped = self
            .with_itself_and_mate_mapped
            .wrapping_add(that.with_itself_and_mate_mapped);
        self.singletons = self.singletons.wrapping_add(that.singletons);
        self.with_mate_mapped_to_a_different_chr = self
            .with_mate_mapped_to_a_different_chr
            .wrapping_add(that.with_mate_mapped_to_a_different_chr);
        self.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5 = self
            .with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5
            .wrapping_add(that.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5);
        self
    }

    pub fn hashCode(&self) -> i32 {
        let values = [
            self.readCount,
            self.QC_failure,
            self.duplicates,
            self.mapped,
            self.paired_in_sequencing,
            self.read1,
            self.read2,
            self.properly_paired,
            self.with_itself_and_mate_mapped,
            self.singletons,
            self.with_mate_mapped_to_a_different_chr,
            self.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5,
        ];
        values.into_iter().fold(0i32, |hash, value| {
            hash.wrapping_mul(31)
                .wrapping_add((value ^ (value >> 32)) as i32)
        })
    }

    fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        let pattern = env.new_string("#0.00")?;
        let formatter = env.new_object(
            "java/text/DecimalFormat",
            "(Ljava/lang/String;)V",
            &[(&pattern).into()],
        )?;
        // Preserve the upstream float division before widening and formatting in the JDK.
        let mut percent = |n: i64| -> HtsResult<String> {
            let value = f64::from(n as f32 / self.readCount as f32) * 100.0;
            let formatted = env
                .call_method(
                    &formatter,
                    "format",
                    "(D)Ljava/lang/String;",
                    &[value.into()],
                )?
                .l()?;
            let formatted = JString::from(formatted);
            let result: String = env.get_string(&formatted)?.into();
            Ok(result)
        };
        Ok([
            format!("{} in total", self.readCount),
            format!("{} QC failure", self.QC_failure),
            format!("{} duplicates", self.duplicates),
            format!("{} mapped ({}%)", self.mapped, percent(self.mapped)?),
            format!("{} paired in sequencing", self.paired_in_sequencing),
            format!("{} read1", self.read1),
            format!("{} read2", self.read2),
            format!(
                "{} properly paired ({}%)",
                self.properly_paired,
                percent(self.properly_paired)?
            ),
            format!(
                "{} with itself and mate mapped",
                self.with_itself_and_mate_mapped
            ),
            format!(
                "{} singletons ({}%)",
                self.singletons,
                percent(self.singletons)?
            ),
            format!(
                "{} with mate mapped to a different chr",
                self.with_mate_mapped_to_a_different_chr
            ),
            format!(
                "{} with mate mapped to a different chr (mapQ>=5)",
                self.with_mate_mapped_to_a_different_chr_maq_greaterequal_than_5
            ),
        ]
        .join("\n"))
    }
}

#[derive(Default)]
pub(crate) struct FlagStat {
    sum: FlagStatus,
}

impl FlagStat {
    pub(crate) fn apply(&mut self, read: &mut ReadData) -> HtsResult<()> {
        self.sum.add(read)
    }

    pub(crate) fn onTraversalSuccess(
        &self,
        env: &mut JNIEnv,
        output: Option<&str>,
    ) -> HtsResult<String> {
        let summary = self.sum.toString(env)?;
        crate::optional_text_output::print_on_traversal_success(
            env, output, &summary,
            crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.tools.FlagStat", "onTraversalSuccess", "FlagStat.java", 60,
            ),
        )?;
        Ok(summary)
    }
}

pub fn run(args: &[String]) -> Result<(), String> {
    crate::read_runtime::with_header_jvm(|env| {
        crate::gatk_tool::cli::execute_in_jvm(
            crate::gatk_tool::cli::ReadTool::FlagStat,
            args.to_vec(),
            env,
        )
    })
    .map_err(|e| e.1)
}
