//! GATK 4.7.0.0 BasicValidationResult table, in declaration order.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker::native::user};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_jdk::java::lang::double;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

pub(crate) struct BasicValidationResult {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub reference: String,
    pub alternate: String,
    pub discoveryAltCount: i32,
    pub discoveryRefCount: i32,
    pub validationAltCount: i32,
    pub validationRefCount: i32,
    pub minValidationReadCount: i32,
    pub power: f64,
    pub isOutOfNoiseFloor: bool,
    pub isEnoughValidationReads: bool,
    pub filters: String,
    pub numAltSupportingReadsInNormal: i64,
}
impl BasicValidationResult {
    pub(crate) fn write(records: &[Self], file: &str) -> HtsResult<()> {
        let path = HtsPath::new(file).map_err(user)?;
        let error = |_| {
            user(format!(
                "Encountered an IO exception while writing to {file}."
            ))
        };
        let mut writer = BufWriter::new(File::create(path.toPath().map_err(user)?).map_err(error)?);
        writeln!(writer,"CONTIG\tSTART\tEND\tref_allele\talt_allele\tt_alt_count\tt_ref_count\ttv_alt_count\ttv_ref_count\tmin_val_count\tpower\tvalidated\tsufficient_tv_alt_coverage\tdiscovery_vcf_filter\tnum_alt_reads_in_validation_normal").map_err(error)?;
        for r in records {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.contig,
                r.start,
                r.end,
                r.reference,
                r.alternate,
                r.discoveryAltCount,
                r.discoveryRefCount,
                r.validationAltCount,
                r.validationRefCount,
                r.minValidationReadCount,
                double::toString(r.power),
                r.isOutOfNoiseFloor,
                r.isEnoughValidationReads,
                r.filters,
                r.numAltSupportingReadsInNormal
            )
            .map_err(error)?;
        }
        writer.flush().map_err(error)
    }
}
