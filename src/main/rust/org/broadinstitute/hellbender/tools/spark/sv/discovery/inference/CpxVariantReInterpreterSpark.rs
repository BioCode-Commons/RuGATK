//! Reinterpret a CPX VCF with the corresponding aligned assembly records.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    segmented_cpx_extractor, simple_interval::SimpleInterval,
    sv_discovery_input_metadata::SvDiscoveryInputMetaData as Metadata,
    sv_discovery_utils::TruthEvaluation,
    sv_vcf_writer::writeVCF,
    variant_walker::native::user,
    variants_spark_source::VariantsSparkSource,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMRecord,
    variant::{variantcontext::VariantContext as Record, vcf::VCFReader},
};

fn selected(record: &Record, intervals: Option<&[SimpleInterval]>) -> bool {
    intervals.is_none_or(|ranges| ranges.iter().any(|interval|
        interval.getContig() == record.getContig()
            && interval.getStart() <= record.getEnd()
            && interval.getEnd() >= record.getStart()
    ))
}

pub fn runTool<F>(
    metadata: &Metadata<'_, '_, F>, input: &[SAMRecord], complexVCF: &str,
    intervals: Option<&[SimpleInterval]>, truth: Option<TruthEvaluation<'_>>,
) -> HtsResult<()> {
    let (mut source, header) = VariantsSparkSource::getHeader(complexVCF)?;
    // A record spanning several disjoint query intervals is consumed once.
    let variants = (|| -> HtsResult<Vec<Record>> {
        let mut result = Vec::new();
        for item in source.iterator().map_err(user)? {
            let record = item.map_err(user)?;
            if selected(&record, intervals) {
                result.push(record);
            }
        }
        Ok(result)
    })();
    let closed = source.close().map_err(user);
    let variants = variants?;
    closed?;
    let derived = segmented_cpx_extractor::extract(&variants, metadata, input, truth)?;
    // Use the CPX input dictionary for output. The alignment header was used
    // to resolve the contig IDs of the supporting assembly evidence.
    let dictionary = header.getSequenceDictionary().map_err(user)?
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException: CPX sequence dictionary".into()))?;
    for (suffix, records) in [
        ("_1_seg.vcf", derived.reInterpretZeroOrOneSegmentCalls),
        ("_multi_seg.vcf", derived.reInterpretMultiSegmentsCalls),
    ] {
        let mut logger = metadata.getToolLogger();
        writeVCF(
            records, &format!("{}{suffix}", metadata.getOutputPath()), &dictionary,
            metadata.getDefaultToolVCFHeaderLines().iter().cloned(),
            logger.as_mut().map(|sink| sink as &mut dyn FnMut(&str)),
        )?;
    }
    Ok(())
}

pub(crate) fn run_cli_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    use crate::discover_variants_from_contig_alignments_sam_spark::{runMode, Mode};
    runMode(Mode::Reinterpret, args)
}
