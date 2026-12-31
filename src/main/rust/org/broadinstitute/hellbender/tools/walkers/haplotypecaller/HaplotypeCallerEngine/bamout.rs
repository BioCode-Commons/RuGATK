//! HaplotypeCallerEngine.callRegion, after genotyping and before GVCF output.
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    failure::{Failure, HtsResult},
    haplotype_bam_destination_native::HaplotypeReadSink,
    haplotype_bam_writer_native::HaplotypeBAMWriter,
    haplotype_native::Haplotype,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet,
};

struct Key<'a>(&'a Haplotype);
impl JavaHash for Key<'_> {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}
impl JavaEq for Key<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        std::ptr::eq(self.0, other.0) || self.0 == other.0
    }
}

fn unsupported(e: impl std::fmt::Display) -> Failure {
    Failure(69, format!("Haplotype HashSet: {e}"))
}

/// The second HashSet is built from the iteration order of the support set.
/// Java's collection constructor chooses capacity based on this list's size,
/// so merely appending the reference can yield different record names.
pub fn calledHaplotypeSet<'a>(
    calledHaplotypes: &[&'a Haplotype],
    referenceHaplotype: &'a Haplotype,
    disableOptimizations: bool,
) -> HtsResult<Vec<&'a Haplotype>> {
    let mut set =
        HashSet::fromCollection(calledHaplotypes.iter().copied().map(Key)).map_err(unsupported)?;
    if disableOptimizations {
        set.add(Key(referenceHaplotype)).map_err(unsupported)?;
    }
    let ordered = set.iter().map_err(unsupported)?.map(|key| key.0).collect();
    Ok(ordered)
}

#[allow(clippy::too_many_arguments)]
pub fn writeBamOutput<D: HaplotypeReadSink>(
    writer: &mut HaplotypeBAMWriter<D>,
    haplotypes: &[&Haplotype],
    paddedReferenceLoc: &SimpleInterval,
    calledHaplotypes: &[&Haplotype],
    referenceHaplotype: &Haplotype,
    disableOptimizations: bool,
    subsettedReadLikelihoodsFinal: (&[SampleEvidenceLikelihoods], &[&[SAMRecord]]),
    regionForGenotyping: &SimpleInterval,
) -> HtsResult<()> {
    let called = calledHaplotypeSet(calledHaplotypes, referenceHaplotype, disableOptimizations)?;
    writer.writeReadsAlignedToHaplotypes(
        haplotypes,
        paddedReferenceLoc,
        haplotypes,
        &called,
        Some(subsettedReadLikelihoodsFinal),
        Some(regionForGenotyping),
    )
}

pub(super) type FileWriter = HaplotypeBAMWriter<crate::sam_file_destination_native::SAMFileDestination>;

/// Open once per invocation and finish the sorted BAM even on a VCF error.
pub(super) fn withOutput(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
    kind: Option<crate::haplotype_bam_writer_native::WriterType>,
    run: impl FnOnce(Option<&mut FileWriter>) -> HtsResult<()>,
) -> HtsResult<()> {
    use crate::variant_walker_base_native::enabled;
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    let Some(kind) = kind else { return run(None); };
    let Some(name) = args.get("bam-output").filter(|v| *v != "null") else {
        return run(None);
    };
    let path = HtsPath::new(name).map_err(crate::variant_walker::native::user)?;
    let mut writer = FileWriter::new(
        kind,
        path.toPath().map_err(crate::gatk_path::inputPathFailure)?,
        enabled(args, "create-output-bam-index",
            crate::config_factory_native::getGATKConfig().is_none_or(|c| c.createOutputBamIndex())),
        enabled(args, "create-output-bam-md5", false),
        header,
    )?;
    let result = run(Some(&mut writer));
    result.and(writer.close())
}
