//! Print padded reference and optional features for an all-active traversal.
use super::{close_tracks, tracks, FeatureDataSource, HtsResult, ParsedArguments, Spec};
use crate::{
    activity_profile_state::ActivityProfileState,
    assembly_region::ReadBackedAssemblyRegion,
    assembly_region_argument_collection::AssemblyRegionArgumentCollection as Options,
    assembly_region_evaluator::{AlignmentContext, AssemblyRegionEvaluator, FeatureContext},
    assembly_region_iterator::AssemblyRegionIterator,
    assembly_region_walker_native as walker,
    gatk_path::GATKPath,
    interval_utils::assembly::{getIntervalsWithFlanks, groupIntervalsByContig},
    push_to_pull_iterator_native::PushToPullIterator,
    read_walker_native::{read_filter::ReadFilter, sam::makeReadFilter, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    user_exception::UserException,
    variant_walker_base_native::writerError,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::{
    borrow::Borrow,
    io::{self, BufWriter, Write},
    rc::Rc,
};
pub(super) const FILTERS: &[&str] = &["WellformedReadFilter", "MappedReadFilter"];
pub(super) fn specs(fields: &mut Vec<Spec<'static>>, spark: bool) {
    for s in fields.iter_mut() {
        match s.name {
            "output" => s.required = spark,
            "reference" => s.required = true,
            _ => {}
        }
    }
    fields.push(Spec::new("knownVariants", "knownVariants", false, false).taggable());
    for k in [
        "min-assembly-region-size",
        "max-assembly-region-size",
        "assembly-region-padding",
        "active-probability-threshold",
        "max-prob-propagation-distance",
        "max-reads-per-alignment-start",
        "padding-around-indels",
        "padding-around-snps",
        "padding-around-strs",
        "max-extension-into-assembly-region-padding-legacy",
    ] {
        fields.push(Spec::new(k, "", false, false));
    }
    for k in ["force-active", "enable-legacy-assembly-region-trimming"] {
        fields.push(Spec::new(k, "", true, false));
    }
    if spark {
        fields.push(Spec::new("strict", "", true, false));
        for k in ["read-shard-size", "read-shard-padding"] {
            fields.push(Spec::new(k, k, false, false));
        }
    } else {
        fields.push(Spec::new("assembly-region-out", "", false, false));
    }
}
pub(super) struct AllActive;
impl AssemblyRegionEvaluator for AllActive {
    fn isActive(
        &mut self,
        locus: AlignmentContext<'_>,
        _: Option<&mut ReferenceContext>,
        _: FeatureContext<'_, ()>,
    ) -> HtsResult<ActivityProfileState> {
        ActivityProfileState::new(locus.interval.clone(), 1.0)
    }
}
pub(super) fn emit<R: Borrow<SAMRecord>>(
    out: &mut impl Write,
    region: &ReadBackedAssemblyRegion<R>,
    active: bool,
    reference: &mut ReferenceContext,
    variants: &mut [FeatureDataSource],
    spark: bool,
) -> HtsResult<()> {
    let padded = region.getPaddedSpan();
    let (name, start, end) = (padded.getContig(), padded.getStart(), padded.getEnd());
    let label = if active { "ACTIVE" } else { "INACTIVE" };
    writeln!(
        out,
        "{label} assembly region at {} ({padded} with padding), containing {} reads.\n",
        region.getSpan(),
        region.size()
    )
    .map_err(writerError)?;
    let bases = reference.getBases(name, start, end)?;
    writeln!(
        out,
        "\tOverlapping reference bases: {}\n",
        String::from_utf8_lossy(&bases)
    )
    .map_err(writerError)?;
    for track in variants.iter_mut() {
        for v in track.getValues(name, start, end, 1000)? {
            let alt = v
                .getAlternateAlleles()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ");
            writeln!(
                out,
                "\tOverlapping variant at {}:{}-{}. Ref: {} Alt(s): [{alt}]\n",
                v.getContig(),
                v.getStart(),
                v.getEnd(),
                v.getReference()
            )
            .map_err(writerError)?;
        }
    }
    // TextOutputFormat appends one separator regardless of feature inputs.
    if spark || !variants.is_empty() {
        writeln!(out).map_err(writerError)?;
    }
    Ok(())
}
pub(super) fn run(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let options = Options::fromArguments(args)?;
    let path = GATKPath::fromArguments(args, "reference")?.ok_or("Missing reference")?;
    let path = path.toPath()?;
    let mut reference = ReferenceContext::new(path)?;
    let reference_dict = reference.getSequenceDictionary()?.clone();
    let mut reads = ReadsPathDataSource::open(args, Some(path), false)?;
    let result = (|| {
        let header = reads.getSharedHeader();
        let dict = header.getSequenceDictionary();
        let mut variants = tracks(args, Some(&reference_dict), Some(dict), reads.has_cram)?;
        let result = (|| {
            let intervals = if args.values("intervals").is_empty()
                && args.values("exclude-intervals").is_empty()
            {
                crate::genome_loc_sorted_set_native::createSetFromSequenceDictionary(dict)?
            } else {
                let master = crate::gatk_tool_native::load_master_for_reads(args)?;
                let raw = args
                    .values("intervals")
                    .iter()
                    .map(String::as_str)
                    .collect::<Vec<_>>();
                crate::required_interval_argument_collection::resolveIntervals(
                    &raw,
                    args,
                    master.as_ref().unwrap_or(&reference_dict),
                )?
            };
            let mut predicates = makeReadFilter(args, FILTERS)?;
            let mut filter = ReadFilter::fromList(&mut predicates, dict)?;
            let mut trace = args
                .get("assembly-region-out")
                .filter(|s| *s != "null")
                .map(|p| {
                    std::fs::File::create(p).map_err(|e| {
                        UserException::CouldNotCreateOutputFile(
                            p,
                            format!(
                                "Error writing assembly regions to output file with exception {e}"
                            ),
                        )
                    })
                })
                .transpose()?;
            if let Some(t) = trace.as_mut() {
                walker::initializeAssemblyRegionOutputStreams(t).map_err(writerError)?;
            }
            let stream: Box<dyn Write + Send> = match GATKPath::fromArguments(args, "output")? {
                Some(p) => p.getOutputStream().map_err(|e| {
                    UserException::CouldNotCreateOutputFile(
                        p.getRawInputString(),
                        format!(
                            "Failed attempting to create an output stream with exception {}",
                            e.1
                        ),
                    )
                })?,
                None => Box::new(io::stdout()),
            };
            let mut out = BufWriter::new(stream);
            for group in groupIntervalsByContig(&intervals) {
                let spans = getIntervalsWithFlanks(group, 0, dict)?;
                let padded = getIntervalsWithFlanks(group, options.assemblyRegionPadding, dict)?;
                let raw = walker::readsForShard(&mut reads, &header, &padded)?;
                let accepted = raw.filter_map(|row| {
                    row.and_then(|r| Ok(filter.test(&r)?.then(|| Rc::new(r))))
                        .transpose()
                });
                let sampler = walker::createDownsampler(
                    &options,
                    &header,
                    walker::nonRandomDownsamplingMode(),
                )?;
                let selected: Box<dyn Iterator<Item = HtsResult<Rc<SAMRecord>>> + '_> =
                    if let Some(sampler) = sampler {
                        let mut pull = crate::utils::withRandomGenerator(|rng| {
                            PushToPullIterator::new(accepted, sampler, rng)
                        })?;
                        Box::new(std::iter::from_fn(move || {
                            pull.hasNext()
                                .then(|| crate::utils::withRandomGenerator(|rng| pull.next(rng)))
                        }))
                    } else {
                        Box::new(accepted)
                    };
                let mut regions = AssemblyRegionIterator::fromSharedReads(
                    &spans,
                    selected,
                    header.clone(),
                    None,
                    None,
                    AllActive,
                    &options,
                    false,
                )?;
                while regions.hasNext() {
                    let region = regions.tryNext()?;
                    let active = region.isActive() || options.forceActive;
                    if let Some(t) = trace.as_mut() {
                        walker::writeAssemblyRegion(t, region.getSpan(), active)
                            .map_err(writerError)?;
                    }
                    emit(
                        &mut out,
                        &region,
                        active,
                        &mut reference,
                        &mut variants,
                        false,
                    )?;
                }
            }
            out.flush().map_err(writerError)
        })();
        result.and(close_tracks(&mut variants))
    })();
    result.and(reads.close()).and(reference.close())
}
