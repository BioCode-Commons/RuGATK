//! HC assembly and independent genotyping and hard-clipped annotation reads.
#![allow(non_snake_case)]
use crate::{
    assembly_region::AssemblyRegion,
    fragment_collection, fragment_utils,
    instance_method::invoke,
    locus_iterator_by_state::LocusRead,
    read_clipper::{
        hardClipAdaptorSequence, hardClipLowQualEnds, hardClipSoftClippedBases, hardClipToRegion,
        revertSoftClippedBases, softClipLowQualEnds,
    },
    read_coordinate_comparator::ReadCoordinateComparator,
    read_utils::{getSAMFlagsForRead, hasWellDefinedFragmentSize},
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{objects::GlobalRef, JNIEnv};

pub const SUPPORTED_ALLELES_TAG: &str = "XA";
pub const CALLABLE_REGION_TAG: &str = "CR";
pub const ALIGNMENT_REGION_TAG: &str = "AR";

use crate::{
    allele_likelihoods::{bestAllelesBreakingTies, bestAllelesBreakingTiesWithPriorities},
    likelihood_matrix::LikelihoodMatrix,
};

/// The matrix columns index the ordered reads or fragments of one sample.
pub struct EvidenceLikelihoods<'a, E> {
    pub matrix: LikelihoodMatrix<'a>,
    pub evidence: &'a [E],
}
impl<E> EvidenceLikelihoods<'_, E> {
    fn check(&self, n: usize) -> HtsResult<()> {
        if self.matrix.numberOfAlleles() as usize != n
            || self.matrix.evidenceCount() as usize != self.evidence.len()
        {
            return Err(Failure(
                3,
                "Inconsistent allele or evidence dimensions".into(),
            ));
        }
        Ok(())
    }
}

pub fn haplotypeAlignmentTiebreakingPriority(h: &crate::haplotype::Haplotype) -> f64 {
    let referenceTerm = i32::from(h.isReference());
    let cigarTerm = h.getCigar().map_or(0, |c| 1 - c.len() as i32);
    f64::from(referenceTerm) + f64::from(cigarTerm)
}

fn setReadTag(env: &mut JNIEnv, read: &GlobalRef, key: &JObject, value: &JObject) -> HtsResult<()> {
    invoke!(
        env,
        read.as_obj(),
        "setAttribute",
        "(Ljava/lang/String;Ljava/lang/Object;)V",
        &[key.into(), value.into()]
    )?;
    Ok(())
}

pub fn annotateReadLikelihoodsWithRegions(
    env: &mut JNIEnv,
    haplotypes: &[SharedHaplotype],
    samples: &[EvidenceLikelihoods<'_, GlobalRef>],
    isNaturalLog: bool,
    callableRegion: &SimpleInterval,
) -> HtsResult<()> {
    let priorities: Vec<_> = haplotypes
        .iter()
        .map(|h| haplotypeAlignmentTiebreakingPriority(&h.borrow()))
        .collect();
    let mut bestHaplotypes = Vec::new();
    for sample in samples {
        sample.check(haplotypes.len())?;
        let best =
            bestAllelesBreakingTiesWithPriorities(env, sample.matrix, &priorities, isNaturalLog)?;
        bestHaplotypes.extend(sample.evidence.iter().zip(best.map(|x| x.allele)));
    }
    env.with_local_frame(6, |env| -> HtsResult<()> {
        let ar = env.new_string(ALIGNMENT_REGION_TAG)?;
        // AssemblyBasedCallerUtils sets AR in two passes, then CR for all reads.
        for _ in 0..2 {
            for (read, index) in &bestHaplotypes {
                let i = index.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
                let hap = haplotypes[i].borrow();
                let region = hap
                    .getGenomeLocation()
                    .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
                let value = env.auto_local(env.new_string(region.toString())?);
                setReadTag(env, read, &ar, &value)?;
            }
        }
        let cr = env.new_string(CALLABLE_REGION_TAG)?;
        for sample in samples {
            for read in sample.evidence {
                let value = env.auto_local(env.new_string(callableRegion.toString())?);
                setReadTag(env, read, &cr, &value)?;
            }
        }
        Ok(())
    })
}

fn appendSupportedAllele(
    env: &mut JNIEnv,
    read: &GlobalRef,
    tag: &JObject,
    vc: &JObject,
    allele: &JObject,
) -> HtsResult<()> {
    env.with_local_frame(12, |env| -> HtsResult<()> {
        let previous = invoke!(
            env,
            read.as_obj(),
            "getAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[tag.into()]
        )?
        .l()?;
        let prevAllelesString = if previous.is_null() {
            None
        } else {
            let old = invoke!(
                env,
                read.as_obj(),
                "getAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[tag.into()]
            )?
            .l()?;
            let value = if old.is_null() {
                env.new_string("null")?.into()
            } else if env.is_instance_of(&old, "[B")? {
                let charset = env
                    .get_static_field(
                        "java/nio/charset/StandardCharsets",
                        "UTF_8",
                        "Ljava/nio/charset/Charset;",
                    )?
                    .l()?;
                env.new_object(
                    "java/lang/String",
                    "([BLjava/nio/charset/Charset;)V",
                    &[(&old).into(), (&charset).into()],
                )?
            } else {
                invoke!(env, &old, "toString", "()Ljava/lang/String;", &[])?.l()?
            };
            Some(value)
        };
        let contig = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
        let pos = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        let idx = invoke!(
            env,
            vc,
            "getAlleleIndex",
            "(Lhtsjdk/variant/variantcontext/Allele;)I",
            &[allele.into()]
        )?
        .i()?;
        let suffix = env.new_string(format!(":{pos}={idx}"))?;
        let current = invoke!(
            env,
            &contig,
            "concat",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&suffix).into()]
        )?
        .l()?;
        if let Some(prev) = prevAllelesString {
            let sep = env.new_string(", ")?;
            let prefix = invoke!(
                env,
                prev,
                "concat",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&sep).into()]
            )?
            .l()?;
            let combined = invoke!(
                env,
                prefix,
                "concat",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&current).into()]
            )?
            .l()?;
            setReadTag(env, read, tag, &combined)
        } else {
            setReadTag(env, read, tag, &current)
        }
    })
}

pub fn annotateReadLikelihoodsWithSupportedAlleles(
    env: &mut JNIEnv,
    vc: &JObject,
    alleles: &JObject,
    samples: &[EvidenceLikelihoods<'_, GlobalRef>],
    isNaturalLog: bool,
) -> HtsResult<()> {
    annotateReadLikelihoodsWithSupportedAllelesForEvidence(
        env,
        vc,
        alleles,
        samples,
        isNaturalLog,
        std::slice::from_ref,
    )
}

/// Both the read and fragment overloads use the subset in JDK HashMap
/// iteration order. The output label uses the index in the unmodified VC.
pub fn annotateReadLikelihoodsWithSupportedAllelesForEvidence<E>(
    env: &mut JNIEnv,
    vc: &JObject,
    alleles: &JObject,
    samples: &[EvidenceLikelihoods<'_, E>],
    isNaturalLog: bool,
    readCollectionFunc: impl Fn(&E) -> &[GlobalRef],
) -> HtsResult<()> {
    env.with_local_frame(16, |env| -> HtsResult<()> {
        let selected = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let indices = crate::allele_likelihoods::singletonAlleleIndices(env, &selected, alleles)?;
        let n = invoke!(env, alleles, "size", "()I", &[])?.i()?;
        let mut bestAlleles = Vec::new();
        for sample in samples {
            sample.check(n as usize)?;
            let original = sample.matrix.rows();
            let rows: Vec<_> = indices.rows.iter().map(|&i| original[i]).collect();
            let subset = LikelihoodMatrix::new(&rows, sample.matrix.evidenceCount())?;
            let best = bestAllelesBreakingTies(env, subset, indices.reference, isNaturalLog)?;
            for (evidence, ba) in sample.evidence.iter().zip(best) {
                if ba.isInformative() {
                    if let Some(row) = ba.allele {
                        bestAlleles.push((evidence, indices.slots[row]));
                    }
                }
            }
        }
        let tag = env.new_string(SUPPORTED_ALLELES_TAG)?;
        for (evidence, slot) in bestAlleles {
            let a = invoke!(
                env,
                &selected,
                "get",
                "(I)Ljava/lang/Object;",
                &[slot.into()]
            )?
            .l()?;
            let allele = env.auto_local(a);
            for read in readCollectionFunc(evidence) {
                appendSupportedAllele(env, read, &tag, vc, &allele)?;
            }
        }
        Ok(())
    })
}

pub const EXT_COLLAPSED_TAG: &str = "XC";

pub struct AssemblyRead {
    pub(crate) read: LocusRead,
    pub(crate) mateStart: i32,
}
impl AssemblyRead {
    /// ReadThreadingAssembler strips soft clips from the corrected read list,
    /// after finalizeRegion has sorted reads and handled overlapping mates.
    pub fn hardClipSoftClippedBases(mut self) -> HtsResult<Self> {
        hardClipSoftClippedBases(&mut self.read)?;
        Ok(self)
    }
    pub fn getName(&self) -> &str {
        self.read.getName()
    }
    pub fn getSampleName(&self) -> Option<&str> {
        self.read.getSampleName()
    }
    pub fn getBases(&self) -> &[u8] {
        &self.read.bases
    }
    pub fn getBaseQualities(&self) -> &[u8] {
        &self.read.quals
    }
    pub fn getStart(&self) -> i32 {
        self.read.start
    }
    pub fn getEnd(&self) -> i32 {
        self.read.end
    }
    pub fn getCigarElements(&self) -> &[crate::cigar_utils::CigarElement] {
        &self.read.cigar
    }
}

pub struct AssemblyReadArguments {
    pub minBaseQualityScore: i8,
    pub dontUseSoftClippedBases: bool,
    pub overrideSoftclipFragmentCheck: bool,
    pub correctOverlappingBaseQualities: bool,
}
impl Default for AssemblyReadArguments {
    fn default() -> Self {
        Self {
            minBaseQualityScore: 10,
            dontUseSoftClippedBases: false,
            overrideSoftclipFragmentCheck: false,
            correctOverlappingBaseQualities: true,
        }
    }
}

fn HardClipAndPossiblyAddToCollection(
    region: &AssemblyRegion,
    entry: &mut AssemblyRead,
    validOrientation: bool,
) -> HtsResult<bool> {
    let read = &mut entry.read;
    if read.start > read.end {
        return Ok(false);
    }
    hardClipAdaptorSequence(read, entry.mateStart, validOrientation)?;
    if read.bases.is_empty() || !read.cigar.iter().any(|x| x.consumes_read_bases) {
        return Ok(false);
    }
    let span = region.getPaddedSpan();
    if read.contig != span.getContig() {
        return Ok(false);
    }
    hardClipToRegion(read, span.getStart(), span.getEnd())?;
    Ok(read.start <= read.end && !read.bases.is_empty())
}

fn cleanOverlappingReadPairs(reads: &mut [AssemblyRead]) -> HtsResult<()> {
    let mut by_sample = std::collections::BTreeMap::<String, Vec<usize>>::new();
    for (i, r) in reads.iter().enumerate() {
        let sample = r.getSampleName().ok_or_else(|| {
            Failure(
                3,
                "java.lang.NullPointerException: missing read sample".into(),
            )
        })?;
        by_sample.entry(sample.to_owned()).or_default().push(i);
    }
    for sample in by_sample.values() {
        for (i, j) in fragment_collection::create(reads, sample)? {
            let (left, right) = reads.split_at_mut(j);
            fragment_utils::adjustQualsOfOverlappingPairedFragments(
                &mut left[i].read,
                &mut right[0].read,
            )?;
        }
    }
    Ok(())
}

pub fn finalizeRegion(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    args: &AssemblyReadArguments,
) -> HtsResult<Vec<AssemblyRead>> {
    finalizeRegionWithTailClipping(env, region, args, false)
}

pub fn finalizeRegionWithTailClipping(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
) -> HtsResult<Vec<AssemblyRead>> {
    if region.isFinalized() {
        return finalizedReads(env, region);
    }
    Ok(prepareRegion(
        env,
        region,
        args,
        softClipLowQualityEnds,
        false,
        RegionOutput::Reads,
    )?
    .reads)
}

struct Prepared {
    reads: Vec<AssemblyRead>,
    records: Vec<GlobalRef>,
    pileup: Vec<GlobalRef>,
}
struct Clip {
    leading: i32,
    original: Option<(i32, i32)>,
}
type Pending<'a> = (&'a GlobalRef, Clip, AssemblyRead);

// AssemblyBasedCallerUtils.revertSoftClippedBases records both original
// alignment bounds even if the input CIGAR has no soft clips.
fn saveOriginalPosition(
    env: &mut JNIEnv,
    record: &GlobalRef,
    (start, end): (i32, i32),
) -> HtsResult<()> {
    use crate::reference_confidence_model::{
        ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG,
    };
    env.with_local_frame(8, |env| -> HtsResult<()> {
        for (name, pos) in [
            (ORIGINAL_SOFTCLIP_START_TAG, start),
            (ORIGINAL_SOFTCLIP_END_TAG, end),
        ] {
            let tag = env.new_string(name)?;
            let value = env
                .call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[pos.into()],
                )?
                .l()?;
            env.call_method(
                record.as_obj(),
                "setAttribute",
                "(Ljava/lang/String;Ljava/lang/Object;)V",
                &[(&tag).into(), (&value).into()],
            )?;
        }
        Ok(())
    })
}

// Materializing the primary SAM records does not require the independent
// hard-clipped reads used by pileup detection.
enum RegionOutput {
    Reads,
    #[cfg(feature = "jdk-math")]
    Records,
    RecordsWithPileup,
}

fn prepareRegion(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
    errorCorrectReads: bool,
    output: RegionOutput,
) -> HtsResult<Prepared> {
    let header = region.getHeader();
    let methods = env.with_local_frame(48, Methods::new)?;
    let minTailQuality = if errorCorrectReads {
        crate::haplotype_caller_engine::MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION
    } else {
        args.minBaseQualityScore.wrapping_sub(1)
    };
    let mut kept: Vec<Pending<'_>> = Vec::with_capacity(region.size());
    let withPileup = matches!(output, RegionOutput::RecordsWithPileup);
    let mut pileup = Vec::new();
    for original in region.readsSlice() {
        let item = env.with_local_frame(48, |env| -> HtsResult<_> {
            let obj = env.new_local_ref(original.as_obj())?;
            let mut data = ReadData::new(env, &methods, obj)?;
            let Some(mut read) = LocusRead::fromRecord::<true>(&mut data, header)? else {
                return Ok(None);
            };
            let flags = getSAMFlagsForRead(&mut data)?;
            let paired = flags & 9 == 1;
            let mateStart = if paired {
                invoke!(data.env, &data.obj, "getMateAlignmentStart", "()I", &[])?.i()?
            } else {
                0
            };
            let leading = crate::clipping_op::leadingHardClip(&read);
            let annotation = withPileup.then(|| read.clone());
            let mut clip = Clip {
                leading,
                original: None,
            };
            if args.dontUseSoftClippedBases
                || (!args.overrideSoftclipFragmentCheck
                    && hasWellDefinedFragmentSize(&mut data, read.fragmentLength)?.is_none())
            {
                hardClipSoftClippedBases(&mut read)?;
            } else {
                clip.original = Some((read.start, read.end));
                revertSoftClippedBases(&mut read)?;
            }
            if softClipLowQualityEnds {
                softClipLowQualEnds(&mut read, minTailQuality)?;
            } else {
                hardClipLowQualEnds(&mut read, minTailQuality)?;
            }
            let mut item = AssemblyRead { read, mateStart };
            let opposite = paired && matches!(flags & 48, 16 | 32);
            let keep = HardClipAndPossiblyAddToCollection(region, &mut item, opposite)?;
            if let Some(mut read) = annotation {
                hardClipSoftClippedBases(&mut read)?;
                hardClipLowQualEnds(&mut read, minTailQuality)?;
                let mut hard = AssemblyRead { read, mateStart };
                if HardClipAndPossiblyAddToCollection(region, &mut hard, opposite)? {
                    pileup.push((
                        original,
                        Clip {
                            leading,
                            original: None,
                        },
                        hard,
                    ));
                }
            }
            Ok(keep.then_some((clip, item)))
        })?;
        if let Some((leading, item)) = item {
            kept.push((original, leading, item));
        }
    }
    let comparator = ReadCoordinateComparator::new(env, header)?;
    sortRecords(env, &comparator, &mut kept)?;
    if withPileup {
        sortRecords(env, &comparator, &mut pileup)?;
    }
    let (orig, mut reads): (Vec<_>, Vec<_>) =
        kept.into_iter().map(|(r, n, item)| ((r, n), item)).unzip();
    if args.correctOverlappingBaseQualities {
        cleanOverlappingReadPairs(&mut reads)?;
    }
    let hard = if withPileup {
        let (origPileup, mut hard): (Vec<_>, Vec<_>) = pileup
            .into_iter()
            .map(|(r, n, item)| ((r, n), item))
            .unzip();
        if args.correctOverlappingBaseQualities {
            cleanOverlappingReadPairs(&mut hard)?;
        }
        Some((hard, origPileup))
    } else {
        None
    };
    let mut copies =
        |data: &[AssemblyRead], original: Vec<(&GlobalRef, Clip)>| -> HtsResult<Vec<_>> {
            data.iter()
                .zip(original)
                .map(|(r, (obj, n))| {
                    let record = crate::clipping_op::copyClippedRecord(
                        env,
                        &methods,
                        obj.as_obj(),
                        &r.read,
                        n.leading,
                    )?;
                    if let Some(bounds) = n.original {
                        saveOriginalPosition(env, &record, bounds)?;
                    }
                    Ok(record)
                })
                .collect()
        };
    let records = if !matches!(output, RegionOutput::Reads) {
        copies(&reads, orig)?
    } else {
        vec![]
    };
    Ok(Prepared {
        reads,
        records,
        pileup: match hard {
            Some((reads, original)) => copies(&reads, original)?,
            None => Vec::new(),
        },
    })
}

fn sortRecords(
    env: &mut JNIEnv,
    comparator: &ReadCoordinateComparator,
    kept: &mut [Pending<'_>],
) -> HtsResult<()> {
    let mut error = None;
    // All records overlap this contig. Clipping may move the coordinate but
    // leaves every tie-break field in the original HTSJDK object unchanged.
    kept.sort_by(|(a, _, x), (b, _, y)| {
        x.getStart().cmp(&y.getStart()).then_with(|| {
            if error.is_some() {
                return std::cmp::Ordering::Equal;
            }
            match comparator.compareAfterCoordinates(env, a.as_obj(), b.as_obj()) {
                Ok(order) => order.cmp(&0),
                Err(e) => {
                    error = Some(e);
                    std::cmp::Ordering::Equal
                }
            }
        })
    });
    if let Some(error) = error {
        return Err(error);
    }
    Ok(())
}

pub(crate) fn finalizedReads(env: &mut JNIEnv, region: &AssemblyRegion) -> HtsResult<Vec<AssemblyRead>> {
    projectReads(env, region, region.readsSlice())
}

pub(crate) fn projectReads(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    records: &[GlobalRef],
) -> HtsResult<Vec<AssemblyRead>> {
    let methods = env.with_local_frame(48, Methods::new)?;
    let mut reads = Vec::with_capacity(records.len());
    for original in records {
        env.with_local_frame(48, |env| -> HtsResult<()> {
            let obj = env.new_local_ref(original.as_obj())?;
            let mut data = ReadData::new(env, &methods, obj)?;
            if let Some(read) = LocusRead::fromRecord::<true>(&mut data, region.getHeader())? {
                let mateStart =
                    invoke!(data.env, &data.obj, "getMateAlignmentStart", "()I", &[])?.i()?;
                reads.push(AssemblyRead { read, mateStart });
            }
            Ok(())
        })?;
    }
    Ok(reads)
}

/// Maintain the second hard-clipped pileup used by HC annotations. A second
/// invocation leaves all previously installed records untouched.
pub fn finalizeRegionForAssembly(
    env: &mut JNIEnv,
    region: &mut AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
) -> HtsResult<Option<Vec<AssemblyRead>>> {
    finalizeRegionForCorrection(env, region, args, softClipLowQualityEnds, false)
}

fn finalizeRegionForCorrection(
    env: &mut JNIEnv,
    region: &mut AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
    errorCorrectReads: bool,
) -> HtsResult<Option<Vec<AssemblyRead>>> {
    if region.isFinalized() {
        return Ok(None);
    }
    let prepared = prepareRegion(
        env,
        region,
        args,
        softClipLowQualityEnds,
        errorCorrectReads,
        RegionOutput::RecordsWithPileup,
    )?;
    region.clearReads();
    for r in prepared.records {
        region.add(env, r)?;
    }
    region.addHardClippedPileupReads(env, prepared.pileup)?;
    region.setFinalized(true);
    Ok(Some(prepared.reads))
}

use crate::{
    assembly_result_set::AssemblyResultSet, haplotype::Haplotype,
    read_threading_assembler::ReadThreadingAssembler, reference_data_source::ReferenceDataSource,
    simple_interval::SimpleInterval, smith_waterman::Parameters,
};
pub const MINIMUM_READ_LENGTH_AFTER_TRIMMING: i32 = 10;

/// Rows correspond to SampleList.asListOfSamples, including empty lists.
/// Never use map iteration order as the PairHMM sample index.
#[cfg(feature = "jdk-math")]
pub(crate) fn splitReadsBySample(
    env: &mut JNIEnv,
    methods: &Methods,
    samplesList: &impl crate::sample_list::SampleList,
    header: &jni::objects::JObject,
    reads: Vec<GlobalRef>,
) -> HtsResult<Vec<Vec<GlobalRef>>> {
    let mut groups = vec![Vec::new(); samplesList.numberOfSamples() as usize];
    let missing = || {
        Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.util.List.add(Object)\" because the return value of \"java.util.Map.get(Object)\" is null".into())
    };
    let mut name = Vec::new();
    for read in reads {
        let index = env.with_local_frame(12, |env| -> HtsResult<usize> {
            let obj = env.new_local_ref(&read)?;
            let mut rec = ReadData::new(env, methods, obj)?;
            let rg = rec.getSAMReadGroupRecord(header)?;
            if rg.is_null() {
                return Err(missing());
            }
            let sample = invoke!(rec.env, &rg, "getSample", "()Ljava/lang/String;", &[])?.l()?;
            if sample.is_null() {
                return Err(missing());
            }
            let key = jni::objects::JString::from(sample);
            let value = rec.readString(&key)?;
            let decoded: std::borrow::Cow<'_, str> = (&value).into();
            name.clear();
            name.extend(decoded.encode_utf16());
            let index = samplesList
                .indexOfSample(Some(&name))
                .map_err(|_| missing())?;
            usize::try_from(index).map_err(|_| missing())
        })?;
        groups.get_mut(index).ok_or_else(missing)?.push(read);
    }
    Ok(groups)
}

pub const REFERENCE_PADDING_FOR_ASSEMBLY: i32 = 500;
pub const DETERMINE_COLLAPSE_THRESHOLD: i32 = -1;

fn determineFlowAssemblyColapseHmer(env: &mut JNIEnv, readsHeader: &JObject) -> HtsResult<i32> {
    use crate::java_stack_trace::Site;
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils";
    env.with_local_frame(16, |env| -> HtsResult<_> {
        let groups = invoke!(env, readsHeader, "getReadGroups", "()Ljava/util/List;", &[])?.l()?;
        let iter = invoke!(env, &groups, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut result = 0;
        while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
            let group = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let group = env.auto_local(group);
            let info = crate::flow_based_read_utils::ReadGroupInfo::new(env, &group)
                .map_err(|e| e.at_runtime(&[
                    Site::new(OWNER, "determineFlowAssemblyColapseHmer", "AssemblyBasedCallerUtils.java", 422),
                    Site::new(OWNER, "assembleReads", "AssemblyBasedCallerUtils.java", 372),
                    Site::new(
                        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine",
                        "callRegion", "HaplotypeCallerEngine.java", 782,
                    ),
                ]))?;
            result = result.max(info.maxClass);
        }
        Ok(result)
    })
}
pub fn getPaddedReferenceLoc(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    referencePadding: i32,
    reference: &dyn ReferenceDataSource,
) -> HtsResult<SimpleInterval> {
    region.paddedReferenceInterval(env, reference, referencePadding)
}
pub fn createReferenceHaplotype(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    paddedReferenceLoc: &SimpleInterval,
    reference: &mut dyn ReferenceDataSource,
) -> HtsResult<Haplotype> {
    let bases = region.getAssemblyRegionReference(env, reference)?;
    crate::reference_confidence_model::createReferenceHaplotype(
        env,
        region,
        &bases,
        paddedReferenceLoc,
    )
}

/// Standard HC read threading, including optional correction and homopolymer collapse.
/// This is invoked after the caller has handled empty and inactive regions.
pub fn assembleReads(
    env: &mut JNIEnv,
    region: AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
    reference: &mut dyn ReferenceDataSource,
    assemblyEngine: &ReadThreadingAssembler,
    haplotypeToReferenceSWParameters: Parameters,
) -> HtsResult<AssemblyResultSet> {
    assembleReadsWithAligner(env, region, args, softClipLowQualityEnds, reference, assemblyEngine, haplotypeToReferenceSWParameters, None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assembleReadsWithAligner(
    env: &mut JNIEnv,
    mut region: AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
    reference: &mut dyn ReferenceDataSource,
    assemblyEngine: &ReadThreadingAssembler,
    haplotypeToReferenceSWParameters: Parameters,
    aligner: Option<&mut crate::smith_waterman_aligner::SmithWatermanAligner>,
) -> HtsResult<AssemblyResultSet> {
    // Tail clipping follows the flag even when log odds select the pileup corrector.
    let projection = finalizeRegionForCorrection(
        env,
        &mut region,
        args,
        softClipLowQualityEnds,
        assemblyEngine.errorCorrectReads,
    )?;
    let full = region.getAssemblyRegionReferenceWithPadding(
        env,
        reference,
        REFERENCE_PADDING_FOR_ASSEMBLY,
    )?;
    let loc = getPaddedReferenceLoc(env, &region, REFERENCE_PADDING_FOR_ASSEMBLY, reference)?;
    let haplotype = createReferenceHaplotype(env, &region, &loc, reference)?;
    // The pinned caller constructs a fresh counter here, without addReadsToKmers.
    let corrector = if assemblyEngine.pileupErrorCorrectionLogOdds == f64::NEG_INFINITY
        && assemblyEngine.errorCorrectReads
    {
        use crate::java_stack_trace::Site;
        let nearby = crate::nearby_kmer_error_corrector::NearbyKmerErrorCorrector::new(
            env,
            assemblyEngine.kmerLengthForReadErrorCorrection,
            crate::haplotype_caller_engine::MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION,
            assemblyEngine.minObservationsForKmerToBeSolid,
            false,
            &full,
        )
        .map_err(|error| {
            error.at_runtime(&[
                Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils",
                    "assembleReads",
                    "AssemblyBasedCallerUtils.java",
                    359,
                ),
                Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine",
                    "callRegion",
                    "HaplotypeCallerEngine.java",
                    782,
                ),
            ])
        })?;
        Some(nearby)
    } else {
        None
    };
    use crate::long_homopolymer_haplotype_collapsing_engine::LongHomopolymerHaplotypeCollapsingEngine;
    let full: Rc<[u8]> = full.into();
    let mut collapseHmerSize = assemblyEngine.flowAssemblyCollapseHKerSize;
    if collapseHmerSize == DETERMINE_COLLAPSE_THRESHOLD {
        collapseHmerSize = determineFlowAssemblyColapseHmer(env, region.getHeader())?;
    }
    let mut haplotypeCollapsing = None;
    if collapseHmerSize > 0 {
        // HaplotypeCallerEngine shares its logger across regions. Keep the JNI
        // reference on this traversal so it cannot outlive the caller's JVM.
        let cache = &assemblyEngine.collapseLogger;
        let logger = if let Some(logger) = cache.get() {
            logger
        } else {
            let logger = env.with_local_frame(8, |env| {
                let local = crate::logging_utils::getLogger(
                    env,
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine",
                )?;
                env.new_global_ref(local)
            })?;
            cache.get_or_init(|| logger)
        };
        if LongHomopolymerHaplotypeCollapsingEngine::needsCollapsing(
            env, haplotype.getBases(), collapseHmerSize, logger.as_obj(),
        )? {
            haplotypeCollapsing = Some(LongHomopolymerHaplotypeCollapsingEngine::new(
                env, collapseHmerSize, assemblyEngine.flowAssemblyCollapsePartialMode,
                full.clone(), &loc, logger.as_obj(), false, haplotypeToReferenceSWParameters,
            )?);
        }
    }
    assemblyEngine.runLocalAssemblyForRegion(
        env,
        (std::rc::Rc::new(region), projection),
        corrector,
        haplotype,
        full,
        loc,
        haplotypeCollapsing,
        haplotypeToReferenceSWParameters,
        aligner,
    )
}

use crate::{
    called_haplotypes::CalledHaplotypeSet,
    gatk_vcf_constants::{HAPLOTYPE_CALLER_PHASING_GT_KEY, HAPLOTYPE_CALLER_PHASING_ID_KEY},
    haplotype_event::same,
};
use jni::objects::JObject;
use std::{cell::RefCell, collections::BTreeSet, rc::Rc};

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhaseGroup {
    PHASE_01,
    PHASE_10,
}
impl PhaseGroup {
    pub fn getDescription(self) -> &'static str {
        match self {
            Self::PHASE_01 => "0|1",
            Self::PHASE_10 => "1|0",
        }
    }
    pub fn getAltAlleleIndex(self) -> i32 {
        i32::from(self == Self::PHASE_01)
    }
    fn opposite(self) -> Self {
        match self {
            Self::PHASE_01 => Self::PHASE_10,
            Self::PHASE_10 => Self::PHASE_01,
        }
    }
}

fn listElement<'j>(env: &mut JNIEnv<'j>, list: &JObject, index: usize) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        list,
        "get",
        "(I)Ljava/lang/Object;",
        &[(index as i32).into()]
    )?
    .l()?)
}

fn isSiteSpecificAltAllele(env: &mut JNIEnv, a: &JObject) -> HtsResult<bool> {
    if invoke!(env, a, "isReference", "()Z", &[])?.z()?
        || invoke!(env, a, "isNonRefAllele", "()Z", &[])?.z()?
    {
        return Ok(false);
    }
    let star = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "SPAN_DEL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let star = env.auto_local(star);
    Ok(!same(env, &star, a)?)
}

fn isBiallelicWithOneSiteSpecificAlternateAllele(
    env: &mut JNIEnv,
    call: &JObject,
) -> HtsResult<bool> {
    let alts = invoke!(env, call, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
    let alts = env.auto_local(alts);
    let n = invoke!(env, &*alts, "size", "()I", &[])?.i()?;
    let mut count = 0;
    for index in 0..n {
        let a = listElement(env, &alts, index as usize)?;
        let a = env.auto_local(a);
        if isSiteSpecificAltAllele(env, &a)? {
            count += 1;
        }
    }
    Ok(count == 1)
}

fn getSiteSpecificAlternateAllele<'j>(
    env: &mut JNIEnv<'j>,
    call: &JObject,
) -> HtsResult<JObject<'j>> {
    let alts = invoke!(env, call, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
    let alts = env.auto_local(alts);
    let n = invoke!(env, &*alts, "size", "()I", &[])?.i()?;
    for index in 0..n {
        let a = listElement(env, &alts, index as usize)?;
        let a = env.auto_local(a);
        if isSiteSpecificAltAllele(env, &a)? {
            return Ok(a.forget());
        }
    }
    Ok(JObject::null())
}

fn missingEventMap() -> Failure {
    Failure(
        3,
        concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"org.broadinstitute.hellbender.utils.haplotype.EventMap.getEvents()\" ",
            "because the return value of ",
            "\"org.broadinstitute.hellbender.utils.haplotype.Haplotype.getEventMap()\" is null"
        )
        .into(),
    )
}

/// Haplotype IDs index the called set in its JDK traversal order. The call
/// keys retain HTSJDK object equality even if a list repeats a context.
pub struct HaplotypeMapping {
    pub support: Vec<BTreeSet<usize>>,
    keys: Vec<usize>,
}
pub type PhaseSetMapping = Vec<Option<(usize, PhaseGroup)>>;

pub fn constructHaplotypeMapping(
    env: &mut JNIEnv,
    originalCalls: &JObject,
    calledHaplotypes: &CalledHaplotypeSet,
) -> HtsResult<HaplotypeMapping> {
    let n = invoke!(env, originalCalls, "size", "()I", &[])?.i()?;
    let lookup = env.new_object("java/util/HashMap", "(I)V", &[n.into()])?;
    let lookup = env.auto_local(lookup);
    let mut support = Vec::with_capacity(n as usize);
    let mut keys = Vec::with_capacity(n as usize);
    let mut ordered = None;
    for i in 0..n {
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let vc = listElement(env, originalCalls, i as usize)?;
            let mut withAlt = BTreeSet::new();
            if isBiallelicWithOneSiteSpecificAlternateAllele(env, &vc)? {
                let alt = getSiteSpecificAlternateAllele(env, &vc)?;
                let start = invoke!(env, &vc, "getStart", "()I", &[])?.i()?;
                let haps = match &ordered {
                    Some(v) => v,
                    None => ordered.insert(calledHaplotypes.ordered(env)?),
                };
                for (index, h) in haps.iter().enumerate() {
                    let h = h.borrow();
                    let map = h.getEventMap().ok_or_else(missingEventMap)?;
                    for event in map.getEvents() {
                        if event.getStart() == start && same(env, event.altAllele(), &alt)? {
                            withAlt.insert(index);
                            break;
                        }
                    }
                }
            }
            let ix = crate::gvcf_block::boxed(env, i)?;
            let existing = invoke!(
                env,
                &*lookup,
                "putIfAbsent",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&vc).into(), (&ix).into()]
            )?
            .l()?;
            keys.push(if existing.is_null() {
                i as usize
            } else {
                invoke!(env, &existing, "intValue", "()I", &[])?.i()? as usize
            });
            support.push(withAlt);
            Ok(())
        })?;
    }
    Ok(HaplotypeMapping { support, keys })
}

pub fn constructPhaseSetMapping(mapping: &HaplotypeMapping) -> PhaseSetMapping {
    let n = mapping.support.len();
    let total = mapping
        .support
        .iter()
        .flatten()
        .copied()
        .collect::<BTreeSet<_>>()
        .len();
    let mut groups: PhaseSetMapping = vec![None; n];
    let mut next = 0;
    for (i, call) in mapping.support.iter().enumerate().take(n.saturating_sub(1)) {
        if call.is_empty() {
            continue;
        }
        let mut available = call.clone();
        let left = mapping.keys[i];
        for (j, comp) in mapping.support.iter().enumerate().skip(i + 1) {
            if comp.is_empty() {
                continue;
            }
            let right = mapping.keys[j];
            let together = call == comp
                || (call.len() == total && available.is_superset(comp))
                || comp.len() == total;
            if !together && (call.len() + comp.len() != total || !call.is_disjoint(comp)) {
                continue;
            }
            if let Some((group, phase)) = groups[left] {
                if groups[right].is_none() {
                    groups[right] = Some((group, if together { phase } else { phase.opposite() }));
                }
            } else {
                // A previously assigned comparison with an unassigned call
                // means that the collection cannot be consistently phased.
                if groups[right].is_some() {
                    return vec![None; n];
                }
                groups[left] = Some((next, PhaseGroup::PHASE_01));
                groups[right] = Some((
                    next,
                    if together {
                        PhaseGroup::PHASE_01
                    } else {
                        PhaseGroup::PHASE_10
                    },
                ));
                if together {
                    available.retain(|h| comp.contains(h));
                }
                next += 1;
            }
        }
    }
    mapping.keys.iter().map(|&key| groups[key]).collect()
}

fn createUniqueID<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    let position = crate::gvcf_block::boxed(env, start)?;
    let r = invoke!(
        env,
        vc,
        "getReference",
        "()Lhtsjdk/variant/variantcontext/Allele;",
        &[]
    )?
    .l()?;
    let reference = invoke!(env, &r, "getDisplayString", "()Ljava/lang/String;", &[])?.l()?;
    let a = invoke!(
        env,
        vc,
        "getAlternateAllele",
        "(I)Lhtsjdk/variant/variantcontext/Allele;",
        &[0.into()]
    )?
    .l()?;
    let alt = invoke!(env, &a, "getDisplayString", "()Ljava/lang/String;", &[])?.l()?;
    Ok(crate::logging_utils::formatJava(env, "%d_%s_%s", &[&position, &reference, &alt])?.into())
}

fn phaseVC<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    id: &JObject,
    group: PhaseGroup,
    phaseSetID: i32,
) -> HtsResult<JObject<'j>> {
    let phased = env.new_object("java/util/ArrayList", "()V", &[])?;
    let genotypes = invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[]
    )?
    .l()?;
    let iter = invoke!(env, &genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(32, |env| -> HtsResult<()> {
            let g = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let alleles = invoke!(env, &g, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            let newAlleles = env.new_object(
                "java/util/ArrayList",
                "(Ljava/util/Collection;)V",
                &[(&alleles).into()],
            )?;
            if invoke!(env, &g, "isHet", "()Z", &[])?.z()? {
                let alt = listElement(env, &newAlleles, group.getAltAlleleIndex() as usize)?;
                if !isSiteSpecificAltAllele(env, &alt)? {
                    env.call_static_method(
                        "java/util/Collections",
                        "reverse",
                        "(Ljava/util/List;)V",
                        &[(&newAlleles).into()],
                    )?;
                }
            }
            let gb = env.new_object(
                "htsjdk/variant/variantcontext/GenotypeBuilder",
                "(Lhtsjdk/variant/variantcontext/Genotype;)V",
                &[(&g).into()],
            )?;
            invoke!(
                env,
                &gb,
                "alleles",
                "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&newAlleles).into()]
            )?;
            invoke!(
                env,
                &gb,
                "phased",
                "(Z)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[true.into()]
            )?;
            phaseAttribute(env, &gb, HAPLOTYPE_CALLER_PHASING_ID_KEY, id)?;
            let gt = env.new_string(group.getDescription())?;
            phaseAttribute(env, &gb, HAPLOTYPE_CALLER_PHASING_GT_KEY, &gt)?;
            let ps = crate::gvcf_block::boxed(env, phaseSetID)?;
            phaseAttribute(env, &gb, "PS", &ps)?;
            let genotype = invoke!(
                env,
                &gb,
                "make",
                "()Lhtsjdk/variant/variantcontext/Genotype;",
                &[]
            )?
            .l()?;
            invoke!(
                env,
                &phased,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&genotype).into()]
            )?;
            Ok(())
        })?;
    }
    let builder = env.new_object(
        "htsjdk/variant/variantcontext/VariantContextBuilder",
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[vc.into()],
    )?;
    invoke!(
        env,
        &builder,
        "genotypes",
        "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&phased).into()]
    )?;
    Ok(invoke!(
        env,
        &builder,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()?)
}

fn phaseAttribute(
    env: &mut JNIEnv,
    builder: &JObject,
    name: &str,
    value: &JObject,
) -> HtsResult<()> {
    let key = env.new_string(name)?;
    invoke!(
        env,
        builder,
        "attribute",
        "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[(&key).into(), value.into()]
    )?;
    Ok(())
}

pub fn constructPhaseGroups<'j>(
    env: &mut JNIEnv<'j>,
    originalCalls: &JObject,
    phaseSetMapping: &PhaseSetMapping,
    indexTo: usize,
) -> HtsResult<JObject<'j>> {
    let phased = env.new_object(
        "java/util/ArrayList",
        "(Ljava/util/Collection;)V",
        &[originalCalls.into()],
    )?;
    for group in 0..indexTo {
        let indexes = phaseSetMapping
            .iter()
            .enumerate()
            .filter_map(|(i, p)| {
                p.filter(|(id, _)| *id == group)
                    .map(|(_, phase)| (i, phase))
            })
            .collect::<Vec<_>>();
        if indexes.len() < 2 {
            return Err(Failure(3,"java.lang.IllegalStateException: Somehow we have a group of phased variants that has fewer than 2 members".into()));
        }
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let first = listElement(env, originalCalls, indexes[0].0)?;
            let id = createUniqueID(env, &first)?;
            let start = invoke!(env, &first, "getStart", "()I", &[])?.i()?;
            for (index, phase) in indexes {
                env.with_local_frame(16, |env| -> HtsResult<()> {
                    let vc = listElement(env, originalCalls, index)?;
                    let updated = phaseVC(env, &vc, &id, phase, start)?;
                    invoke!(
                        env,
                        &phased,
                        "set",
                        "(ILjava/lang/Object;)Ljava/lang/Object;",
                        &[(index as i32).into(), (&updated).into()]
                    )?;
                    Ok(())
                })?;
            }
            Ok(())
        })?;
    }
    Ok(phased)
}

/// Physical phasing step for GenotypingCalls::finish.
pub fn phaseCalls<'j>(
    env: &mut JNIEnv<'j>,
    calls: &JObject,
    calledHaplotypes: &Rc<RefCell<CalledHaplotypeSet>>,
) -> HtsResult<JObject<'j>> {
    let haps = constructHaplotypeMapping(env, calls, &calledHaplotypes.borrow())?;
    let phases = constructPhaseSetMapping(&haps);
    let count = phases
        .iter()
        .flatten()
        .map(|p| p.0)
        .collect::<BTreeSet<_>>()
        .len();
    constructPhaseGroups(env, calls, &phases, count)
}

use crate::{
    assembly_result::SharedHaplotype, haplotype_caller_genotyping_engine::AlleleMapper,
    haplotype_event::Event,
};

pub fn getVariantsFromActiveHaplotypes<'j>(
    env: &mut JNIEnv<'j>,
    loc: i32,
    haplotypes: &[SharedHaplotype],
    includeSpanningEvents: bool,
) -> HtsResult<JObject<'j>> {
    let result = env.new_object("java/util/ArrayList", "()V", &[])?;
    // Hash and compare actual Event objects but emit in haplotype encounter order.
    let borrowed: Vec<_> = haplotypes.iter().map(|h| h.borrow()).collect();
    let mut seen = std::collections::HashMap::<i32, Vec<&Event>>::new();
    for (number, h) in borrowed.iter().enumerate() {
        let events = h.getEventMap().ok_or_else(missingEventMap)?;
        'event: for event in events.getOverlappingEvents(loc) {
            if !includeSpanningEvents && event.getStart() != loc {
                continue;
            }
            let bucket = seen.entry(event.hashCode(env)?).or_default();
            for prior in bucket.iter() {
                if std::ptr::eq(*prior, event) || event.equals(env, prior)? {
                    continue 'event;
                }
            }
            bucket.push(event);
            let vc = event.convertToVariantContext(env, &format!("HC{number}"))?;
            let vc = env.auto_local(vc);
            invoke!(
                env,
                &result,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*vc).into()]
            )?;
        }
    }
    Ok(result)
}

fn mapperIndex(
    env: &mut JNIEnv,
    mapper: &AlleleMapper,
    allele: &JObject,
) -> HtsResult<Option<usize>> {
    if !allele.is_null() {
        for (i, (key, _)) in mapper.iter().enumerate() {
            if same(env, allele, key.as_obj())? {
                return Ok(Some(i));
            }
        }
    }
    Ok(None)
}

pub fn createAlleleMapper(
    env: &mut JNIEnv,
    mergedVC: &JObject,
    loc: i32,
    haplotypes: &[SharedHaplotype],
    emitSpanningDels: bool,
) -> HtsResult<AlleleMapper> {
    let reference = invoke!(
        env,
        mergedVC,
        "getReference",
        "()Lhtsjdk/variant/variantcontext/Allele;",
        &[]
    )?
    .l()?;
    let reference = env.auto_local(reference);
    let mut result: AlleleMapper = vec![(env.new_global_ref(&*reference)?, Vec::new())];
    let alts = invoke!(
        env,
        mergedVC,
        "getAlternateAlleles",
        "()Ljava/util/List;",
        &[]
    )?
    .l()?;
    let alts = env.auto_local(alts);
    let n = invoke!(env, &*alts, "size", "()I", &[])?.i()?;
    for i in 0..n {
        let alt = listElement(env, &alts, i as usize)?;
        let alt = env.auto_local(alt);
        if !invoke!(env, &*alt, "isSymbolic", "()Z", &[])?.z()? {
            result.push((env.new_global_ref(&*alt)?, Vec::new()));
        }
    }
    let mergedLength = invoke!(env, &*reference, "length", "()I", &[])?.i()?;
    // The standard Haplotype type never represents a partially determined haplotype.
    for h in haplotypes {
        let borrowed = h.borrow();
        let overlaps = borrowed
            .getEventMap()
            .ok_or_else(missingEventMap)?
            .getOverlappingEvents(loc);
        if overlaps.is_empty() {
            result[0].1.push(h.clone());
            continue;
        }
        for event in overlaps {
            if event.getStart() != loc {
                let index = if emitSpanningDels {
                    let star = env
                        .get_static_field(
                            "htsjdk/variant/variantcontext/Allele",
                            "SPAN_DEL",
                            "Lhtsjdk/variant/variantcontext/Allele;",
                        )?
                        .l()?;
                    let star = env.auto_local(star);
                    match mapperIndex(env, &result, &star)? {
                        Some(index) => index,
                        None => {
                            result.push((env.new_global_ref(&*star)?, Vec::new()));
                            result.len() - 1
                        }
                    }
                } else {
                    0
                };
                result[index].1.push(h.clone());
                break;
            }
            let original = invoke!(env, event.refAllele(), "length", "()I", &[])?.i()?;
            let index = match original.cmp(&mergedLength) {
                std::cmp::Ordering::Greater => continue,
                std::cmp::Ordering::Equal => mapperIndex(env, &result, event.altAllele())?,
                std::cmp::Ordering::Less => env.with_local_frame(12, |env| -> HtsResult<_> {
                    let alt = event.altAllele();
                    let single = env
                        .call_static_method(
                            "java/util/Collections",
                            "singletonList",
                            "(Ljava/lang/Object;)Ljava/util/List;",
                            &[alt.into()],
                        )?
                        .l()?;
                    let map = crate::gatk_variant_context_utils::createAlleleMapping(
                        env,
                        &reference,
                        event.refAllele(),
                        &single,
                    )?;
                    let extended = invoke!(
                        env,
                        &map,
                        "get",
                        "(Ljava/lang/Object;)Ljava/lang/Object;",
                        &[alt.into()]
                    )?
                    .l()?;
                    mapperIndex(env, &result, &extended)
                })?,
            };
            if let Some(i) = index {
                result[i].1.push(h.clone());
            }
        }
    }
    Ok(result)
}

/// Merge the ungenotyped HC events returned by getVariantsFromActiveHaplotypes
/// after replacement of spanning deletions. This is not a general VCF merge.
pub fn makeMergedVariantContext<'j>(env: &mut JNIEnv<'j>, vcs: &JObject) -> HtsResult<JObject<'j>> {
    if invoke!(env, vcs, "isEmpty", "()Z", &[])?.z()? {
        return Ok(JObject::null());
    }
    // The priority list is the list of input sources. Each HC<n> occupies
    // one contiguous run, so stable PRIORITIZE order is already given.
    crate::gatk_variant_context_utils::simpleMerge(env, vcs)
}

#[cfg(feature = "jdk-math")]
pub use read_realignment::{realignReadsToTheirBestHaplotype, ReadRealignments};
#[cfg(feature = "jdk-math")]
pub(crate) use read_realignment::realignReadsToHaplotypes;

#[cfg(feature = "jdk-math")]
mod read_realignment {
    use super::{
        bestAllelesBreakingTiesWithPriorities, haplotypeAlignmentTiebreakingPriority, invoke,
        Failure, GlobalRef, HtsResult, JNIEnv, LikelihoodMatrix,
    };
    use crate::{
        alignment_utils::createReadAlignedToRef, allele_likelihoods::SampleEvidenceLikelihoods,
        assembly_result_set::AssemblyResultSet, pairhmm_input_score_imputator::PairHMMReadAdapter,
        smith_waterman::Parameters, smith_waterman_aligner::SmithWatermanAligner,
    };

    pub struct ReadRealignments(GlobalRef);

    fn missing() -> Failure {
        Failure(3, "java.lang.NullPointerException".into())
    }

    pub fn realignReadsToTheirBestHaplotype(
        env: &mut JNIEnv,
        assembly: &AssemblyResultSet,
        reads: &[Vec<GlobalRef>],
        likelihoods: &[SampleEvidenceLikelihoods],
        aligner: &mut SmithWatermanAligner,
        parameters: Parameters,
    ) -> HtsResult<ReadRealignments> {
        realignReadsToHaplotypes(env, assembly, assembly.getHaplotypeList(), reads, likelihoods, aligner, parameters)
    }

    pub(crate) fn realignReadsToHaplotypes(
        env: &mut JNIEnv,
        assembly: &AssemblyResultSet,
        haplotypes: &[crate::assembly_result::SharedHaplotype],
        reads: &[Vec<GlobalRef>],
        likelihoods: &[SampleEvidenceLikelihoods],
        aligner: &mut SmithWatermanAligner,
        parameters: Parameters,
    ) -> HtsResult<ReadRealignments> {
        if reads.len() != likelihoods.len() {
            return Err(Failure(3, "Mismatched sample and likelihood counts".into()));
        }
        let reference = assembly
            .getReferenceHaplotype()
            .ok_or_else(missing)?
            .borrow();
        let referenceStart = assembly
            .getPaddedReferenceLoc()
            .ok_or_else(missing)?
            .getStart();
        let priorities = haplotypes
            .iter()
            .map(|h| haplotypeAlignmentTiebreakingPriority(&h.borrow()))
            .collect::<Vec<_>>();
        let mut bestAlleles = Vec::new();
        for (sample, records) in likelihoods.iter().zip(reads) {
            let rows = sample.rows().iter().map(Vec::as_slice).collect::<Vec<_>>();
            let matrix = LikelihoodMatrix::new(&rows, sample.evidence().len() as i32)
                .map_err(|e| Failure(3, e.into()))?;
            let best = bestAllelesBreakingTiesWithPriorities(env, matrix, &priorities, false)?;
            for (allele, &id) in best.zip(sample.evidence()) {
                bestAlleles.push((records.get(id).ok_or_else(missing)?, allele));
            }
        }
        env.with_local_frame(48, |env| {
            // The GATK adapters delegate equality and hashCode to SAMRecord.
            // Keep Java's last replacement for equal evidence, across all samples.
            let map = env.new_object(
                "java/util/HashMap",
                "(I)V",
                &[(bestAlleles.len() as i32).into()],
            )?;
            let adapter = PairHMMReadAdapter::new(env)?;
            for (original, best) in bestAlleles {
                let hap = haplotypes[best.allele.ok_or_else(missing)?].borrow();
                let replacement = createReadAlignedToRef(
                    env,
                    &adapter,
                    original,
                    &hap,
                    &reference,
                    referenceStart,
                    best.isInformative(),
                    aligner,
                    parameters,
                )?;
                let old = invoke!(
                    env,
                    &map,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[original.as_obj().into(), replacement.as_obj().into()]
                )?
                .l()?;
                env.delete_local_ref(old)?;
            }
            Ok(ReadRealignments(env.new_global_ref(map)?))
        })
    }

    impl ReadRealignments {
        /// PairHMM uses sample-local evidence IDs. Replace only active columns,
        /// leaving both the assembly reads and disqualified reads untouched.
        pub fn changeEvidence(
            &self,
            env: &mut JNIEnv,
            reads: &[Vec<GlobalRef>],
            likelihoods: &[SampleEvidenceLikelihoods],
        ) -> HtsResult<Vec<Vec<GlobalRef>>> {
            let mut changed = reads.to_vec();
            self.changeEvidenceInPlace(env, &mut changed, likelihoods)?;
            Ok(changed)
        }

        pub(crate) fn changeEvidenceInPlace(
            &self,
            env: &mut JNIEnv,
            reads: &mut [Vec<GlobalRef>],
            likelihoods: &[SampleEvidenceLikelihoods],
        ) -> HtsResult<()> {
            if reads.len() != likelihoods.len() {
                return Err(Failure(3, "Mismatched sample and likelihood counts".into()));
            }
            for (records, sample) in reads.iter_mut().zip(likelihoods) {
                for &id in sample.evidence() {
                    let original = records.get_mut(id).ok_or_else(missing)?;
                    let replacement = invoke!(
                        env,
                        self.0.as_obj(),
                        "get",
                        "(Ljava/lang/Object;)Ljava/lang/Object;",
                        &[original.as_obj().into()]
                    )?
                    .l()?;
                    if !replacement.is_null() {
                        let replacement = env.auto_local(replacement);
                        *original = env.new_global_ref(&*replacement)?;
                    }
                }
            }
            Ok(())
        }
    }
}

/// Match the change in allele length and the common alternate prefix.
/// The event and the merged call need not use the same reference padding.
fn allelesAreConsistent(
    env: &mut JNIEnv,
    ref1: &JObject,
    alt1: &JObject,
    ref2: &JObject,
    alt2: &JObject,
) -> HtsResult<bool> {
    if invoke!(env, alt1, "isSymbolic", "()Z", &[])?.z()?
        || invoke!(env, alt2, "isSymbolic", "()Z", &[])?.z()?
    {
        return Ok(false);
    }
    let length = |env: &mut JNIEnv, allele: &JObject| -> HtsResult<i32> {
        Ok(invoke!(env, allele, "length", "()I", &[])?.i()?)
    };
    let sizeDiff1 = length(env, alt1)?.wrapping_sub(length(env, ref1)?);
    let sizeDiff2 = length(env, alt2)?.wrapping_sub(length(env, ref2)?);
    if sizeDiff1 != sizeDiff2 {
        return Ok(false);
    }
    let (short, long) = if length(env, alt1)? < length(env, alt2)? {
        (alt1, alt2)
    } else {
        (alt2, alt1)
    };
    let bases = invoke!(env, long, "getBases", "()[B", &[])?.l()?;
    let n = length(env, short)?;
    let prefix = env
        .call_static_method(
            "java/util/Arrays",
            "copyOf",
            "([BI)[B",
            &[(&bases).into(), n.into()],
        )?
        .l()?;
    Ok(invoke!(env, short, "basesMatch", "([B)Z", &[(&prefix).into()])?.z()?)
}

/// Return the merged call's HTSJDK alleles, not the corresponding event alleles.
pub fn allelesConsistentWithGivenAlleles<'j>(
    env: &mut JNIEnv<'j>,
    givenAlleles: &[Event],
    mergedVC: &JObject,
) -> HtsResult<JObject<'j>> {
    if givenAlleles.is_empty() {
        return Ok(env
            .call_static_method(
                "java/util/Collections",
                "emptySet",
                "()Ljava/util/Set;",
                &[],
            )?
            .l()?);
    }
    env.with_local_frame_returning_local(12, |env| {
        let alts = invoke!(
            env,
            mergedVC,
            "getAlternateAlleles",
            "()Ljava/util/List;",
            &[]
        )?
        .l()?;
        let result = env.new_object("java/util/HashSet", "()V", &[])?;
        let n = invoke!(env, &alts, "size", "()I", &[])?.i()?;
        for i in 0..n {
            let alt = listElement(env, &alts, i as usize)?;
            let alt = env.auto_local(alt);
            for event in givenAlleles {
                let matched = env.with_local_frame(8, |env| {
                    let reference = invoke!(
                        env,
                        mergedVC,
                        "getReference",
                        "()Lhtsjdk/variant/variantcontext/Allele;",
                        &[]
                    )?
                    .l()?;
                    allelesAreConsistent(
                        env,
                        event.refAllele(),
                        event.altAllele(),
                        &reference,
                        &alt,
                    )
                })?;
                if matched {
                    invoke!(
                        env,
                        &result,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&*alt).into()]
                    )?;
                    break;
                }
            }
        }
        Ok(result)
    })
}

/// Expose active columns without copying likelihood values or SAMRecords.
/// A retained contiguous range borrows the pool. Sparse/reordered IDs need
/// only a projection of shared JNI handles, preserving object identity.
fn withGenotypingEvidence<'a>(
    samples: impl ExactSizeIterator<Item = (&'a [Vec<f64>], &'a [usize])>,
    readsBySample: &[&[GlobalRef]],
    annotate: impl FnOnce(&[EvidenceLikelihoods<'_, GlobalRef>]) -> HtsResult<()>,
) -> HtsResult<()> {
    use std::borrow::Cow;
    if samples.len() != readsBySample.len() {
        return Err(Failure(3, "Mismatched sample and likelihood counts".into()));
    }
    let mut rows = Vec::with_capacity(samples.len());
    let mut reads = Vec::with_capacity(samples.len());
    for (s, ((values, ids), &pool)) in samples.zip(readsBySample).enumerate() {
        let n = ids.len();
        rows.push(
            values
                .iter()
                .map(|row| {
                    row.get(..n).ok_or_else(|| {
                        Failure(3, "Read likelihood row shorter than active evidence".into())
                    })
                })
                .collect::<HtsResult<Vec<_>>>()?,
        );
        let start = ids.first().copied().unwrap_or(0);
        let records = if let Some(range) = pool
            .get(start..)
            .and_then(|rest| rest.get(..n))
            .filter(|_| ids.iter().enumerate().all(|(i, &id)| id == start + i))
        {
            Cow::Borrowed(range)
        } else {
            Cow::Owned(
                ids.iter()
                    .map(|&id| {
                        pool.get(id).cloned().ok_or_else(|| {
                            Failure(
                                3,
                                format!("Missing SAM record for sample {s} evidence {id}"),
                            )
                        })
                    })
                    .collect::<HtsResult<Vec<_>>>()?,
            )
        };
        reads.push(records);
    }
    let views = rows
        .iter()
        .zip(&reads)
        .map(|(row, records)| {
            Ok(EvidenceLikelihoods {
                matrix: LikelihoodMatrix::new(row, records.len() as i32)?,
                evidence: records.as_ref(),
            })
        })
        .collect::<HtsResult<Vec<_>>>()?;
    annotate(&views)
}

pub fn annotateGenotypingRegion(
    env: &mut JNIEnv,
    haplotypes: &[SharedHaplotype],
    source: &[crate::allele_likelihoods::SampleEvidenceLikelihoods],
    readsBySample: &[&[GlobalRef]],
    naturalLog: bool,
    active: &SimpleInterval,
) -> HtsResult<()> {
    withGenotypingEvidence(
        source.iter().map(|s| (s.rows(), s.evidence())),
        readsBySample,
        |samples| annotateReadLikelihoodsWithRegions(env, haplotypes, samples, naturalLog, active),
    )
}

pub fn annotateGenotypingSupport(
    env: &mut JNIEnv,
    call: &JObject,
    prepared: &crate::allele_likelihoods::GenotypingLikelihoods,
    readsBySample: &[&[GlobalRef]],
) -> HtsResult<()> {
    withGenotypingEvidence(
        prepared
            .samples
            .iter()
            .map(|s| (s.valuesByAllele(), s.sampleEvidence())),
        readsBySample,
        |samples| {
            env.with_local_frame(4, |env| {
                // The call may contain only a subset of the pre-trim matrix alleles.
                let alleles = env.new_object(
                    "java/util/ArrayList",
                    "(I)V",
                    &[(prepared.alleles.len() as i32).into()],
                )?;
                for a in &prepared.alleles {
                    invoke!(
                        env,
                        &alleles,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[a.as_obj().into()]
                    )?;
                }
                annotateReadLikelihoodsWithSupportedAlleles(
                    env,
                    call,
                    &alleles,
                    samples,
                    prepared.isNaturalLog,
                )
            })
        },
    )
}

/// The no-variation overload of finalizeRegion can omit the annotation pileup.
/// Already finalized regions retain their existing read collections.
#[cfg(feature = "jdk-math")]
pub(crate) fn finalizeRegionForReferenceModel(
    env: &mut JNIEnv,
    region: &mut AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
    errorCorrectReads: bool,
    usePileupDetection: bool,
) -> HtsResult<()> {
    if region.isFinalized() {
        return Ok(());
    }
    if usePileupDetection {
        finalizeRegionForCorrection(env, region, args, softClipLowQualityEnds, errorCorrectReads)?;
    } else {
        let ready = prepareRegion(
            env,
            region,
            args,
            softClipLowQualityEnds,
            errorCorrectReads,
            RegionOutput::Records,
        )?;
        region.clearReads();
        for read in ready.records {
            region.add(env, read)?;
        }
        region.setFinalized(true);
    }
    Ok(())
}

/// The singleton allele is the very same reference haplotype used by the
/// confidence model. Each sample has one log10 row, initially all +0.0.
#[cfg(feature = "jdk-math")]
pub struct DummyStratifiedReadMap<'a> {
    pub isNaturalLog: bool,
    pub allele: &'a crate::assembly_result::SharedHaplotype,
    pub samplesList: &'a crate::indexed_sample_list::IndexedSampleList,
    pub reads: Vec<Vec<GlobalRef>>,
    pub likelihoods: Vec<crate::allele_likelihoods::SampleEvidenceLikelihoods>,
}

#[cfg(feature = "jdk-math")]
pub(crate) fn createDummyStratifiedReadMap<'a>(
    env: &mut JNIEnv,
    methods: &Methods,
    refHaplotype: &'a crate::assembly_result::SharedHaplotype,
    samplesList: &'a crate::indexed_sample_list::IndexedSampleList,
    readsHeader: &JObject,
    region: &AssemblyRegion,
) -> HtsResult<DummyStratifiedReadMap<'a>> {
    let reads = splitReadsBySample(env, methods, samplesList, readsHeader, region.getReads())?;
    let likelihoods = reads
        .iter()
        .map(|sample| {
            crate::allele_likelihoods::SampleEvidenceLikelihoods::new(
                vec![vec![0.0; sample.len()]],
                sample.len(),
                Some(0),
            )
        })
        .collect::<HtsResult<_>>()?;
    Ok(DummyStratifiedReadMap {
        isNaturalLog: false,
        allele: refHaplotype,
        samplesList,
        reads,
        likelihoods,
    })
}

/// Re-sort realigned reads, then visit every position in the active span.
/// The visitor consumes each pileup while the locus iterator owns the reads.
/// Empty positions need an explicit pileup even for regions with no reads.
#[cfg(feature = "jdk-math")]
pub fn getPileupsOverReference(
    env: &mut JNIEnv,
    readsHeader: &JObject,
    activeRegionSpan: &SimpleInterval,
    evidence: &[usize],
    records: &[GlobalRef],
    sample: &str,
    mut visit: impl FnMut(
        &mut JNIEnv,
        &str,
        i32,
        &crate::read_pileup::ReadPileup<LocusRead>,
    ) -> HtsResult<()>,
) -> HtsResult<()> {
    use crate::{
        locus_iterator_by_state::LocusIteratorByState, read_pileup::ReadPileup,
        read_utils::getAssignedReferenceIndex, reference_confidence_model::ReferenceRead,
    };
    let mut reads = Vec::with_capacity(evidence.len());
    for &id in evidence {
        let record = records
            .get(id)
            .ok_or_else(|| Failure(3, format!("Missing evidence read {id}")))?;
        let index = getAssignedReferenceIndex(env, record.as_obj(), readsHeader)?;
        // Both unassigned indices compare equal, irrespective of alignment start.
        let start = if index == -1 {
            0
        } else {
            invoke!(env, record.as_obj(), "getAlignmentStart", "()I", &[])?.i()?
        };
        reads.push(((index == -1, index, start), record));
    }
    let comparator = ReadCoordinateComparator::new(env, readsHeader)?;
    let mut error = None;
    reads.sort_by(|(ka, a), (kb, b)| {
        ka.cmp(kb).then_with(|| {
            if error.is_some() {
                return std::cmp::Ordering::Equal;
            }
            match comparator.compareAfterCoordinates(env, a.as_obj(), b.as_obj()) {
                Ok(n) => n.cmp(&0),
                Err(e) => {
                    error = Some(e);
                    std::cmp::Ordering::Equal
                }
            }
        })
    });
    if let Some(e) = error {
        return Err(e);
    }
    let mut libs = LocusIteratorByState::withSamples(
        env,
        readsHeader,
        LocusIteratorByState::NO_DOWNSAMPLING,
        None,
        vec![Some(sample.to_owned())],
    )?;
    let mut positions = (activeRegionSpan.getStart()..=activeRegionSpan.getEnd()).peekable();
    let empty = ReadPileup::new(&[]);
    let contig = activeRegionSpan.getContig();
    let methods = env.with_local_frame(48, Methods::new)?;
    'pileups: {
        let mut emit =
            |env: &mut JNIEnv, name: &str, start: i32, pileup: &ReadPileup<LocusRead>| {
                while let Some(pos) = positions.next_if(|&pos| pos < start) {
                    visit(env, contig, pos, &empty)?;
                }
                if positions.next_if_eq(&start).is_some() {
                    visit(env, name, start, pileup)?;
                }
                Ok(())
            };
        let end = activeRegionSpan.getEnd();
        let mut previousStart = None;
        for ((unassigned, _, start), record) in reads {
            // A later start cannot contribute before that coordinate. Peek at
            // the sorted key first, so a complete lookahead needs no new read.
            // Unassigned keys have no usable start; retain the record path.
            if !unassigned
                && start > end
                && previousStart != Some(start)
                && libs.advanceReference(env, Some(start), end, &mut emit)?
            {
                break 'pileups;
            }
            let read = env.with_local_frame(48, |env| -> HtsResult<_> {
                let obj = env.new_local_ref(record)?;
                let mut data = ReadData::new(env, &methods, obj)?;
                let mut read =
                    LocusRead::fromRecord::<true>(&mut data, readsHeader)?.ok_or_else(|| {
                        Failure(
                            3,
                            "java.lang.IllegalArgumentException: Read is unmapped".into(),
                        )
                    })?;
                // The cache is scoped to this traversal. Dropping the iterator
                // removes the IDL data even if the next block reuses this read.
                read.confidence = Some(std::rc::Rc::new(ReferenceRead::new(record.clone())));
                Ok(read)
            })?;
            previousStart = Some(read.start);
            if libs.pushLocusReadUntil(env, read, end, &mut emit)? {
                break 'pileups;
            }
        }
        libs.advanceReference(env, None, end, &mut emit)?;
    }
    for pos in positions {
        visit(env, contig, pos, &empty)?;
    }
    Ok(())
}

#[cfg(feature = "jdk-math")]
use crate::{
    likelihood_engine_argument_collection::LikelihoodEngineArgumentCollection,
    pairhmm_likelihood_calculation_engine::{OrdinaryPairHMM, PairHMMArguments, ReadLikelihoodOptions},
};

#[cfg(feature = "jdk-math")]
pub(crate) fn createBamWriter(
    env: &mut JNIEnv,
    args: &crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    createBamOutIndex: bool,
    createBamOutMD5: bool,
    header: &JObject,
) -> HtsResult<Option<crate::haplotype_bam_writer::HaplotypeBAMWriter>> {
    use crate::java_stack_trace::{CallerScope, Site};
    let Some(name) = &args.bamOutputPath else { return Ok(None) };
    let caller = Site::new(
        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils",
        "createBamWriter", "AssemblyBasedCallerUtils.java", 296,
    );
    let _scope = CallerScope::enter(&[caller]);
    env.with_local_frame(24, |env| {
        let value = crate::reference_types::text(env, name.as_obj(), "toString")?;
        let path = crate::io_utils::getPath(env, &value)?;
        crate::haplotype_bam_writer::HaplotypeBAMWriter::new(
            env, args.bamWriterType, &path, createBamOutIndex, createBamOutMD5, header,
        ).map(Some)
    }).map_err(|error| error.at_runtime(&[caller]))
}

#[cfg(feature = "jdk-math")]
pub(crate) fn createAlleleLikelihoodWriter(
    env: &mut JNIEnv,
    args: &crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
) -> HtsResult<Option<crate::allele_likelihood_writer::AlleleLikelihoodWriter>> {
    use crate::java_stack_trace::{CallerScope, Site};
    let Some(name) = &args.alleleLikelihoodMatrixPath else { return Ok(None) };
    let caller = Site::new(
        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils",
        "createAlleleLikelihoodWriter", "AssemblyBasedCallerUtils.java", 302,
    );
    let _scope = CallerScope::enter(&[caller]);
    env.with_local_frame(32, |env| {
        let value = crate::reference_types::text(env, name.as_obj(), "toString")?;
        let path = crate::io_utils::getPath(env, &value)?;
        let interval = crate::simple_interval::SimpleInterval::parseJava(
            env, args.alleleLikelihoodMatrixInterval.as_ref().map(GlobalRef::as_obj),
        )?;
        crate::allele_likelihood_writer::AlleleLikelihoodWriter::new(env, &path, Some(interval))
            .map(Some)
    }).map_err(|error| error.at_runtime(&[caller]))
}

#[cfg(feature = "jdk-math")]
pub fn getGlobalMismatchingRateFromArgs(
    env: &mut JNIEnv,
    likelihoodArgs: &LikelihoodEngineArgumentCollection,
) -> HtsResult<f64> {
    let phred = likelihoodArgs.phredScaledGlobalReadMismappingRate;
    if phred < 0 {
        Ok(f64::NEG_INFINITY)
    } else {
        Ok(crate::quality_utils::qualToErrorProbLog10(env, f64::from(phred))?)
    }
}

/// The ordinary PairHMM overload. Flow engines have separate alignment
/// arguments and must never fall back to ordinary read scoring.
#[cfg(feature = "jdk-math")]
pub fn createLikelihoodCalculationEngine<'vm>(
    env: &mut JNIEnv,
    vm: &'vm jni::JavaVM,
    likelihoodArgs: &LikelihoodEngineArgumentCollection,
    handleSoftClips: bool,
) -> HtsResult<OrdinaryPairHMM<'vm>> {
    let log10globalReadMismappingRate = getGlobalMismatchingRateFromArgs(env, likelihoodArgs)?;
    if likelihoodArgs.likelihoodEngineImplementation
        != crate::read_likelihood_calculation_engine::Implementation::PairHMM
    {
        return Err(Failure(2, "Unsupported likelihood calculation engine.".into()));
    }
    let params = if likelihoodArgs.dontUseDragstrPairHMMScores {
        None
    } else {
        crate::dragstr_param_utils::parse(env, likelihoodArgs.dragstrParams.as_deref())?
    };
    let native = likelihoodArgs.pairHMMNativeArgs;
    // The PairHMM constructor checks hmmType after evaluating all arguments,
    // before validating the gap penalty or selecting a native implementation.
    if likelihoodArgs.pairHMMIsNull {
        use crate::java_stack_trace::Site;
        return Err(Failure(3, "java.lang.IllegalArgumentException: hmmType is null".into())
            .at_runtime(&[
                Site::new("org.broadinstitute.hellbender.utils.Utils", "nonNull", "Utils.java", 643),
                Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine",
                    "<init>", "PairHMMLikelihoodCalculationEngine.java", 133,
                ),
                Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils",
                    "createLikelihoodCalculationEngine", "AssemblyBasedCallerUtils.java", 269,
                ),
            ]));
    }
    let args = PairHMMArguments {
        pairHMM: likelihoodArgs.pairHMM,
        maxNumberOfThreads: native.pairHmmNativeThreads,
        useDoublePrecision: native.useDoublePrecision,
        gcpHMM: likelihoodArgs.gcpHMM,
        pcrErrorModel: likelihoodArgs.pcrErrorModel,
        baseQualityScoreThreshold: likelihoodArgs.BASE_QUALITY_SCORE_THRESHOLD,
        disableCapReadQualitiesToMapQ: likelihoodArgs.disableCapReadQualitiesToMapQ,
        options: ReadLikelihoodOptions {
            log10globalReadMismappingRate,
            symmetricallyNormalizeAllelesToReference: !likelihoodArgs.disableSymmetricallyNormalizeAllelesToReference,
            dynamicDisqualification: likelihoodArgs.enableDynamicReadDisqualification,
            expectedErrorRatePerBase: likelihoodArgs.expectedErrorRatePerBase,
            readDisqualificationScale: likelihoodArgs.readDisqualificationThresholdConstant,
        },
    };
    OrdinaryPairHMM::fromArguments(
        env, vm, &args, handleSoftClips, params, likelihoodArgs.pairHmmResultsFile.as_deref(),
    )
}

#[cfg(feature = "jdk-math")]
pub fn createLikelihoodCalculationEngineWithFlow<'vm>(
    env: &mut JNIEnv,
    vm: &'vm jni::JavaVM,
    args: &LikelihoodEngineArgumentCollection,
    fbargs: &crate::flow_based_alignment_argument_collection::FlowBasedAlignmentArgumentCollection,
    handleSoftClips: bool,
    implementation: crate::read_likelihood_calculation_engine::Implementation,
) -> HtsResult<crate::read_likelihood_calculation_engine::ReadLikelihoodCalculationEngine<'vm>> {
    use crate::read_likelihood_calculation_engine::{
        Implementation, ReadLikelihoodCalculationEngine as Engine,
    };
    let site = |n| crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils",
        "createLikelihoodCalculationEngine", "AssemblyBasedCallerUtils.java", n,
    );
    match implementation {
        Implementation::PairHMM => {
            createLikelihoodCalculationEngine(env, vm, args, handleSoftClips)
                .map(|v| Engine::PairHMM(Box::new(v)))
        }
        Implementation::FlowBased => {
            let rate = getGlobalMismatchingRateFromArgs(env, args)?;
            crate::flow_based_alignment_likelihood_engine::FlowBasedAlignmentLikelihoodEngine::new(
                env,
                fbargs,
                rate,
                args.expectedErrorRatePerBase,
                args.enableDynamicReadDisqualification,
                args.readDisqualificationThresholdConstant,
            )
            .map(|v| Engine::FlowBased(Box::new(v)))
            .map_err(|e| e.at_callers(&[site(273)]))
        }
        Implementation::FlowBasedHMM => {
            let rate = getGlobalMismatchingRateFromArgs(env, args)?;
            crate::flow_based_hmm_engine::FlowBasedHMMEngine::new(env, vm, fbargs, args, rate)
                .map(|v| Engine::FlowBasedHMM(Box::new(v)))
                .map_err(|e| e.at_callers(&[site(276)]))
        }
    }
}
