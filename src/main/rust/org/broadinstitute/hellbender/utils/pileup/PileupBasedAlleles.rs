//! Optional assembly pileup alleles. Input elements refer to the original
//! (pre-clipping) reads used to measure activity.
#![allow(non_snake_case)]
use crate::{
    alignment_and_reference_context::AlignmentAndReferenceContext,
    failure::HtsResult,
    pileup_detection_argument_collection::PileupDetectionArgumentCollection as Args,
    pileup_element::{PileupReadBases, PileupReadQualities},
    queryname_sam::{exception, sam_error},
    read_pileup::ReadPileup,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::{util::SequenceUtil, SAMRecord, SAMTagValue},
    variant::variantcontext::Allele,
};
use rupicard_jdk::java::{
    lang::{
        integer::parseInt,
        j_str::JStr,
        object::{JavaEq, JavaHash},
    },
    util::hash_map::HashMap,
};

const MISMATCH_BASES_PERCENTAGE_TAG: &str = "MZ";
pub const MISMATCH_BASES_PERCENTAGE_ADJUSMTENT: f64 = 1000.0;

pub(crate) fn attribute(read: &SAMRecord, key: &str) -> HtsResult<Option<i32>> {
    let mismatch = || {
        exception(
            "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch",
            format!("Attribute {key} not of (or convertible to) type integer"),
        )
    };
    let Some(value) = read
        .getAttribute(key)
        .map_err(|e| exception(e.className(), e))?
    else {
        return Ok(None);
    };
    Ok(Some(match value {
        SAMTagValue::Integer(v) => *v,
        SAMTagValue::Byte(v) => i32::from(*v),
        SAMTagValue::Short(v) => i32::from(*v),
        SAMTagValue::Long(v) => i32::try_from(*v).map_err(|_| mismatch())?,
        SAMTagValue::String(v) => parseInt(&JStr::from(v.as_str())).map_err(|_| mismatch())?,
        SAMTagValue::Character(v) => {
            parseInt(&JStr::from(String::from_utf16_lossy(&[*v]).as_str()))
                .map_err(|_| mismatch())?
        }
        _ => return Err(mismatch()),
    }))
}

/// referenceBases supplies the bases over the read's mapped interval. It is
/// never called for an existing MZ or NM tag.
pub fn addMismatchPercentageToRead(
    read: &mut SAMRecord,
    referenceBases: impl FnOnce(&SAMRecord) -> HtsResult<Vec<u8>>,
) -> HtsResult<()> {
    if read
        .hasAttribute(MISMATCH_BASES_PERCENTAGE_TAG)
        .map_err(|e| exception(e.className(), e))?
    {
        return Ok(());
    }
    let nm = if let Some(n) = attribute(read, "NM")? {
        n
    } else {
        SequenceUtil::calculateSamNmTagAt(
            read,
            &referenceBases(read)?,
            read.getAlignmentStart().wrapping_sub(1),
        )
        .map_err(internal)?
    };
    let mut adjusted = nm;
    let mut aligned = 0i32;
    for e in read.getCigar().map_err(sam_error)?.getCigarElements() {
        let op = e.getOperator();
        if op.isIndel() {
            adjusted = adjusted.wrapping_sub(e.getLength());
        }
        if op.isAlignment() {
            aligned = aligned.wrapping_add(e.getLength());
        }
    }
    let percent =
        (MISMATCH_BASES_PERCENTAGE_ADJUSMTENT * f64::from(adjusted) / f64::from(aligned)) as i32;
    read.setAttribute(MISMATCH_BASES_PERCENTAGE_TAG, SAMTagValue::Integer(percent))
        .map_err(|e| exception(e.className(), e))
}

pub trait DetectionRead: PileupReadBases + PileupReadQualities {
    fn getBases(&self) -> &[u8];
    fn isProperlyPaired(&self) -> bool;
    fn isSecondaryAlignment(&self) -> bool;
    fn hasSupplementaryTag(&self) -> HtsResult<bool>;
    fn getMismatchPercentage(&self) -> HtsResult<Option<i32>>;
    fn getFragmentLength(&self) -> i32;
}

pub struct Alignment<'a, R: DetectionRead + ?Sized> {
    pub contig: &'a str,
    pub start: i32,
    pub end: i32,
    pub pileup: ReadPileup<'a, R>,
}
/// All requested deletion windows start at this alignment's anchor.
pub trait ReferenceWindow {
    fn getBase(&self) -> HtsResult<u8>;
    fn getBases(&self, contig: &str, start: i32, end: i32) -> HtsResult<Vec<u8>>;
}

fn mismatchRate<R: DetectionRead + ?Sized>(read: &R) -> HtsResult<f64> {
    let mz = read.getMismatchPercentage()?.ok_or_else(|| {
        exception(
            "java.lang.IllegalArgumentException",
            "Null object is not allowed here.",
        )
    })?;
    Ok(f64::from(mz) / MISMATCH_BASES_PERCENTAGE_ADJUSMTENT)
}
pub fn isBadPileupRead<R: DetectionRead + ?Sized>(read: &R, args: &Args) -> HtsResult<bool> {
    if args.badReadThreshold <= 0.0 {
        return Ok(false);
    }
    if args.badReadProperPair && !read.isProperlyPaired() {
        return Ok(true);
    }
    if args.badReadSecondaryOrSupplementary
        && (read.isSecondaryAlignment() || read.hasSupplementaryTag()?)
    {
        return Ok(true);
    }
    if mismatchRate(read)? > args.badReadEditDistance {
        return Ok(true);
    }
    if args.templateLengthStd > 0.0 && args.templateLengthMean > 0.0 {
        let length = f64::from(read.getFragmentLength());
        if length < args.templateLengthMean - 2.25 * args.templateLengthStd
            || length > args.templateLengthMean + 2.25 * args.templateLengthStd
        {
            return Ok(true);
        }
    }
    Ok(false)
}
pub fn isBadAssemblyRead<R: DetectionRead + ?Sized>(read: &R, args: &Args) -> HtsResult<bool> {
    if args.assemblyBadReadThreshold <= 0.0 {
        return Ok(false);
    }
    Ok(mismatchRate(read)? > args.assemblyBadReadEditDistance)
}

/// Pileup events always have at least one one-base allele. Event's minimal
/// representation therefore has no common suffix to remove.
#[derive(Clone, Debug)]
pub struct PileupEvent {
    pub contig: String,
    pub start: i32,
    pub reference: Allele,
    pub alternate: Allele,
}
impl PileupEvent {
    pub fn getEnd(&self) -> i32 {
        self.start
            .wrapping_add(self.reference.length())
            .wrapping_sub(1)
    }
    pub fn isIndel(&self) -> bool {
        self.reference.length() != self.alternate.length() && !self.alternate.isSymbolic()
    }
}
impl JavaHash for PileupEvent {
    fn java_hash(&self) -> i32 {
        [
            self.start,
            self.reference.hashCode(),
            self.alternate.hashCode(),
        ]
        .into_iter()
        .fold(17i32, |h, v| h.wrapping_mul(37).wrapping_add(v))
    }
}
impl JavaEq for PileupEvent {
    fn java_equals(&self, rhs: &Self) -> bool {
        self.start == rhs.start
            && self.reference == rhs.reference
            && self.alternate == rhs.alternate
    }
}

fn passesPileupFilters(a: &Args, support: i32, bad: i32, depth: i32, indel: bool) -> bool {
    let limit = if indel {
        a.indelThreshold
    } else {
        a.snpThreshold
    };
    f64::from(support) / f64::from(depth) > limit
        && f64::from(depth) >= a.pileupAbsoluteDepth
        && (a.badReadThreshold <= 0.0 || f64::from(bad) / f64::from(support) <= a.badReadThreshold)
}
fn failsAssemblyFilters(a: &Args, support: i32, bad: i32) -> bool {
    a.assemblyBadReadThreshold > 0.0
        && f64::from(bad) / f64::from(support) >= a.assemblyBadReadThreshold
}
type Counts = [i32; 3];
fn incrementCounts<T: JavaEq + JavaHash>(
    key: T,
    counts: &mut HashMap<T, Counts>,
    bad: bool,
    assembly: bool,
) -> HtsResult<()> {
    let items = counts
        .computeIfAbsent(key, |_| Some([0; 3]))
        .map_err(internal)?
        .expect("counts always present");
    items[0] = items[0].wrapping_add(1);
    items[1] = items[1].wrapping_add(i32::from(bad));
    items[2] = items[2].wrapping_add(i32::from(assembly));
    Ok(())
}
fn allele(bases: &[u8], reference: bool) -> HtsResult<Allele> {
    Allele::create(bases, reference).map_err(|e| exception(e.className(), e))
}
fn eventCounts<T: JavaEq + JavaHash>(
    counts: &HashMap<T, Counts>,
    mut create: impl FnMut(&T) -> HtsResult<PileupEvent>,
) -> HtsResult<HashMap<PileupEvent, Counts>> {
    let mut events = HashMap::new();
    for (key, values) in counts.entrySet().map_err(internal)? {
        let event = create(key)?;
        if events.put(event, *values).map_err(internal)?.is_some() {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Duplicate key",
            ));
        }
    }
    Ok(events)
}

/// The two output vectors are the element sequences of the corresponding
/// Java HashSets. Preserve both orders for downstream assembly iteration.
pub fn goodAndBadPileupEvents<R: DetectionRead + ?Sized, W: ReferenceWindow>(
    data: &[AlignmentAndReferenceContext<Alignment<'_, R>, W>],
    args: &Args,
    minBaseQualityScore: i32,
) -> HtsResult<(Vec<PileupEvent>, Vec<PileupEvent>)> {
    if !args.usePileupDetection {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut good = HashMap::new();
    let mut bad = HashMap::new();
    for (i, context) in data.iter().enumerate() {
        let threshold = args.activeRegionPhredThreshold;
        let mut deletionsOnly = false;
        if threshold > 0.0 && context.getActivityScore() < threshold {
            if args.detectIndels
                && data
                    .get(i + 1)
                    .is_some_and(|c| c.getActivityScore() > threshold)
            {
                deletionsOnly = true;
            } else {
                continue;
            }
        }
        let alignment = context.getAlignmentContext();
        let reference = context.getReferenceContext();
        let refBase = reference.getBase()?;
        let mut depth = alignment.pileup.elements().len() as i32;
        let mut substitutions = HashMap::new();
        let mut insertions = HashMap::new();
        let mut deletions = HashMap::new();
        for element in alignment.pileup.elements() {
            let base = element.getBase().map_err(internal)?;
            let qual = i32::from(element.getQual().map_err(internal)?);
            if qual < minBaseQualityScore {
                depth = depth.wrapping_sub(1);
            }
            let snp = !deletionsOnly
                && refBase != base
                && base != b'D'
                && qual > args.qualityForSnpsInPileupDetection;
            let ins = !deletionsOnly
                && args.detectIndels
                && element.isBeforeInsertion().map_err(internal)?;
            let del = args.detectIndels && element.isBeforeDeletionStart().map_err(internal)?;
            if !(snp || ins || del) {
                continue;
            }
            let read = element.getRead();
            let pileupBad = isBadPileupRead(read, args)?;
            let assemblyBad = isBadAssemblyRead(read, args)?;
            if snp {
                // java.lang.Byte.hashCode sign-extends to int.
                incrementCounts(
                    i32::from(base as i8),
                    &mut substitutions,
                    pileupBad,
                    assemblyBad,
                )?;
            }
            if ins {
                // getNextIndelCigarElement prioritizes a deletion at this anchor.
                let key = if del {
                    None
                } else {
                    let length = element
                        .getLengthOfImmediatelyFollowingIndel()
                        .map_err(internal)?;
                    let offset = element.getOffset().wrapping_add(1);
                    let bases = read.getBases();
                    let source = bases.get(offset as usize..).ok_or_else(|| {
                        exception(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            format!("Index {offset} out of bounds for length {}", bases.len()),
                        )
                    })?;
                    // Arrays.copyOfRange pads a truncated suffix with zero bytes.
                    let mut value = source[..source.len().min(length as usize)].to_vec();
                    value.resize(length as usize, 0);
                    Some(String::from_utf8_lossy(&value).into_owned())
                };
                incrementCounts(key, &mut insertions, pileupBad, assemblyBad)?;
            }
            if del {
                incrementCounts(
                    element
                        .getLengthOfImmediatelyFollowingIndel()
                        .map_err(internal)?,
                    &mut deletions,
                    pileupBad,
                    assemblyBad,
                )?;
            }
        }
        let event = |reference: Allele, alternate: Allele| PileupEvent {
            contig: alignment.contig.to_owned(),
            start: alignment.start,
            reference,
            alternate,
        };
        let snpEvents = eventCounts(&substitutions, |base| {
            Ok(event(
                allele(&[refBase], true)?,
                allele(&[*base as u8], false)?,
            ))
        })?;
        let insertionEvents = eventCounts(&insertions, |sequence| {
            let alternate = format!(
                "{}{}",
                char::from(refBase),
                sequence.as_deref().unwrap_or("null")
            );
            Ok(event(
                allele(&[refBase], true)?,
                allele(alternate.as_bytes(), false)?,
            ))
        })?;
        let deletionEvents = eventCounts(&deletions, |length| {
            let bases = reference.getBases(
                alignment.contig,
                alignment.start,
                alignment.end.wrapping_add(*length),
            )?;
            Ok(event(allele(&bases, true)?, allele(&[refBase], false)?))
        })?;
        for group in [&snpEvents, &insertionEvents, &deletionEvents] {
            for (event, &[support, low, assemblyLow]) in group.entrySet().map_err(internal)? {
                if passesPileupFilters(args, support, low, depth, event.isIndel()) {
                    good.put(event.clone(), ()).map_err(internal)?;
                }
                if failsAssemblyFilters(args, support, assemblyLow) {
                    bad.put(event.clone(), ()).map_err(internal)?;
                }
            }
        }
    }
    let goodEvents = good.keySet().map_err(internal)?.cloned().collect();
    let badEvents = bad.keySet().map_err(internal)?.cloned().collect();
    Ok((goodEvents, badEvents))
}
