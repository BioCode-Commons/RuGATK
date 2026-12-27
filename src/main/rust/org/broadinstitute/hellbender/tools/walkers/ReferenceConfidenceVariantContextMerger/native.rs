//! Germline genotype and depth operations on decoded RuHTSJDK records.
#![allow(non_snake_case)]

use crate::{
    allele_subsetting_utils::{generateAD, native::getIndexesOfRelevantAllelesForGVCF},
    failure::{Failure, HtsResult},
    gatk_vcf_constants::MIN_DP_FORMAT_KEY,
    genotype_index_calculator::native::{genotypeCount, newToOldGenotypeMap},
    reference_confidence_variant_context_merger::generatePL,
};
use ruhtsjdk::htsjdk::variant::bcf2::{BCF2LazyData, BCF2Type, BCF2Utils};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantAttribute, VariantContext,
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFHeader, VCFHeaderLineCount, VCFHeaderLineType};
use rupicard_jdk::java::lang::{integer, j_str::JStr};
use std::{borrow::Cow, sync::Arc};

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub(crate) fn generateAnnotationValueVector(
    count:VCFHeaderLineCount, values:Vec<VariantAttribute>, indices:&[i32],
)->HtsResult<Vec<VariantAttribute>> {
    use crate::allele_subsetting_utils::native::{remapALengthList,remapRLengthList};
    match count {
        VCFHeaderLineCount::A=>remapALengthList(values,indices,VariantAttribute::Null),
        VCFHeaderLineCount::R=>remapRLengthList(values,indices,VariantAttribute::Null),
        _=>Ok(values),
    }
}

// Integer.parseInt also accepts decimal digits outside ASCII. Preserve its
// complete parser and exception text for every input Rust doesn't accept.
#[inline]
pub(crate) fn parseDepth(value: &str) -> HtsResult<i32> {
    value
        .parse::<i32>()
        .or_else(|_| integer::parseInt(&JStr::from(value)).map_err(error))
}

pub fn getBestDepthValue(gt: &Genotype) -> HtsResult<i32> {
    let dp = gt.getDP();
    gt.withExtendedAttribute(MIN_DP_FORMAT_KEY, |attr| match attr {
        None => Ok(if dp == -1 { 0 } else { dp }),
        Some(VariantAttribute::Integer(n)) => Ok(*n),
        Some(VariantAttribute::Null) => Err(error("java.lang.NullPointerException")),
        Some(VariantAttribute::String(s)) => parseDepth(s),
        // The merger parses toString() even on a Number. Fractional MIN_DP
        // must not be silently truncated as in genotype cleanup.
        Some(other) => parseDepth(&other.to_string()),
    })
}

pub fn calculateVCDepth(vc: &VariantContext) -> HtsResult<i32> {
    if vc.hasAttribute("DP") {
        return vc.getAttributeAsInt("DP", 0).map_err(error);
    }
    vc.getGenotypes()
        .iterator()
        .map_err(error)?
        .try_fold(0i32, |sum, g| Ok(sum.wrapping_add(getBestDepthValue(g)?)))
}

fn isReferenceBlock(vc: &VariantContext, header: &VCFHeader) -> bool {
    if vc.hasID()
        || vc.getReference().length() != 1
        || vc.getAlternateAlleles() != [Allele::NON_REF_ALLELE]
    {
        return false;
    }
    if vc.getAttributes().is_empty() {
        return true;
    }
    if vc.getAttributes().len() != 1
        || !header.getInfoHeaderLine("END").is_some_and(|line| {
            line.getType() == VCFHeaderLineType::Integer
                && line.isFixedCount()
                && line.getCount().ok() == Some(1)
        })
    {
        return false;
    }
    match vc.getAttribute("END") {
        Some(VariantAttribute::Integer(end)) => *end == vc.getEnd(),
        Some(VariantAttribute::String(end)) => end.parse::<i32>().ok() == Some(vc.getEnd()),
        _ => false,
    }
}

// Only accept nonnegative ASCII decimals. General Java numeric spellings
// and out-of-range values must reach the ordinary lazy codec. The caller
// checks the separator immediately after each value.
#[inline]
fn referenceInteger<const KEEP: bool>(input: &mut &[u8]) -> Option<i32> {
    let start = *input;
    let mut value = 0;
    while let [digit @ b'0'..=b'9', tail @ ..] = *input {
        *input = tail;
        // Nine digits always fit. Unused GQ and PL fields need validation
        // but their numerical values do not participate in reference depth.
        if KEEP {
            value = value * 10 + i32::from(*digit - b'0');
        }
        if start.len() - tail.len() == 9 {
            if tail.first().is_some_and(u8::is_ascii_digit) {
                while let [b'0'..=b'9', rest @ ..] = *input {
                    *input = rest;
                }
                let digits = &start[..start.len() - input.len()];
                return std::str::from_utf8(digits).ok()?.parse().ok();
            }
            break;
        }
    }
    (start.len() != input.len()).then_some(value)
}

#[inline]
fn referenceField(input: &mut &[u8]) -> Option<i32> {
    if let Some(rest) = input.strip_prefix(b".") {
        *input = rest;
        Some(-1)
    } else {
        referenceInteger::<true>(input)
    }
}

fn referenceDepth(raw: &str, count: usize) -> Option<i32> {
    let mut bytes = raw.as_bytes().strip_prefix(b"GT:GQ:MIN_DP:PL:DP")?;
    if count == 0 {
        return None;
    }
    let mut total = 0i32;
    for _ in 0..count {
        bytes = bytes
            .strip_prefix(b"\t0/0:")
            .or_else(|| bytes.strip_prefix(b"\t./.:"))?;
        if let Some(tail) = bytes.strip_prefix(b".:") {
            bytes = tail;
        } else {
            referenceInteger::<false>(&mut bytes)?;
            bytes = bytes.strip_prefix(b":")?;
        }
        let min_dp = referenceField(&mut bytes)?;
        bytes = bytes.strip_prefix(b":")?;
        // A missing PL or a diploid triple cannot trigger an empty PL
        // error in prepare. Only PL[0] would survive allele subsetting.
        if let Some(tail) = bytes
            .strip_prefix(b".:")
            .or_else(|| bytes.strip_prefix(b".,.,.:"))
        {
            bytes = tail;
        } else {
            referenceInteger::<false>(&mut bytes)?;
            bytes = bytes.strip_prefix(b",")?;
            referenceInteger::<false>(&mut bytes)?;
            bytes = bytes.strip_prefix(b",")?;
            referenceInteger::<false>(&mut bytes)?;
            bytes = bytes.strip_prefix(b":")?;
        }
        // Decode DP even when MIN_DP takes precedence.
        let dp = referenceField(&mut bytes)?;
        total = total.wrapping_add(if min_dp >= 0 { min_dp } else { dp.max(0) });
    }
    bytes.is_empty().then_some(total)
}

/// Private native GenomicsDB traversal only. Consume the sole record at
/// its start, after reference lookup, when the germline variants-only
/// traversal cannot emit it. Each stream owns a fresh, fixed-header VCF
/// codec. Arbitrary lazy parsers and codecs that can change headers must
/// always use prepare. A miss returns the untouched record so the original
/// decoder can report failures in its usual order, including on retry.
#[doc(hidden)]
pub fn tryDiscardGenomicsDBReference(
    mut vc: VariantContext,
    header: &VCFHeader,
) -> Result<i32, VariantContext> {
    if vc.isFullyDecoded()
        || vc.getSource() != Some("Unknown")
        || !header.samplesWereAlreadySorted()
        || !header.hasGenotypingData()
        || vc.getNSamples() != header.getNGenotypeSamples()
        || !isReferenceBlock(&vc, header)
    {
        return Err(vc);
    }
    vc.getUnsharedUnparsedGenotypeData::<String>()
        .and_then(|raw| referenceDepth(&raw, header.getGenotypeSamples().len()))
        .ok_or(vc)
}

/// One cache per native GenomicsDB traversal. The lazy payload retains the
/// actual codec header, even if the caller copied its VCF metadata.
#[doc(hidden)]
#[derive(Default)]
pub struct GenomicsDBBCFReferenceCache {
    current: Option<(Arc<VCFHeader>, Option<[i32; 5]>)>,
}

impl GenomicsDBBCFReferenceCache {
    fn offsets(&mut self, header: &Arc<VCFHeader>) -> Option<[i32; 5]> {
        if let Some((previous, offsets)) = &self.current {
            if Arc::ptr_eq(previous, header) {
                return *offsets;
            }
        }
        let offsets = Self::build(header);
        self.current = Some((Arc::clone(header), offsets));
        offsets
    }

    fn build(header: &VCFHeader) -> Option<[i32; 5]> {
        // BCF2Codec constructs this dictionary in input order, including
        // FILTER and INFO entries. DP can already have an INFO index.
        let dictionary = BCF2Utils::makeDictionary(header);
        let mut offsets = [0; 5];
        for (slot, key) in offsets
            .iter_mut()
            .zip(["GT", "GQ", MIN_DP_FORMAT_KEY, "PL", "DP"])
        {
            let line = header.getFormatHeaderLine(key)?;
            let ty = if key == "GT" {
                VCFHeaderLineType::String
            } else {
                VCFHeaderLineType::Integer
            };
            let count_ok = if key == "PL" {
                line.getCountType() == VCFHeaderLineCount::G
            } else {
                line.isFixedCount() && line.getCount().ok() == Some(1)
            };
            if line.getType() != ty || !count_ok {
                return None;
            }
            *slot = i32::try_from(dictionary.iter().position(|name| name == key)?).ok()?;
        }
        Some(offsets)
    }
}

struct BCFIntegers<'a> {
    ty: BCF2Type,
    bytes: &'a [u8],
}

impl<'a> BCFIntegers<'a> {
    // Only fixed-width integer fields with inline counts are eligible.
    // Check the complete extent before reading. BCF2Type.read otherwise
    // narrows EOF to 0xff and a truncated block could look like a value.
    fn take(bytes: &mut &'a [u8], count: i32, samples: usize) -> Option<Self> {
        let (&descriptor, payload) = (*bytes).split_first()?;
        if BCF2Utils::decodeSize(descriptor) != count {
            return None;
        }
        let ty = BCF2Utils::decodeType(descriptor).ok()??;
        if !ty.isIntegerType() {
            return None;
        }
        let len = samples
            .checked_mul(count as usize)?
            .checked_mul(ty.getSizeInBytes() as usize)?;
        let (values, rest) = payload.split_at_checked(len)?;
        *bytes = rest;
        Some(Self { ty, bytes: values })
    }

    fn field(bytes: &mut &'a [u8], offset: i32, count: i32, samples: usize) -> Option<Self> {
        if Self::take(bytes, 1, 1)?.read()? != offset {
            return None;
        }
        Self::take(bytes, count, samples)
    }

    fn read(&mut self) -> Option<i32> {
        self.ty.read(&mut self.bytes).ok()
    }

    // Map the type's missing marker to -1 internally. Other negative
    // words, including vector-end markers, require the full decoder.
    fn nonnegativeOrMissing(&mut self) -> Option<i32> {
        let value = self.read()?;
        if value == self.ty.getMissingBytes() {
            Some(-1)
        } else {
            (value >= 0).then_some(value)
        }
    }
}

fn bcfReferenceDepth(raw: &BCF2LazyData, cache: &mut GenomicsDBBCFReferenceCache) -> Option<i32> {
    if raw.nGenotypeFields != 5 {
        return None;
    }
    let n = raw.header.getGenotypeSamples().len();
    let [gt, gq, min_dp, pl, dp] = cache.offsets(&raw.header)?;
    let mut bytes = raw.bytes.as_slice();
    let mut gt = BCFIntegers::field(&mut bytes, gt, 2, n)?;
    let mut gq = BCFIntegers::field(&mut bytes, gq, 1, n)?;
    let mut min_dp = BCFIntegers::field(&mut bytes, min_dp, 1, n)?;
    let mut pl = BCFIntegers::field(&mut bytes, pl, 3, n)?;
    let mut dp = BCFIntegers::field(&mut bytes, dp, 1, n)?;
    if !bytes.is_empty() {
        return None;
    }
    let mut total = 0i32;
    for _ in 0..n {
        // GT word zero denotes a no-call allele. A type-specific missing
        // marker instead changes ploidy and must go to the normal parser.
        if !matches!((gt.read()?, gt.read()?), (0, 0) | (2, 2)) {
            return None;
        }
        gq.nonnegativeOrMissing()?;
        let min = min_dp.nonnegativeOrMissing()?;
        let missing = pl.nonnegativeOrMissing()? == -1;
        if (pl.nonnegativeOrMissing()? == -1) != missing
            || (pl.nonnegativeOrMissing()? == -1) != missing
        {
            return None;
        }
        let dp = dp.nonnegativeOrMissing()?;
        total = total.wrapping_add(if min == -1 { dp.max(0) } else { min });
    }
    Some(total)
}

/// Same private, non-emitting singleton contract as tryDiscardGenomicsDBReference.
/// BCF2Codec marks the site fully decoded even when FORMAT is still deferred.
#[doc(hidden)]
pub fn tryDiscardGenomicsDBBCFReference(
    mut vc: VariantContext,
    cache: &mut GenomicsDBBCFReferenceCache,
) -> Result<i32, VariantContext> {
    if !vc.isFullyDecoded() || vc.getSource().is_some() {
        return Err(vc);
    }
    let Some(raw) = vc.getUnsharedUnparsedGenotypeData::<BCF2LazyData>() else {
        return Err(vc);
    };
    let header = &raw.header;
    if !header.samplesWereAlreadySorted()
        || !header.hasGenotypingData()
        || vc.getNSamples() != header.getNGenotypeSamples()
        || !isReferenceBlock(&vc, header)
    {
        return Err(vc);
    }
    bcfReferenceDepth(&raw, cache).ok_or(vc)
}

/// One decoded, non-overlapping GenomicsDB block, after locus selection.
/// This specialization has no INFO reductions. Only END can be present,
/// and it is removed before the output record is constructed.
pub struct ReferenceBlock<'a> {
    vc: &'a VariantContext,
    depth: i32,
    sample_depths: Vec<i32>,
}

impl<'a> ReferenceBlock<'a> {
    /// None requires the general merger. The caller must still set the
    /// reference window and retrieve the locus base in either case.
    pub fn prepare(
        vc: &'a VariantContext,
        header: &VCFHeader,
        emit: bool,
    ) -> HtsResult<Option<Self>> {
        if !isReferenceBlock(vc, header) {
            return Ok(None);
        }
        vc.getMaxPloidy(2).map_err(error)?;
        let samples = vc.getGenotypes().getGenotypes().map_err(error)?;
        // A single target maps only to PL[0] and AD[0], even when the
        // original REF is replaced at a spanning locus. AD may be empty
        // (generateAD pads it with zero). An empty PL remains an error.
        for g in samples {
            if g.getPloidy() < 1 {
                return Ok(None);
            }
            if g.getPL().is_some_and(<[i32]>::is_empty) {
                return Err(error(
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
                ));
            }
        }
        // Preserve merge-before-depth error ordering, including when no
        // record will be emitted. A suppressed block needs no sample vector.
        let mut sample_depths = Vec::with_capacity(if emit { samples.len() } else { 0 });
        let mut depth = 0i32;
        for g in samples {
            let dp = getBestDepthValue(g)?;
            depth = depth.wrapping_add(dp);
            if emit {
                sample_depths.push(dp);
            }
        }
        Ok(Some(Self {
            vc,
            depth,
            sample_depths,
        }))
    }

    pub fn depth(&self) -> i32 {
        self.depth
    }

    /// Germline callGTAlleles=true, no sample renaming or GT remapping.
    /// For [REF] the merged genotype cannot be polymorphic. Fuse its AD
    /// projection and the subsequent reference cleanup without storing a PL
    /// vector or an intermediate VariantContext for each locus.
    pub fn referenceSite(&self, position: i32, base: u8) -> HtsResult<VariantContext> {
        use crate::gatk_vcf_constants::{REFERENCE_GENOTYPE_QUALITY, STRAND_BIAS_BY_SAMPLE_KEY};
        use ruhtsjdk::htsjdk::variant::variantcontext::{
            GenotypesContext, VariantAttributes, VariantContextBuilder,
        };
        let vc = self.vc;
        let samples = vc.getGenotypes().getGenotypes().map_err(error)?;
        if samples.len() != self.sample_depths.len()
            || !(vc.getStart()..=vc.getEnd()).contains(&position)
        {
            return Err(error("Reference site is outside the prepared block"));
        }
        let reference = if position == vc.getStart() {
            vc.getReference().clone()
        } else {
            Allele::createByte(base, true).map_err(error)?
        };
        let mut genotypes = Vec::with_capacity(samples.len());
        for (g, &depth) in samples.iter().zip(&self.sample_depths) {
            let clear = g.getGQ() == 0
                && g.getDP() == 0
                && !g.isNonInformative()
                && (g.isHomRef() || g.isNoCall());
            let mut allele = Allele::NO_CALL;
            let mut dp = -1;
            let (ad, attrs) = if clear {
                (None, VariantAttributes::new())
            } else {
                let ad = g
                    .getAD()
                    .map(|ad| vec![ad.first().copied().unwrap_or_default()]);
                let mut attrs = g.getExtendedAttributes();
                attrs.remove(MIN_DP_FORMAT_KEY);
                attrs.remove(STRAND_BIAS_BY_SAMPLE_KEY);
                if depth > 0 && g.hasGQ() {
                    dp = depth;
                    attrs.insert(
                        REFERENCE_GENOTYPE_QUALITY.to_owned(),
                        VariantAttribute::Integer(g.getGQ()),
                    );
                    if g.getGQ() > 0 {
                        allele = reference.clone();
                    }
                }
                (ad, attrs)
            };
            genotypes.push(Arc::new(Genotype::new(
                g.getSampleName().map(str::to_owned),
                vec![allele; g.getAlleles().len()],
                g.isPhased(),
                -1,
                dp,
                ad,
                None,
                g.getFilters().filter(|f| *f != "PASS").map(str::to_owned),
                attrs,
            )));
        }
        let mut result = VariantContextBuilder::new();
        result
            .source(vc.getSource())
            .noID()
            .alleles(vec![reference])
            .loc(vc.getContig(), i64::from(position), i64::from(position))
            .genotypes(GenotypesContext::fromGenotypes(genotypes))
            .unfiltered()
            .log10PError(1.0);
        if self.depth > 0 {
            result.attribute("DP", self.depth.to_string());
        }
        result.makeOwned().map_err(error)
    }
}

#[path = "attributes.rs"]
mod attributes;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "somatic.rs"]
mod somatic;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
pub(crate) use somatic::STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING;

use crate::variant_annotator_engine_native::InfoFieldAnnotation;

/// The header and warning state are scoped to one traversal.
pub struct ReferenceConfidenceVariantContextMerger<'a> {
    header: &'a VCFHeader,
    annotations: &'a [InfoFieldAnnotation],
    warnings: attributes::Warnings,
    callGTAlleles: bool,
    doSomaticMerge: bool,
    dropSomaticFilteringAnnotations: bool,
}

fn determineReferenceAlleleGivenReferenceBase(
    vcs: &[VariantContext],
    start: i32,
    refBase: Option<u8>,
) -> HtsResult<Option<Allele>> {
    if let Some(reference) =
        crate::gatk_variant_context_utils_native::determineReferenceAllele(vcs, Some(start))?
    {
        return Ok(Some(reference.clone()));
    }
    refBase
        .map(|b| Allele::createByte(b, true).map_err(error))
        .transpose()
}

impl<'a> ReferenceConfidenceVariantContextMerger<'a> {
    pub fn new(header: &'a VCFHeader, annotations: &'a [InfoFieldAnnotation]) -> Self {
        Self::withGenotypeCalls(header, annotations, true)
    }

    pub(crate) fn withGenotypeCalls(
        header: &'a VCFHeader,
        annotations: &'a [InfoFieldAnnotation],
        callGTAlleles: bool,
    ) -> Self {
        Self {
            header,
            annotations,
            warnings: attributes::Warnings::default(),
            callGTAlleles,
            doSomaticMerge: false,
            dropSomaticFilteringAnnotations: false,
        }
    }

    pub(crate) fn withSomaticMerge(mut self, somatic: bool, dropFiltering: bool) -> Self {
        self.doSomaticMerge = somatic;
        self.dropSomaticFilteringAnnotations = dropFiltering;
        self
    }

    /// GenotypeGVCFs sets callGTAlleles and removes the symbolic NON_REF.
    /// The remaining arguments also support remapping in germline callers.
    pub fn merge(
        &mut self,
        vcs: &[VariantContext],
        contig: &str,
        start: i32,
        refBase: Option<u8>,
        removeNonRefSymbolicAllele: bool,
        samplesAreUniquified: bool,
        useRemappedAllelesForGenotyping: bool,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypesContext, VariantContextBuilder};
        let first = vcs.first().ok_or_else(|| {
            error("java.lang.IllegalArgumentException: collection must not be null or empty.")
        })?;
        let Some(reference) = determineReferenceAlleleGivenReferenceBase(vcs, start, refBase)?
        else {
            return Ok(None);
        };
        let mut pairs = Vec::with_capacity(vcs.len());
        for vc in vcs {
            let isSpanningEvent = vc.getStart() != start;
            let newAlleles = if isSpanningEvent {
                Cow::Owned(replaceWithNoCallsAndDels(vc, self.doSomaticMerge))
            } else {
                remapAlleles(vc, &reference)?
            };
            pairs.push(VCWithNewAlleles {
                vc,
                newAlleles,
                isSpanningEvent,
            });
        }
        let targets = collectTargetAlleles(&pairs, &reference, removeNonRefSymbolicAllele);
        let mut ids = Vec::new();
        let mut depth = 0i32;
        let mut annotationMap = attributes::AnnotationMap::default();
        let mut genotypes = Vec::new();
        for pair in &pairs {
            let vc = pair.vc;
            let calls = mergeRefConfidenceGenotypesWithMode(
                vc,
                &pair.newAlleles,
                &targets,
                samplesAreUniquified,
                useRemappedAllelesForGenotyping,
                self.callGTAlleles,
                self.doSomaticMerge.then_some((self.header, self.dropSomaticFilteringAnnotations)),
            )?;
            genotypes.extend(calls.into_iter().map(Arc::new));
            depth = depth.wrapping_add(calculateVCDepth(vc)?);
            if pair.isSpanningEvent {
                continue;
            }
            if vc.hasID() && !ids.contains(&vc.getID()) {
                ids.push(vc.getID());
            }
            annotationMap.addReferenceConfidenceAttributes(
                pair,
                self.header,
                self.annotations,
                &mut self.warnings,
                warn,
            )?;
        }
        let attributes = annotationMap.mergeAttributes(depth, &targets, self.annotations)?;
        let mut builder = VariantContextBuilder::new();
        builder
            .source(first.getSource())
            .chr(contig)
            .start(i64::from(start));
        match ids.as_slice() {
            [] => builder.noID(),
            [id] => builder.id(*id),
            _ => builder.id(ids.join(",").as_str()),
        };
        // Java computes this from nonSymbolicAlleles. Once the symbolic
        // alleles are removed, HTSJDK uses only the length of the first REF.
        builder
            .computeEndFromAllelesWithSymbolicEnd(std::slice::from_ref(&reference), start, start)
            .map_err(error)?;
        builder
            .alleles(targets)
            .genotypes(GenotypesContext::fromGenotypes(genotypes))
            .unfiltered()
            .attributes(&attributes)
            .log10PError(1.0);
        #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
        if self.doSomaticMerge {
            somatic::aggregateFilters(vcs, &mut builder);
        }
        builder.makeOwned().map(Some).map_err(error)
    }
}

pub fn replaceWithNoCallsAndDels(vc: &VariantContext, somatic: bool) -> Vec<Allele> {
    let mut result = Vec::with_capacity(vc.getAlleles().len());
    result.push(Allele::NO_CALL);
    for a in vc.getAlternateAlleles() {
        result.push(if a == &Allele::NON_REF_ALLELE {
            a.clone()
        } else if !somatic && a.length() < vc.getReference().length() {
            Allele::SPAN_DEL
        } else {
            Allele::NO_CALL
        });
    }
    result
}

pub fn remapAlleles<'a>(
    vc: &'a VariantContext,
    reference: &Allele,
) -> HtsResult<Cow<'a, [Allele]>> {
    if vc.getReference() == reference {
        return Ok(Cow::Borrowed(vc.getAlleles()));
    }
    let bases = reference.getBases();
    let suffix = bases
        .get(vc.getReference().getBases().len()..)
        .ok_or_else(|| {
            error("java.lang.IllegalStateException: the wrong reference was selected")
        })?;
    let mut result = Vec::with_capacity(vc.getAlleles().len());
    result.push(reference.clone());
    for a in vc.getAlternateAlleles() {
        result.push(
            if suffix.is_empty() || a.isSymbolic() || a == &Allele::SPAN_DEL || !a.isCalled() {
                a.clone()
            } else {
                Allele::extend(a, suffix).map_err(error)?
            },
        );
    }
    Ok(Cow::Owned(result))
}

pub struct VCWithNewAlleles<'a> {
    pub vc: &'a VariantContext,
    pub newAlleles: Cow<'a, [Allele]>,
    pub isSpanningEvent: bool,
}

pub fn collectTargetAlleles(
    pairs: &[VCWithNewAlleles<'_>],
    reference: &Allele,
    removeNonRefSymbolicAllele: bool,
) -> Vec<Allele> {
    let mut targets = vec![reference.clone()];
    let mut deletion = false;
    let mut non_spanning = false;
    for pair in pairs {
        let vc = pair.vc;
        for a in pair.newAlleles.iter() {
            if a != &Allele::NON_REF_ALLELE
                && !a.isReference()
                && !(a.isSymbolic() && vc.isSymbolic())
                && a.isCalled()
                && !targets.contains(a)
            {
                targets.push(a.clone());
            }
        }
        deletion |= (pair.isSpanningEvent && vc.isMixed())
            || vc.getAlleles().iter().any(|a| {
                a == &Allele::SPAN_DEL || (!a.isReference() && a.getDisplayBases() == b"<*:DEL>")
            });
        non_spanning |= !pair.isSpanningEvent && vc.isMixed();
    }
    if deletion
        && (non_spanning || !removeNonRefSymbolicAllele)
        && !targets.contains(&Allele::SPAN_DEL)
    {
        targets.push(Allele::SPAN_DEL);
    }
    if !removeNonRefSymbolicAllele {
        targets.push(Allele::NON_REF_ALLELE);
    }
    targets
}

struct AlleleProjection {
    indices: Vec<i32>,
    prefix: bool,
}

impl AlleleProjection {
    fn new(indices: Vec<i32>) -> Self {
        let prefix = indices.iter().enumerate().all(|(i, &a)| i == a as usize);
        Self { indices, prefix }
    }

    fn likelihoods(&self, ploidy: i32) -> HtsResult<LikelihoodProjection> {
        if self.prefix && ploidy > 0 {
            // GATK orders genotypes by largest allele index. Keeping alleles
            // 0..n therefore keeps exactly the first genotypeCount(p,n) PLs.
            let n = i32::try_from(self.indices.len()).map_err(error)?;
            let count = genotypeCount(ploidy, n).map_err(error)?;
            Ok(LikelihoodProjection::Prefix(count as usize))
        } else {
            newToOldGenotypeMap(ploidy, &self.indices)
                .map(LikelihoodProjection::Mapped)
                .map_err(error)
        }
    }

    fn applyAD(&self, builder: &mut GenotypeBuilder, old: &[i32]) -> HtsResult<()> {
        let n = self.indices.len();
        if self.prefix && old.len() >= n {
            if old.len() != n {
                builder.ADFromSlice(&old[..n]);
            }
        } else {
            // Preserve zero padding for short AD arrays.
            builder.AD(generateAD(old, &self.indices).map_err(error)?);
        }
        Ok(())
    }
}

enum LikelihoodProjection {
    Prefix(usize),
    Mapped(Vec<i32>),
}

impl LikelihoodProjection {
    fn applyPL(&self, builder: &mut GenotypeBuilder, old: &[i32]) -> HtsResult<()> {
        match self {
            Self::Prefix(n) => {
                if old.len() < *n {
                    // The first missing index in a prefix equals its length.
                    return Err(error(format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {0} out of bounds for length {0}", old.len()
                    )));
                }
                if old.len() != *n {
                    builder.PLFromSlice(&old[..*n]);
                }
            }
            Self::Mapped(indices) => {
                builder.PL(generatePL(Some(old), Some(indices)).map_err(error)?);
            }
        }
        Ok(())
    }
}

/// Map PL and AD before assigning the final alleles. The original genotype,
/// not the subset PL, decides whether a sample is informative.
pub fn mergeRefConfidenceGenotypes(
    vc: &VariantContext,
    remappedAlleles: &[Allele],
    targetAlleles: &[Allele],
    samplesAreUniquified: bool,
    useRemappedAllelesForGenotyping: bool,
    callGTAlleles: bool,
) -> HtsResult<Vec<Genotype>> {
    mergeRefConfidenceGenotypesWithMode(vc, remappedAlleles, targetAlleles, samplesAreUniquified,
        useRemappedAllelesForGenotyping, callGTAlleles, None)
}

fn mergeRefConfidenceGenotypesWithMode(
    vc: &VariantContext,
    remappedAlleles: &[Allele],
    targetAlleles: &[Allele],
    samplesAreUniquified: bool,
    useRemappedAllelesForGenotyping: bool,
    callGTAlleles: bool,
    somatic: Option<(&VCFHeader, bool)>,
) -> HtsResult<Vec<Genotype>> {
    vc.getMaxPloidy(2).map_err(error)?;
    let samples = vc.getGenotypes().iterator().map_err(error)?;
    let mut result = Vec::with_capacity(samples.len());
    let mut shared: Option<AlleleProjection> = None;
    let mut cached_pl: Option<(i32, LikelihoodProjection)> = None;
    for g in samples {
        let mut builder = GenotypeBuilder::fromGenotype(g);
        let ploidy = g.getPloidy();
        if let Some((header, dropFiltering)) = somatic {
            #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
            somatic::mergeRefConfidenceGenotypes(vc, g, &mut builder, remappedAlleles,
                targetAlleles, header, dropFiltering)?;
            #[cfg(not(all(feature = "jvm-free", not(feature = "htsjdk-jni"))))]
            return Err(error("Somatic projection requires the JVM-free backend"));
        } else if g.hasPL() || g.hasAD() {
            let local;
            let (projection, sample_specific) = if let Some(map) = &shared {
                (map, false)
            } else {
                let (map, specific) = getIndexesOfRelevantAllelesForGVCF(
                    remappedAlleles,
                    targetAlleles,
                    vc.getStart(),
                    g,
                    false,
                )?;
                if specific {
                    local = AlleleProjection::new(map);
                    (&local, true)
                } else {
                    (&*shared.insert(AlleleProjection::new(map)), false)
                }
            };
            if let Some(old) = g.getPL() {
                // Cache only mappings that are identical for all samples.
                // The best '*' allele may depend on this particular PL.
                let local_pl;
                let pl_map = if sample_specific {
                    local_pl = projection.likelihoods(ploidy)?;
                    &local_pl
                } else if let Some((_, map)) = cached_pl.as_ref().filter(|(p, _)| *p == ploidy) {
                    map
                } else {
                    let map = projection.likelihoods(ploidy)?;
                    &cached_pl.insert((ploidy, map)).1
                };
                pl_map.applyPL(&mut builder, old)?;
            }
            if let Some(ad) = g.getAD() {
                projection.applyAD(&mut builder, ad)?;
            }
        }
        if samplesAreUniquified {
            builder.name(format!(
                "{}.{}",
                g.getSampleName().unwrap_or("null"),
                vc.getSource().unwrap_or("null")
            ));
        }
        let original = if useRemappedAllelesForGenotyping {
            let mut alleles = Vec::with_capacity(g.getAlleles().len());
            for a in g.getAlleles() {
                let i = vc.getAlleleIndex(a);
                alleles.push(if i < 0 { Allele::NO_CALL } else {
                    remappedAlleles.get(i as usize).ok_or_else(|| error(format!(
                        "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", remappedAlleles.len()
                    )))?.clone()
                });
            }
            Cow::Owned(alleles)
        } else {
            Cow::Borrowed(g.getAlleles())
        };
        // Both assignment modes overwrite the temporary no-call set by
        // excludeFromAnnotations. They do not use a PL-to-log10 conversion.
        let best = callGTAlleles && (!g.isNonInformative() || g.getGQ() > 0);
        makeGenotypeCall(&mut builder, g, &original, targetAlleles, best)?;
        result.push(builder.into_genotype());
    }
    Ok(result)
}

fn makeGenotypeCall(
    builder: &mut GenotypeBuilder,
    g: &Genotype,
    original: &[Allele],
    targets: &[Allele],
    best: bool,
) -> HtsResult<()> {
    let no_calls = || vec![Allele::NO_CALL; original.len()];
    if !best {
        builder.alleles(no_calls());
        return Ok(());
    }
    if g.getGQ() == 0 {
        let hom_ref_or_no_call = original
            .first()
            .is_some_and(|a| (a.isNoCall() || a.isReference()) && original.iter().all(|x| x == a));
        if hom_ref_or_no_call && g.getDP() == 0 {
            builder
                .alleles(no_calls())
                .noPL()
                .noDP()
                .noAD()
                .noGQ()
                .noAttributes();
            return Ok(());
        }
        let first = match g.getPL() {
            None => 0,
            Some(pl) => *pl.first().ok_or_else(|| {
                error(
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
                )
            })?,
        };
        if first == 0 {
            builder.alleles(no_calls());
            return Ok(());
        }
    }
    let reference = targets.first().ok_or_else(|| {
        error("java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0")
    })?;
    if g.getAlleles() != original
        || original
            .iter()
            .any(|a| !a.isNoCall() && !targets.contains(a))
    {
        builder.alleles(
            original
                .iter()
                .map(|a| {
                    if a.isNoCall() || targets.contains(a) {
                        a.clone()
                    } else {
                        reference.clone()
                    }
                })
                .collect::<Vec<_>>(),
        );
    }
    Ok(())
}
