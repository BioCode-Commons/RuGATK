//! Extract simple events directly from segmented CPX records and reconcile
//! them with simple calls from the alignment-pair interpretation.
#![allow(non_snake_case)]
use crate::{
    basic_reference::BasicReference,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::*,
    simple_interval::SimpleInterval,
    simple_sv_type::createBracketedSymbAlleleString,
    structural_variation_discovery_arguments::STRUCTURAL_VARIANT_SIZE_LOWER_BOUND,
    sv_annotation_utils::getAttributeAsStringList,
    sv_cpx_variant_canonical_representation::UNMAPPED_INSERTION,
    sv_cpx_variant_inducing_assembly_contig::{combine, interval},
    sv_interval::SVInterval,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, VariantAttribute, VariantContext, VariantContextBuilder},
    vcf::VCFConstants,
};
use rupicard_jdk::java::{
    lang::{
        integer,
        j_str::JStr,
        object::{JavaEq, JavaHash},
    },
    util::{hash_map::HashMap as JavaMap, hash_set::HashSet as JavaSet},
};
use std::collections::{BTreeSet, HashMap};

const EVENT_SIZE_THRESHOLD: i32 = STRUCTURAL_VARIANT_SIZE_LOWER_BOUND - 1;
const CPX_DERIVED_POSTFIX_STRING: &str = "CPX_DERIVED";

fn fail(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}
fn bounds(i: i32, n: usize) -> Failure {
    Failure(
        3,
        format!("java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {n}"),
    )
}
fn makeID(kind: &str, chr: &str, start: i32, stop: i32) -> String {
    let sep = INTERVAL_VARIANT_ID_FIELD_SEPARATOR;
    format!("{kind}{sep}{chr}{sep}{start}{sep}{stop}{sep}{CPX_DERIVED_POSTFIX_STRING}")
}

pub struct ExtractedSimpleVariants {
    reInterpretZeroOrOneSegmentCalls: Vec<VariantContext>,
    reInterpretMultiSegmentsCalls: Vec<VariantContext>,
}
impl ExtractedSimpleVariants {
    pub fn new(
        reInterpretZeroOrOneSegmentCalls: Vec<VariantContext>,
        reInterpretMultiSegmentsCalls: Vec<VariantContext>,
    ) -> Self {
        Self {
            reInterpretZeroOrOneSegmentCalls,
            reInterpretMultiSegmentsCalls,
        }
    }
    pub fn getReInterpretZeroOrOneSegmentCalls(&self) -> &[VariantContext] {
        &self.reInterpretZeroOrOneSegmentCalls
    }
    pub fn getReInterpretMultiSegmentsCalls(&self) -> &[VariantContext] {
        &self.reInterpretMultiSegmentsCalls
    }
    #[cfg(feature = "gkl-bgzf")]
    pub(crate) fn intoCalls(self) -> (Vec<VariantContext>, Vec<VariantContext>) {
        (self.reInterpretZeroOrOneSegmentCalls, self.reInterpretMultiSegmentsCalls)
    }

    pub fn getMergedReinterpretedCalls(&self) -> Vec<VariantContext> {
        self.reInterpretZeroOrOneSegmentCalls
            .iter()
            .chain(&self.reInterpretMultiSegmentsCalls)
            .cloned()
            .collect()
    }
}

fn parseSpan(spec: &str) -> HtsResult<SimpleInterval> {
    SimpleInterval::parse(Some(spec)).map_err(fail)
}
fn number(s: &str) -> HtsResult<i32> {
    integer::parseInt(&JStr::from(s)).map_err(fail)
}
fn getString(vc: &VariantContext, key: &str) -> String {
    vc.getAttributeAsString(key, "").unwrap_or_default()
}
fn getInt(vc: &VariantContext, key: &str) -> HtsResult<i32> {
    vc.getAttributeAsInt(key, 0).map_err(fail)
}
fn stringList(vc: &VariantContext, key: &str) -> VariantAttribute {
    VariantAttribute::List(
        getAttributeAsStringList(vc, key)
            .into_iter()
            .map(VariantAttribute::String)
            .collect(),
    )
}

// NumberUtils.isCreatable distinguishes interval names from segment indices.
// Keep the numeric syntax check separate from the subsequent Integer.valueOf:
// a number can pass this check and still fail integer conversion.
fn isCreatable(description: &str) -> bool {
    let bytes = description.as_bytes();
    let data = match bytes.first() {
        Some(b'+' | b'-') => &bytes[1..],
        _ => bytes,
    };
    if data.is_empty() {
        return false;
    }
    if data.len() > 1 && data[0] == b'0' && !data.contains(&b'.') {
        if matches!(data[1], b'x' | b'X') {
            return data.len() > 2 && data[2..].iter().all(u8::is_ascii_hexdigit);
        }
        if data[1].is_ascii_digit() {
            return data[1..].iter().all(|d| matches!(d, b'0'..=b'7'));
        }
    }
    let (mut digit, mut decimal, mut exponent, mut allowSign) = (false, false, false, false);
    for (i, &c) in data.iter().enumerate() {
        match c {
            b'0'..=b'9' => {
                digit = true;
                allowSign = false;
            }
            b'.' if !decimal && !exponent => decimal = true,
            b'e' | b'E' if digit && !exponent => {
                exponent = true;
                allowSign = true;
            }
            b'+' | b'-' if allowSign => {
                allowSign = false;
                digit = false;
            }
            b'd' | b'D' | b'f' | b'F' if i + 1 == data.len() => return !allowSign && digit,
            b'l' | b'L' if i + 1 == data.len() => return digit && !exponent && !decimal,
            _ => return false,
        }
    }
    digit && !allowSign
}

pub fn getInsLen(description: &str, refSegmentLengths: &[i32]) -> HtsResult<i32> {
    if let Some(tail) = description.strip_prefix(UNMAPPED_INSERTION) {
        let Some(separator) = tail.chars().next() else {
            return Err(Failure(
                3,
                format!(
                    "java.lang.StringIndexOutOfBoundsException: begin {}, end {}, length {}",
                    UNMAPPED_INSERTION.len() + 1,
                    UNMAPPED_INSERTION.len(),
                    UNMAPPED_INSERTION.len()
                ),
            ));
        };
        return number(&tail[separator.len_utf8()..]);
    }
    let body = description.strip_prefix('-').unwrap_or(description);
    if isCreatable(description) {
        let index = number(body)?.wrapping_sub(1);
        return refSegmentLengths
            .get(index as usize)
            .copied()
            .ok_or_else(|| bounds(index, refSegmentLengths.len()));
    }
    Ok(parseSpan(body)?.size())
}

pub fn getInsFromOneEnd(
    fromFront: bool,
    idxFirstMatch: i32,
    insertionStartAndStop: &SimpleInterval,
    anchorBaseRefAllele: &Allele,
    refSegmentLengths: &[i32],
    altArrangement: &[String],
    shouldIncreaseInsLenByOne: bool,
) -> HtsResult<Option<VariantContextBuilder>> {
    let range = if fromFront {
        0..idxFirstMatch
    } else {
        idxFirstMatch.wrapping_add(1)..altArrangement.len() as i32
    };
    let mut length = 0i32;
    for i in range {
        let desc = altArrangement
            .get(i as usize)
            .ok_or_else(|| bounds(i, altArrangement.len()))?;
        length = length.wrapping_add(getInsLen(desc, refSegmentLengths)?);
    }
    if shouldIncreaseInsLenByOne {
        length = length.wrapping_add(1);
    }
    if length > EVENT_SIZE_THRESHOLD {
        return makeInsertion(
            insertionStartAndStop.getContig(),
            insertionStartAndStop.getStart(),
            insertionStartAndStop.getEnd(),
            length,
            anchorBaseRefAllele.clone(),
        )
        .map(Some);
    }
    Ok(None)
}

fn referenceAllele(loc: &SimpleInterval, reference: impl BasicReference) -> HtsResult<Allele> {
    let bases = reference.getBases(loc)?;
    Allele::create(bases.as_ref(), true).map_err(fail)
}
fn getAnchorBaseRefAllele(
    chr: &str,
    pos: i32,
    reference: impl BasicReference,
) -> HtsResult<Allele> {
    referenceAllele(&interval(chr, pos, pos)?, reference)
}
fn makeEvent(
    kind: &'static str,
    chr: &str,
    start: i32,
    end: i32,
    svlen: i32,
    reference: Allele,
) -> HtsResult<VariantContextBuilder> {
    let alternate = Allele::createAlternate(createBracketedSymbAlleleString(kind)).map_err(fail)?;
    let mut builder = VariantContextBuilder::new();
    builder
        .chr(chr)
        .start(i64::from(start))
        .stop(i64::from(end))
        .alleles(vec![reference, alternate])
        .id(makeID(kind, chr, start, end).as_str())
        .attribute(VCFConstants::END_KEY, end)
        .attribute(SVLEN, svlen)
        .attribute(SVTYPE, kind);
    Ok(builder)
}
pub fn makeDeletion(
    delRange: &SimpleInterval,
    reference: Allele,
) -> HtsResult<VariantContextBuilder> {
    makeEvent(
        SYMB_ALT_STRING_DEL,
        delRange.getContig(),
        delRange.getStart(),
        delRange.getEnd(),
        1i32.wrapping_sub(delRange.size()),
        reference,
    )
}
pub fn makeInsertion(
    chr: &str,
    pos: i32,
    end: i32,
    svLen: i32,
    reference: Allele,
) -> HtsResult<VariantContextBuilder> {
    makeEvent(SYMB_ALT_STRING_INS, chr, pos, end, svLen, reference)
}
pub fn makeInversion(
    region: &SimpleInterval,
    reference: Allele,
) -> HtsResult<VariantContextBuilder> {
    makeEvent(
        SYMB_ALT_STRING_INV,
        region.getContig(),
        region.getStart().wrapping_sub(1),
        region.getEnd(),
        0,
        reference,
    )
}

fn annotate(
    source: &VariantContext,
    events: Vec<VariantContextBuilder>,
) -> HtsResult<Vec<VariantContext>> {
    let names = stringList(source, CONTIG_NAMES);
    let qualities = stringList(source, MAPPING_QUALITIES);
    let length = getInt(source, MAX_ALIGN_LENGTH)?;
    events
        .into_iter()
        .map(|mut event| {
            event
                .attribute(CPX_EVENT_KEY, source.getID())
                .attribute(CONTIG_NAMES, names.clone())
                .attribute(MAPPING_QUALITIES, qualities.clone())
                .attribute(MAX_ALIGN_LENGTH, length);
            event.makeOwned().map_err(fail)
        })
        .collect()
}

pub struct ZeroAndOneSegmentCpxVariantExtractor;
impl ZeroAndOneSegmentCpxVariantExtractor {
    pub fn extract(
        complexVC: &VariantContext,
        reference: impl BasicReference + Copy,
    ) -> HtsResult<Vec<VariantContext>> {
        let segments = getAttributeAsStringList(complexVC, CPX_SV_REF_SEGMENTS);
        let Some(first) = segments.first() else {
            return Self::whenZeroSegments(complexVC, reference);
        };
        let span = parseSpan(first)?;
        let alt = getAttributeAsStringList(complexVC, CPX_EVENT_ALT_ARRANGEMENTS);
        let length = getString(complexVC, SEQ_ALT_HAPLOTYPE)
            .encode_utf16()
            .count() as i32;
        let mut result = Vec::new();
        if let Some(i) = alt
            .iter()
            .position(|s| s == "-1")
            .filter(|_| span.size() > EVENT_SIZE_THRESHOLD)
        {
            Self::whenInversionIsWarranted(&span, i, &alt, reference, &mut result)?;
        } else if let Some(i) = alt.iter().position(|s| s == "1") {
            Self::whenNoDeletionIsAllowed(&span, i, &alt, length, reference, &mut result)?;
        } else {
            Self::whenNoInvAndNoAsIsAppearance(&span, length, reference, &mut result)?;
        }
        annotate(complexVC, result)
    }

    fn whenZeroSegments(
        vc: &VariantContext,
        reference: impl BasicReference,
    ) -> HtsResult<Vec<VariantContext>> {
        let chr = vc.getContig();
        let pos = vc.getStart();
        let anchor = getAnchorBaseRefAllele(chr, pos, reference)?;
        let length =
            (getString(vc, SEQ_ALT_HAPLOTYPE).encode_utf16().count() as i32).wrapping_sub(2);
        let qualities = stringList(vc, MAPPING_QUALITIES);
        let max = getInt(vc, MAX_ALIGN_LENGTH)?;
        let mut builder = makeInsertion(chr, pos, pos, length, anchor)?;
        builder
            .attribute(CPX_EVENT_KEY, vc.getID())
            .attribute(
                CONTIG_NAMES,
                vc.getAttribute(CONTIG_NAMES)
                    .cloned()
                    .unwrap_or(VariantAttribute::Null),
            )
            .attribute(MAPPING_QUALITIES, qualities)
            .attribute(MAX_ALIGN_LENGTH, max);
        Ok(vec![builder.makeOwned().map_err(fail)?])
    }
    fn whenInversionIsWarranted(
        span: &SimpleInterval,
        index: usize,
        alt: &[String],
        reference: impl BasicReference + Copy,
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        let chr = span.getContig();
        let anchor = getAnchorBaseRefAllele(chr, span.getStart(), reference)?;
        result.push(makeInversion(span, anchor)?);
        let front = getAnchorBaseRefAllele(chr, span.getStart() - 1, reference)?;
        let rear = getAnchorBaseRefAllele(chr, span.getEnd(), reference)?;
        Self::extractFrontAndRearInsertions(span, index, alt, &front, &rear, result)
    }
    fn whenNoDeletionIsAllowed(
        span: &SimpleInterval,
        index: usize,
        alt: &[String],
        length: i32,
        reference: impl BasicReference + Copy,
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        let net = length.wrapping_sub(span.size());
        if net > EVENT_SIZE_THRESHOLD {
            let chr = span.getContig();
            let start = span.getStart() - 1;
            let end = span.getEnd();
            let front = getAnchorBaseRefAllele(chr, start, reference)?;
            let rear = getAnchorBaseRefAllele(chr, end, reference)?;
            if alt.last().is_some_and(|s| s == "1") {
                result.push(makeInsertion(chr, start, start, net, front)?);
            } else if index == 0 {
                // The upstream rear-only branch passes the front reference allele.
                result.push(makeInsertion(chr, end, end, net, front)?);
            } else {
                Self::extractFrontAndRearInsertions(span, index, alt, &front, &rear, result)?;
            }
        }
        Ok(())
    }
    fn whenNoInvAndNoAsIsAppearance(
        span: &SimpleInterval,
        length: i32,
        reference: impl BasicReference,
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        let chr = span.getContig();
        let start = span.getStart();
        let end = span.getEnd() - 1;
        if span.size() > EVENT_SIZE_THRESHOLD {
            let anchor = getAnchorBaseRefAllele(chr, start, reference)?;
            result.push(makeDeletion(&interval(chr, start, end)?, anchor.clone())?);
            if length.wrapping_sub(2) > EVENT_SIZE_THRESHOLD {
                result.push(makeInsertion(chr, start, start, length, anchor)?);
            }
        } else if length.wrapping_sub(2) > EVENT_SIZE_THRESHOLD {
            let fat = referenceAllele(&interval(chr, start, end)?, reference)?;
            result.push(makeInsertion(
                chr,
                start,
                end,
                length.wrapping_sub(span.size()),
                fat,
            )?);
        }
        Ok(())
    }
    fn extractFrontAndRearInsertions(
        span: &SimpleInterval,
        index: usize,
        alt: &[String],
        front: &Allele,
        rear: &Allele,
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        for (fromFront, pos, base) in [
            (true, span.getStart() - 1, front),
            (false, span.getEnd(), rear),
        ] {
            let locus = interval(span.getContig(), pos, pos)?;
            if let Some(event) = getInsFromOneEnd(
                fromFront,
                index as i32,
                &locus,
                base,
                &[span.size()],
                alt,
                true,
            )? {
                result.push(event);
            }
        }
        Ok(())
    }
}

#[derive(Clone)]
struct Segment<'a>(&'a SimpleInterval);
impl JavaHash for Segment<'_> {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}
impl JavaEq for Segment<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}
fn treeBin<T>(_: T) -> Failure {
    Failure(
        69,
        "JDK tree bins are unavailable for CPX variant keys".into(),
    )
}

pub struct RelevantAttributes {
    id: String,
    referenceSegments: Vec<SimpleInterval>,
    altArrangements: Vec<String>,
}
impl RelevantAttributes {
    pub fn new(complexVC: &VariantContext) -> HtsResult<Self> {
        let id = complexVC.getID().to_owned();
        let referenceSegments = getAttributeAsStringList(complexVC, CPX_SV_REF_SEGMENTS)
            .iter()
            .map(|s| parseSpan(s))
            .collect::<HtsResult<_>>()?;
        let altArrangements = getAttributeAsStringList(complexVC, CPX_EVENT_ALT_ARRANGEMENTS);
        Ok(Self {
            id,
            referenceSegments,
            altArrangements,
        })
    }
}

pub fn getMissingAndPresentAndInvertedSegments(
    refSegments: &[SimpleInterval],
    altArrangements: &[String],
) -> HtsResult<(Vec<SimpleInterval>, BTreeSet<i32>, Vec<i32>)> {
    let mut inverted = Vec::new();
    let mut present = BTreeSet::new();
    for s in altArrangements {
        if s.contains(':') {
            continue;
        }
        if let Some(index) = s.strip_prefix('-') {
            inverted.push(number(index)?);
        } else if !s.starts_with(UNMAPPED_INSERTION) {
            present.insert(number(s)?);
        }
    }
    // deletionConsistencyCheck can return on the first segment. Iteration
    // thus follows the JDK collector's HashSet encounter order.
    let mut missing = JavaSet::new();
    for (i, segment) in refSegments.iter().enumerate() {
        let index = i as i32 + 1;
        if !(present.contains(&index) || inverted.contains(&index)) {
            missing.add(Segment(segment)).map_err(treeBin)?;
        }
    }
    let ordered = missing
        .iter()
        .map_err(treeBin)?
        .map(|s| s.0.clone())
        .collect();
    Ok((ordered, present, inverted))
}

pub struct MultiSegmentsCpxVariantExtractor;
impl MultiSegmentsCpxVariantExtractor {
    pub fn extract(
        complexVC: &VariantContext,
        reference: impl BasicReference + Copy,
    ) -> HtsResult<Vec<VariantContext>> {
        let info = RelevantAttributes::new(complexVC)?;
        let segments = &info.referenceSegments;
        let alt = &info.altArrangements;
        let (missing, present, inverted) = getMissingAndPresentAndInvertedSegments(segments, alt)?;
        let mut result = Vec::new();
        let idx = Self::findAllSegments(alt, segments.len() as i32);
        if idx >= 0 {
            Self::whenAllSegmentsAppearAsIs(complexVC, reference, segments, alt, &mut result, idx)?;
        } else {
            if !inverted.is_empty() {
                Self::extractInversions(reference, segments, &present, &inverted, &mut result)?;
            }
            if !missing.is_empty() {
                Self::extractDeletions(reference, &missing, &mut result)?;
            }
            Self::extractFrontAndRearInsertions(complexVC, segments, alt, reference, &mut result)?;
        }
        annotate(complexVC, result)
    }
    pub fn findAllSegments(altArrangement: &[String], segmentCount: i32) -> i32 {
        let mut lookingFor = segmentCount;
        let last = segmentCount.to_string();
        for (i, description) in altArrangement.iter().enumerate().rev() {
            if *description == lookingFor.to_string() {
                if lookingFor == 1 {
                    return i as i32;
                }
                lookingFor = lookingFor.wrapping_sub(1);
            } else {
                lookingFor = if *description == last {
                    segmentCount.wrapping_sub(1)
                } else {
                    segmentCount
                };
            }
        }
        -1
    }

    fn whenAllSegmentsAppearAsIs(
        vc: &VariantContext,
        reference: impl BasicReference + Copy,
        segments: &[SimpleInterval],
        alt: &[String],
        result: &mut Vec<VariantContextBuilder>,
        idx: i32,
    ) -> HtsResult<()> {
        let lengths = segments
            .iter()
            .map(SimpleInterval::size)
            .collect::<Vec<_>>();
        let last = idx + segments.len() as i32 - 1;
        if idx != 0 {
            let start = vc.getStart().wrapping_sub(1);
            let loc = interval(vc.getContig(), start, start)?;
            let anchor = referenceAllele(&loc, reference)?;
            if let Some(ins) = getInsFromOneEnd(true, idx, &loc, &anchor, &lengths, alt, true)? {
                result.push(ins);
            }
        }
        if last < alt.len() as i32 - 1 {
            let loc = interval(vc.getContig(), vc.getEnd(), vc.getEnd())?;
            let anchor = referenceAllele(&loc, reference)?;
            if let Some(ins) = getInsFromOneEnd(false, last, &loc, &anchor, &lengths, alt, true)? {
                result.push(ins);
            }
        }
        Ok(())
    }

    fn extractInversions(
        reference: impl BasicReference + Copy,
        segments: &[SimpleInterval],
        present: &BTreeSet<i32>,
        inverted: &[i32],
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        for &i in inverted {
            let k = i.wrapping_sub(1);
            let span = segments
                .get(k as usize)
                .ok_or_else(|| bounds(k, segments.len()))?;
            if span.size() > EVENT_SIZE_THRESHOLD && !present.contains(&i) {
                let anchor = getAnchorBaseRefAllele(span.getContig(), span.getStart(), reference)?;
                result.push(makeInversion(span, anchor)?);
            }
        }
        Ok(())
    }

    fn extractDeletions(
        reference: impl BasicReference + Copy,
        missing: &[SimpleInterval],
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        for gone in Self::compactifyMissingSegments(missing)? {
            if gone.size() > EVENT_SIZE_THRESHOLD {
                let anchor = getAnchorBaseRefAllele(gone.getContig(), gone.getStart(), reference)?;
                result.push(makeDeletion(
                    &interval(gone.getContig(), gone.getStart(), gone.getEnd() - 1)?,
                    anchor,
                )?);
            }
        }
        Ok(())
    }

    pub fn compactifyMissingSegments(
        missingSegments: &[SimpleInterval],
    ) -> HtsResult<Vec<SimpleInterval>> {
        let mut sorted = missingSegments.to_vec();
        sorted.sort_by_key(SimpleInterval::getStart);
        let mut iter = sorted.into_iter();
        let mut current = iter
            .next()
            .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))?;
        let mut result = Vec::with_capacity(missingSegments.len());
        for next in iter {
            if current.overlapsWithMargin(Some(&next), 1).map_err(fail)? {
                current = interval(current.getContig(), current.getStart(), next.getEnd())?;
            } else {
                result.push(current);
                current = next;
            }
        }
        result.push(current);
        Ok(result)
    }

    fn extractFrontAndRearInsertions(
        vc: &VariantContext,
        segments: &[SimpleInterval],
        alt: &[String],
        reference: impl BasicReference + Copy,
        result: &mut Vec<VariantContextBuilder>,
    ) -> HtsResult<()> {
        let lengths = segments
            .iter()
            .map(SimpleInterval::size)
            .collect::<Vec<_>>();
        let front = alt
            .iter()
            .take_while(|s| Self::descriptionIndicatesInsertion(s))
            .count() as i32;
        let rear = alt
            .iter()
            .rposition(|s| !Self::descriptionIndicatesInsertion(s))
            .map_or(-1, |i| i as i32);
        for (fromFront, idx, pos, skip) in [
            (true, front, vc.getStart(), front == 0),
            (false, rear, vc.getEnd(), rear == alt.len() as i32 - 1),
        ] {
            if skip {
                continue;
            }
            let loc = interval(vc.getContig(), pos, pos)?;
            let allele = referenceAllele(&loc, reference)?;
            if let Some(event) =
                getInsFromOneEnd(fromFront, idx, &loc, &allele, &lengths, alt, true)?
            {
                result.push(event);
            }
        }
        Ok(())
    }
    pub fn descriptionIndicatesInsertion(description: &str) -> bool {
        description.starts_with(UNMAPPED_INSERTION) || !isCreatable(description)
    }
}

pub fn postProcessConvertShortDupToIns(simple: VariantContext) -> HtsResult<VariantContext> {
    if getString(&simple, SVTYPE) == SYMB_ALT_STRING_DUP {
        let duplicated = parseSpan(&getString(&simple, DUP_REPEAT_UNIT_REF_SPAN))?;
        if duplicated.size() <= EVENT_SIZE_THRESHOLD {
            let mut builder = VariantContextBuilder::fromVariant(&simple);
            let alternate =
                Allele::createAlternate(createBracketedSymbAlleleString(SYMB_ALT_STRING_INS))
                    .map_err(fail)?;
            builder
                .alleles(vec![simple.getReference().clone(), alternate])
                .rmAttribute(SVTYPE)
                .attribute(SVTYPE, SYMB_ALT_STRING_INS);
            return builder.makeOwned().map_err(fail);
        }
    }
    Ok(simple)
}

pub fn postProcessConvertReplacementToFatInsOrInsAndDel(
    simple: VariantContext,
    reference: impl BasicReference,
) -> HtsResult<Vec<VariantContext>> {
    if getString(&simple, SVTYPE) != SYMB_ALT_STRING_DEL {
        return Ok(vec![simple]);
    }
    let deletion = getInt(&simple, SVLEN)?.wrapping_neg();
    let insertion = getInt(&simple, INSERTED_SEQUENCE_LENGTH)?;
    let chr = simple.getContig();
    let start = simple.getStart();
    let end = simple.getEnd();
    if insertion <= EVENT_SIZE_THRESHOLD {
        return Ok(if deletion > EVENT_SIZE_THRESHOLD {
            vec![simple]
        } else {
            Vec::new()
        });
    }
    if deletion > EVENT_SIZE_THRESHOLD {
        let mut ins = makeInsertion(chr, start, start, insertion, simple.getReference().clone())?;
        let mut del = makeDeletion(&interval(chr, start, end)?, simple.getReference().clone())?;
        for (k, v) in simple.getAttributes() {
            if !matches!(k.as_str(), INSERTED_SEQUENCE_MAPPINGS | SVLEN | SVTYPE) {
                ins.attribute(k, v.clone());
                del.attribute(k, v.clone());
            }
        }
        ins.rmAttribute(HOMOLOGY)
            .rmAttribute(HOMOLOGY_LENGTH)
            .rmAttribute(VCFConstants::END_KEY)
            .attribute(VCFConstants::END_KEY, start)
            .attribute(LINK, makeID(SYMB_ALT_STRING_DEL, chr, start, end));
        del.rmAttribute(INSERTED_SEQUENCE)
            .rmAttribute(INSERTED_SEQUENCE_LENGTH)
            .rmAttribute(SEQ_ALT_HAPLOTYPE)
            .attribute(LINK, makeID(SYMB_ALT_STRING_INS, chr, start, start));
        Ok(vec![
            del.makeOwned().map_err(fail)?,
            ins.makeOwned().map_err(fail)?,
        ])
    } else {
        let anchor = referenceAllele(&interval(chr, start, end)?, reference)?;
        let mut fat = makeInsertion(chr, start, end, insertion, anchor)?;
        for (k, v) in simple.getAttributes() {
            if !matches!(
                k.as_str(),
                INSERTED_SEQUENCE_MAPPINGS | HOMOLOGY_LENGTH | HOMOLOGY | SVLEN | SVTYPE
            ) {
                fat.attribute(k, v.clone());
            }
        }
        fat.id(simple.getID().replace("DEL", "INS").as_str());
        Ok(vec![fat.makeOwned().map_err(fail)?])
    }
}
pub fn isConsistentWithCPX(
    simple: &VariantContext,
    attributes: &RelevantAttributes,
) -> HtsResult<bool> {
    match getString(simple, SVTYPE).as_str() {
        SYMB_ALT_STRING_DEL => {
            let (missing, _, _) = getMissingAndPresentAndInvertedSegments(
                &attributes.referenceSegments,
                &attributes.altArrangements,
            )?;
            deletionConsistencyCheck(simple, &missing)
        }
        SYMB_ALT_STRING_INV => Ok(false),
        _ => Ok(true),
    }
}
pub fn deletionConsistencyCheck(
    simple: &VariantContext,
    missingSegments: &[SimpleInterval],
) -> HtsResult<bool> {
    if missingSegments.is_empty() {
        return Ok(false);
    }
    let deleted = interval(
        simple.getContig(),
        simple.getStart().wrapping_add(1),
        simple.getEnd(),
    )?;
    let one = SVInterval::new(0, deleted.getStart() - 1, deleted.getEnd())?;
    for missing in missingSegments {
        if !missing.overlaps(Some(&deleted)) {
            return Ok(false);
        }
        let two = SVInterval::new(0, missing.getStart() - 1, missing.getEnd())?;
        if (missing.size() - deleted.size()).abs() > 2 {
            return Ok(false);
        }
        if (missing.size().min(deleted.size()) - two.overlapLen(one)).abs() <= 2 {
            return Ok(true);
        }
    }
    Ok(false)
}
pub fn filterForConsistency(
    variants: &[VariantContext],
    byContig: &HashMap<String, RelevantAttributes>,
    reference: impl BasicReference + Copy,
) -> HtsResult<Vec<VariantContext>> {
    filterByAttributes(variants, |name| byContig.get(name), reference)
}
pub(crate) fn filterByAttributes<'a>(
    variants: &[VariantContext],
    lookup: impl Fn(&str) -> Option<&'a RelevantAttributes>,
    reference: impl BasicReference + Copy,
) -> HtsResult<Vec<VariantContext>> {
    let mut result = Vec::new();
    for vc in variants {
        let mut ids = Vec::new();
        for name in getAttributeAsStringList(vc, CONTIG_NAMES) {
            if let Some(info) = lookup(&name) {
                if isConsistentWithCPX(vc, info)? {
                    ids.push(info.id.as_str());
                }
            } else if getString(vc, SVTYPE) != SYMB_ALT_STRING_INV {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
        }
        if ids.is_empty() {
            continue;
        }
        let mut builder = VariantContextBuilder::fromVariant(vc);
        builder
            .id(format!(
                "{}{INTERVAL_VARIANT_ID_FIELD_SEPARATOR}{CPX_DERIVED_POSTFIX_STRING}",
                vc.getID()
            )
            .as_str())
            .attribute(CPX_EVENT_KEY, ids.join(","));
        let simple = postProcessConvertShortDupToIns(builder.makeOwned().map_err(fail)?)?;
        result.extend(postProcessConvertReplacementToFatInsOrInsAndDel(
            simple, reference,
        )?);
    }
    Ok(result)
}

#[derive(Clone)]
struct AnnotatedInterval<'a> {
    sourceVC: &'a VariantContext,
    interval: SimpleInterval,
    kind: String,
    svlen: i32,
}
impl<'a> AnnotatedInterval<'a> {
    fn new(sourceVC: &'a VariantContext) -> HtsResult<Self> {
        Ok(Self {
            sourceVC,
            interval: interval(sourceVC.getContig(), sourceVC.getStart(), sourceVC.getEnd())?,
            kind: getString(sourceVC, SVTYPE),
            svlen: getInt(sourceVC, SVLEN)?,
        })
    }
}
impl JavaEq for AnnotatedInterval<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self.svlen == other.svlen
            && self.interval == other.interval
            && self.sourceVC.getID() == other.sourceVC.getID()
            && self.kind == other.kind
            && self.sourceVC.getAlleles() == other.sourceVC.getAlleles()
    }
}
impl JavaHash for AnnotatedInterval<'_> {
    fn java_hash(&self) -> i32 {
        let alleles = self
            .sourceVC
            .getAlleles()
            .iter()
            .map(Allele::hashCode)
            .fold(1, combine);
        [
            self.sourceVC.getID().java_hash(),
            self.kind.java_hash(),
            self.svlen,
            alleles,
        ]
        .into_iter()
        .fold(self.interval.hashCode(), combine)
    }
}
type Associations<'a> = JavaMap<AnnotatedInterval<'a>, (Vec<String>, Vec<String>)>;
fn getAnnotatedIntervalToSourceCpxIDsAndContigNames(
    variants: &[VariantContext],
) -> HtsResult<Associations<'_>> {
    // The source first removes duplicates within one stream in a HashSet,
    // then populates a HashMap in set encounter order.
    let mut keys = JavaSet::new();
    for vc in variants {
        keys.add(AnnotatedInterval::new(vc)?).map_err(treeBin)?;
    }
    let mut associations = JavaMap::new();
    for key in keys.iter().map_err(treeBin)? {
        let names = getAttributeAsStringList(key.sourceVC, CONTIG_NAMES);
        let ids = getAttributeAsStringList(key.sourceVC, CPX_EVENT_KEY);
        associations
            .put(key.clone(), (ids, names))
            .map_err(treeBin)?;
    }
    Ok(associations)
}
fn joinDistinct(first: &[String], second: &[String]) -> String {
    let mut values = first
        .iter()
        .chain(second)
        .map(String::as_str)
        .collect::<Vec<_>>();
    values.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    values.dedup();
    values.join(",")
}
pub fn removeDuplicates(
    sourceWithLessAnnotations: &[VariantContext],
    sourceWithMoreAnnotations: &[VariantContext],
) -> HtsResult<Vec<VariantContext>> {
    let mut less = getAnnotatedIntervalToSourceCpxIDsAndContigNames(sourceWithLessAnnotations)?;
    let more = getAnnotatedIntervalToSourceCpxIDsAndContigNames(sourceWithMoreAnnotations)?;
    let mut result =
        Vec::with_capacity(sourceWithLessAnnotations.len() + sourceWithMoreAnnotations.len());
    for (key, (ids, names)) in more.entrySet().map_err(treeBin)? {
        if let Some((otherIds, otherNames)) = less.remove(key).map_err(treeBin)? {
            let mut vc = VariantContextBuilder::fromVariant(key.sourceVC);
            vc.rmAttribute(CPX_EVENT_KEY)
                .attribute(CPX_EVENT_KEY, joinDistinct(ids, &otherIds))
                .rmAttribute(CONTIG_NAMES)
                .attribute(CONTIG_NAMES, joinDistinct(names, &otherNames));
            result.push(vc.makeOwned().map_err(fail)?);
        } else {
            result.push(key.sourceVC.clone());
        }
    }
    result.extend(
        less.keySet()
            .map_err(treeBin)?
            .map(|key| key.sourceVC.clone()),
    );
    Ok(result)
}

#[cfg(feature = "gkl-bgzf")]
use {
    crate::{
        queryname_sam::sam_error,
        sv_contig_chimeric_alignment_interpreter::discoverVariantsFromChimerasInPartitions,
        sv_discover_from_local_assembly_contig_alignments_spark::preprocessInPartitions,
        sv_discovery_input_metadata::SvDiscoveryInputMetaData as Metadata,
    },
    ruhtsjdk::htsjdk::samtools::SAMRecord,
};

#[cfg(feature = "gkl-bgzf")]
pub fn extract<F>(
    complexVariants: &[VariantContext],
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
) -> HtsResult<ExtractedSimpleVariants> {
    extractWithTruth(complexVariants, metadata, assemblyRawAlignments, None, 50)
}

#[cfg(feature = "gkl-bgzf")]
pub fn extractWithTruth<F>(
    complexVariants: &[VariantContext],
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
) -> HtsResult<ExtractedSimpleVariants> {
    extractInPartitions(
        complexVariants,
        metadata,
        assemblyRawAlignments,
        truthVCF,
        truthIntervalPadding,
        None,
    )
}
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn extractInPartitions<F>(
    complexVariants: &[VariantContext],
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
    partitions: Option<std::num::NonZeroUsize>,
) -> HtsResult<ExtractedSimpleVariants> {
    let reference = metadata.getReferenceData().getReferenceBroadcast();
    let mut zeroOrOne = Vec::new();
    let mut multi = Vec::new();
    // Retain encounter order within both classes, and finish all short
    // events before starting the multi-segment extraction.
    for vc in complexVariants {
        if getAttributeAsStringList(vc, CPX_SV_REF_SEGMENTS).len() < 2 {
            zeroOrOne.extend(ZeroAndOneSegmentCpxVariantExtractor::extract(
                vc, reference,
            )?);
        } else {
            multi.push(vc);
        }
    }
    let mut less = Vec::new();
    for vc in &multi {
        less.extend(MultiSegmentsCpxVariantExtractor::extract(vc, reference)?);
    }
    let more = reInterpretMultiSegmentComplexVarThroughAlignmentPairIteration(
        multi,
        metadata,
        assemblyRawAlignments,
        truthVCF,
        truthIntervalPadding,
        partitions,
    )?;
    Ok(ExtractedSimpleVariants::new(
        zeroOrOne,
        removeDuplicates(&less, &more)?,
    ))
}

#[cfg(feature = "gkl-bgzf")]
pub fn reInterpretMultiSegmentComplexVarThroughAlignmentPairIteration<'a, F>(
    multiSegmentCalls: impl IntoIterator<Item = &'a VariantContext>,
    metadata: &Metadata<'_, '_, F>,
    assemblyRawAlignments: &[SAMRecord],
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
    partitions: Option<std::num::NonZeroUsize>,
) -> HtsResult<Vec<VariantContext>> {
    let mut attributes = Vec::new();
    let mut byName = HashMap::new();
    for vc in multiSegmentCalls {
        let index = attributes.len();
        attributes.push(RelevantAttributes::new(vc)?);
        for name in getAttributeAsStringList(vc, CONTIG_NAMES) {
            // collectAsMap keeps the last assignment for a duplicate name.
            byName.insert(name, index);
        }
    }
    let mut relevant = Vec::new();
    if !byName.is_empty() {
        for record in assemblyRawAlignments {
            if record
                .tryGetReadName()
                .map_err(sam_error)?
                .is_some_and(|name| byName.contains_key(name))
            {
                relevant.push(record.clone());
            }
        }
    }
    let contigs = preprocessInPartitions(metadata, &relevant, partitions)?;
    let sources = contigs
        .getContigsWithSignatureClassifiedAsComplex()
        .iter()
        .map(|c| c.getSourceContig());
    let pairs = discoverVariantsFromChimerasInPartitions(
        metadata,
        sources,
        truthVCF,
        truthIntervalPadding,
        partitions,
    )?;
    filterByAttributes(
        &pairs,
        |name| byName.get(name).map(|&i| &attributes[i]),
        metadata.getReferenceData().getReferenceBroadcast(),
    )
}
