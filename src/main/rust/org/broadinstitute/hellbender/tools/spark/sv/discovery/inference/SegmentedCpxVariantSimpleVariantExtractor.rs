//! Decompose annotated CPX records and reconcile them with the calls from
//! assembly contigs selected by the original multi-segment evidence names.
#![allow(non_snake_case)]
use crate::{
    cpx_canonical::UNMAPPED_INSERTION,
    cpx_inducing_contig::{combine, interval, stringHash},
    failure::{Failure, HtsResult},
    feature_codec::parseInt,
    gatksv_vcf_constants as V,
    number_utils::isCreatable,
    simple_interval::SimpleInterval as Span,
    structural_variation_discovery_arguments::STRUCTURAL_VARIANT_SIZE_LOWER_BOUND as MIN_SIZE,
    sv_annotation_utils::getAttributeAsStringList as strings,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, VariantAttribute as Attr, VariantContext as Record, VariantContextBuilder as Builder},
    vcf::VCFConstants,
};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::{hash_map::HashMap as OrderedMap, hash_set::HashSet as OrderedSet},
};
use std::collections::{BTreeSet, HashMap, HashSet};

fn unsupported(e: impl std::fmt::Debug) -> Failure {
    Failure(69, format!("Unsupported CPX collection operation: {e:?}"))
}

struct SpanKey<'a>(&'a Span);

impl JavaEq for SpanKey<'_> {
    fn java_equals(&self, other: &Self) -> bool { self.0 == other.0 }
}
impl JavaHash for SpanKey<'_> {
    fn java_hash(&self) -> i32 { self.0.hashCode() }
}

fn failure(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}

fn span(text: &str) -> HtsResult<Span> {
    Span::parse(Some(text)).map_err(failure)
}

fn base(
    reference: &mut impl FnMut(&Span) -> HtsResult<Vec<u8>>,
    chr: &str,
    start: i32,
    end: i32,
) -> HtsResult<Allele> {
    let bytes = reference(&interval(chr, start, end)?)?;
    Allele::create(bytes, true).map_err(|e| failure(format!("{}: {}", e.className(), e)))
}

fn makeID(kind: &str, chr: &str, start: i32, end: i32) -> String {
    let sep = V::INTERVAL_VARIANT_ID_FIELD_SEPARATOR;
    format!("{kind}{sep}{chr}{sep}{start}{sep}{end}{sep}CPX_DERIVED")
}

fn builder(
    kind: &'static str, chr: &str, start: i32, end: i32, len: i32, anchor: Allele,
) -> HtsResult<Builder> {
    let mut b = Builder::new();
    let alt = Allele::createAlternate(format!("<{kind}>")).map_err(failure)?;
    b.chr(chr).start(i64::from(start)).stop(i64::from(end))
        .alleles(vec![anchor, alt])
        .id(makeID(kind, chr, start, end).as_str())
        .attribute(VCFConstants::END_KEY, end)
        .attribute(V::SVLEN, len)
        .attribute(V::SVTYPE, kind);
    Ok(b)
}

fn makeDeletion(gone: &Span, anchor: Allele) -> HtsResult<Builder> {
    builder(V::SYMB_ALT_STRING_DEL, gone.getContig(), gone.getStart(), gone.getEnd(),
        1 - gone.size(), anchor)
}

fn makeInversion(region: &Span, anchor: Allele) -> HtsResult<Builder> {
    // The reference allele is fetched at the unshifted start in GATK 4.7.
    builder(V::SYMB_ALT_STRING_INV, region.getContig(), region.getStart() - 1,
        region.getEnd(), 0, anchor)
}

fn makeInsertion(chr: &str, start: i32, end: i32, len: i32, anchor: Allele) -> HtsResult<Builder> {
    builder(V::SYMB_ALT_STRING_INS, chr, start, end, len, anchor)
}

fn segment<T>(segments: &[T], number: i32) -> HtsResult<&T> {
    let idx = number.wrapping_sub(1);
    segments.get(idx as usize).ok_or_else(|| failure(format!(
        "java.lang.IndexOutOfBoundsException: Index {idx} out of bounds for length {}",
        segments.len()
    )))
}

pub fn getInsLen(description: &str, lengths: &[i32]) -> HtsResult<i32> {
    if let Some(tail) = description.strip_prefix(UNMAPPED_INSERTION) {
        let Some(delimiter) = tail.chars().next() else {
            return Err(failure(format!("java.lang.StringIndexOutOfBoundsException: begin 5, end {}, length {}",
                description.len(), description.len())));
        };
        return parseInt(&tail[delimiter.len_utf8()..]);
    }
    let unsigned = description.strip_prefix('-').unwrap_or(description);
    if isCreatable(description) {
        Ok(*segment(lengths, parseInt(unsigned)?)?)
    } else {
        Ok(span(unsigned)?.size())
    }
}

fn descriptionIndicatesInsertion(text: &str) -> bool {
    text.starts_with(UNMAPPED_INSERTION) || !isCreatable(text)
}

/// Find the rightmost complete, consecutive forward run. Repeated copies
/// shift the insertion to the left of the last complete run.
pub fn findAllSegments(arrangement: &[String], count: usize) -> Option<usize> {
    if count == 0 || count > arrangement.len() {
        return None;
    }
    let mut expected = count;
    let last = count.to_string();
    for (index, item) in arrangement.iter().enumerate().rev() {
        if item == &expected.to_string() {
            if expected == 1 { return Some(index); }
            expected -= 1;
        } else {
            expected = if item == &last { count - 1 } else { count };
        }
    }
    None
}

#[derive(Debug)]
pub struct SegmentMembership {
    /// The deletion check can return early on the first non-overlap.
    /// Preserve the ordinal iteration of the original set.
    pub missing: Vec<Span>,
    pub present: BTreeSet<i32>,
    pub inverted: Vec<i32>,
}

pub fn getMissingAndPresentAndInvertedSegments(
    segments: &[Span], arrangements: &[String],
) -> HtsResult<SegmentMembership> {
    let mut present = BTreeSet::new();
    let mut inverted = Vec::new();
    let mut seen = HashSet::new();
    for item in arrangements {
        if item.contains(':') || item.starts_with(UNMAPPED_INSERTION) { continue; }
        if let Some(value) = item.strip_prefix('-') {
            let n = parseInt(value)?;
            inverted.push(n);
            seen.insert(n);
        } else {
            let n = parseInt(item)?;
            present.insert(n);
            seen.insert(n);
        }
    }
    let mut ordered = OrderedSet::new();
    for (i, s) in segments.iter().enumerate() {
        if !seen.contains(&((i + 1) as i32)) {
            ordered.add(SpanKey(s)).map_err(unsupported)?;
        }
    }
    let missing = ordered.iter().map_err(unsupported)?.map(|key| key.0.clone()).collect();
    Ok(SegmentMembership { missing, present, inverted })
}

pub fn compactifyMissingSegments(missing: &[Span]) -> HtsResult<Vec<Span>> {
    let mut items = missing.iter().collect::<Vec<_>>();
    items.sort_by_key(|s| s.getStart());
    let mut result: Vec<Span> = Vec::new();
    for item in items {
        if let Some(prev) = result.last_mut() {
            if prev.overlapsWithMargin(Some(item), 1).map_err(failure)? {
                *prev = interval(prev.getContig(), prev.getStart(), item.getEnd())?;
                continue;
            }
        }
        result.push(item.clone());
    }
    if result.is_empty() { return Err(failure("java.util.NoSuchElementException")); }
    Ok(result)
}

fn addEndInsertion(
    calls: &mut Vec<Builder>, chr: &str, pos: i32, anchor: Allele,
    pieces: &[String], lengths: &[i32],
) -> HtsResult<()> {
    // Both extractor paths add one shared boundary base before testing size.
    if let Some(call) = getInsFromOneEnd(chr, pos, pos, anchor, pieces, lengths, true)? {
        calls.push(call);
    }
    Ok(())
}

/// The caller passes the chosen prefix or suffix as a slice. This also
/// handles empty flanks without a signed index or a sentinel.
pub fn getInsFromOneEnd(
    chr: &str, start: i32, end: i32, anchor: Allele,
    pieces: &[String], lengths: &[i32], includeSharedBase: bool,
) -> HtsResult<Option<Builder>> {
    let mut length = i32::from(includeSharedBase);
    for piece in pieces {
        length = length.wrapping_add(getInsLen(piece, lengths)?);
    }
    if length >= MIN_SIZE {
        return makeInsertion(chr, start, end, length, anchor).map(Some);
    }
    Ok(None)
}

fn oneSegment(
    region: &Span, order: &[String], altLen: i32,
    reference: &mut impl FnMut(&Span) -> HtsResult<Vec<u8>>,
    calls: &mut Vec<Builder>,
) -> HtsResult<()> {
    let (chr, start, end) = (region.getContig(), region.getStart(), region.getEnd());
    let inverted = order.iter().position(|s| s == "-1").filter(|_| region.size() >= MIN_SIZE);
    let present = order.iter().position(|s| s == "1");
    let gain = altLen.wrapping_sub(region.size());
    if let Some(index) = inverted.or(present) {
        if inverted.is_some() {
            calls.push(makeInversion(region, base(reference, chr, start, start)?)?);
        } else if gain < MIN_SIZE {
            return Ok(());
        }
        let front = base(reference, chr, start - 1, start - 1)?;
        let rear = base(reference, chr, end, end)?;
        if inverted.is_none() && order.last().is_some_and(|s| s == "1") {
            calls.push(makeInsertion(chr, start - 1, start - 1, gain, front)?);
        } else if inverted.is_none() && index == 0 {
            // The original fetches both bases, then uses the front allele here.
            calls.push(makeInsertion(chr, end, end, gain, front)?);
        } else {
            addEndInsertion(calls, chr, start - 1, front, &order[..index], &[region.size()])?;
            addEndInsertion(calls, chr, end, rear, &order[index + 1..], &[region.size()])?;
        }
    } else if region.size() >= MIN_SIZE {
        let anchor = base(reference, chr, start, start)?;
        calls.push(makeDeletion(&interval(chr, start, end - 1)?, anchor.clone())?);
        if altLen.wrapping_sub(2) >= MIN_SIZE {
            calls.push(makeInsertion(chr, start, start, altLen, anchor)?);
        }
    } else if altLen.wrapping_sub(2) >= MIN_SIZE {
        let bases = base(reference, chr, start, end - 1)?;
        calls.push(makeInsertion(chr, start, end - 1, gain, bases)?);
    }
    Ok(())
}

fn multipleSegments(
    record: &Record, segments: &[Span], order: &[String],
    reference: &mut impl FnMut(&Span) -> HtsResult<Vec<u8>>,
    calls: &mut Vec<Builder>,
) -> HtsResult<()> {
    let membership = getMissingAndPresentAndInvertedSegments(segments, order)?;
    let lengths = segments.iter().map(Span::size).collect::<Vec<_>>();
    let chr = record.getContig();
    let end = record.getEnd();
    let (start, left, right) = if let Some(i) = findAllSegments(order, segments.len()) {
        (record.getStart() - 1, i, i + segments.len())
    } else {
        for &n in &membership.inverted {
            let r = segment(segments, n)?;
            if r.size() >= MIN_SIZE && !membership.present.contains(&n) {
                let a = base(reference, r.getContig(), r.getStart(), r.getStart())?;
                calls.push(makeInversion(r, a)?);
            }
        }
        if !membership.missing.is_empty() {
            for r in compactifyMissingSegments(&membership.missing)? {
                if r.size() >= MIN_SIZE {
                    let a = base(reference, r.getContig(), r.getStart(), r.getStart())?;
                    let range = interval(r.getContig(), r.getStart(), r.getEnd() - 1)?;
                    calls.push(makeDeletion(&range, a)?);
                }
            }
        }
        let front = order.iter().take_while(|s| descriptionIndicatesInsertion(s)).count();
        let rear = order.iter().rev().take_while(|s| descriptionIndicatesInsertion(s)).count();
        (record.getStart(), front, order.len() - rear)
    };
    if left > 0 {
        let anchor = base(reference, chr, start, start)?;
        addEndInsertion(calls, chr, start, anchor, &order[..left], &lengths)?;
    }
    if right < order.len() {
        let anchor = base(reference, chr, end, end)?;
        addEndInsertion(calls, chr, end, anchor, &order[right..], &lengths)?;
    }
    Ok(())
}

fn list(values: Vec<String>) -> Attr {
    Attr::List(values.into_iter().map(Attr::String).collect())
}

fn finish(builder: Builder) -> HtsResult<Record> {
    builder.makeOwned().map_err(|e| failure(format!("{}: {}", e.className(), e)))
}

fn int(record: &Record, key: &str) -> HtsResult<i32> {
    record.getAttributeAsInt(key, 0).map_err(failure)
}

fn altLength(record: &Record) -> i32 {
    record.getAttributeAsString(V::SEQ_ALT_HAPLOTYPE, "").unwrap_or_default()
        .encode_utf16().count() as i32
}

/// Evaluate the segment-based branch for one record. For multi-segment
/// calls the caller must merge the independent alignment-pair results.
pub fn extractBySegments(
    record: &Record,
    mut reference: impl FnMut(&Span) -> HtsResult<Vec<u8>>,
) -> HtsResult<Vec<Record>> {
    let segments = strings(record, V::CPX_SV_REF_SEGMENTS)
        .iter().map(|s| span(s)).collect::<HtsResult<Vec<_>>>()?;
    let mut calls = Vec::new();
    let sourceNames = if segments.is_empty() {
        let (chr, pos) = (record.getContig(), record.getStart());
        let anchor = base(&mut reference, chr, pos, pos)?;
        calls.push(makeInsertion(chr, pos, pos, altLength(record).wrapping_sub(2), anchor)?);
        // The zero-segment case preserves the original value type.
        record.getAttribute(V::CONTIG_NAMES).cloned().unwrap_or(Attr::Null)
    } else {
        let order = strings(record, V::CPX_EVENT_ALT_ARRANGEMENTS);
        if let [single] = segments.as_slice() {
            oneSegment(single, &order, altLength(record), &mut reference, &mut calls)?;
        } else {
            multipleSegments(record, &segments, &order, &mut reference, &mut calls)?;
        }
        list(strings(record, V::CONTIG_NAMES))
    };
    let qualities = list(strings(record, V::MAPPING_QUALITIES));
    let longest = int(record, V::MAX_ALIGN_LENGTH)?;
    calls.into_iter().map(|mut b| {
        b.attribute(V::CPX_EVENT_KEY, record.getID())
            .attribute(V::CONTIG_NAMES, sourceNames.clone())
            .attribute(V::MAPPING_QUALITIES, qualities.clone())
            .attribute(V::MAX_ALIGN_LENGTH, longest);
        finish(b)
    }).collect()
}

/// Reclassify a short repeated unit without changing coordinates, IDs
/// or the source evidence annotations.
pub fn postProcessConvertShortDupToIns(record: Record) -> HtsResult<Record> {
    if record.getAttributeAsString(V::SVTYPE, "").as_deref() != Some(V::SYMB_ALT_STRING_DUP) {
        return Ok(record);
    }
    let unit = record.getAttributeAsString(V::DUP_REPEAT_UNIT_REF_SPAN, "").unwrap_or_default();
    if span(&unit)?.size() >= MIN_SIZE { return Ok(record); }
    let reference = record.getReference().clone();
    let alternate = Allele::createAlternate(b"<INS>").map_err(failure)?;
    let mut b = Builder::fromOwnedVariant(record);
    b.alleles(vec![reference, alternate]).rmAttribute(V::SVTYPE)
        .attribute(V::SVTYPE, V::SYMB_ALT_STRING_INS);
    finish(b)
}

pub fn postProcessConvertReplacementToFatInsOrInsAndDel(
    record: Record, mut reference: impl FnMut(&Span) -> HtsResult<Vec<u8>>,
) -> HtsResult<Vec<Record>> {
    if record.getAttributeAsString(V::SVTYPE, "").as_deref() != Some(V::SYMB_ALT_STRING_DEL) {
        return Ok(vec![record]);
    }
    let removed = int(&record, V::SVLEN)?.wrapping_neg();
    let inserted = int(&record, V::INSERTED_SEQUENCE_LENGTH)?;
    if inserted < MIN_SIZE {
        return Ok(if removed >= MIN_SIZE { vec![record] } else { Vec::new() });
    }
    let (chr, start, end) = (record.getContig(), record.getStart(), record.getEnd());
    let copy = |b: &mut Builder| {
        for (k, v) in record.getAttributes().iter() {
            if !matches!(k.as_str(), V::INSERTED_SEQUENCE_MAPPINGS | V::SVLEN | V::SVTYPE) {
                b.attribute(k.as_str(), v.clone());
            }
        }
    };
    let anchor = if removed >= MIN_SIZE {
        record.getReference().clone()
    } else {
        base(&mut reference, chr, start, end)?
    };
    let stop = if removed >= MIN_SIZE { start } else { end };
    let mut ins = makeInsertion(chr, start, stop, inserted, anchor)?;
    copy(&mut ins);
    ins.rmAttribute(V::HOMOLOGY).rmAttribute(V::HOMOLOGY_LENGTH);
    if removed < MIN_SIZE {
        ins.id(record.getID().replace("DEL", "INS").as_str());
        return Ok(vec![finish(ins)?]);
    }
    let mut del = makeDeletion(&interval(chr, start, end)?, record.getReference().clone())?;
    copy(&mut del);
    del.rmAttribute(V::INSERTED_SEQUENCE).rmAttribute(V::INSERTED_SEQUENCE_LENGTH)
        .rmAttribute(V::SEQ_ALT_HAPLOTYPE)
        .attribute(V::LINK, makeID(V::SYMB_ALT_STRING_INS, chr, start, start));
    ins.rmAttribute(VCFConstants::END_KEY).attribute(VCFConstants::END_KEY, start)
        .attribute(V::LINK, makeID(V::SYMB_ALT_STRING_DEL, chr, start, end));
    Ok(vec![finish(del)?, finish(ins)?])
}

pub struct RelevantAttributes {
    pub id: String,
    pub referenceSegments: Vec<Span>,
    pub altArrangements: Vec<String>,
}

impl RelevantAttributes {
    pub fn new(record: &Record) -> HtsResult<Self> {
        Ok(Self {
            id: record.getID().to_owned(),
            referenceSegments: strings(record, V::CPX_SV_REF_SEGMENTS)
                .iter().map(|s| span(s)).collect::<HtsResult<Vec<_>>>()?,
            altArrangements: strings(record, V::CPX_EVENT_ALT_ARRANGEMENTS),
        })
    }
}

pub fn deletionConsistencyCheck(simple: &Record, missing: &[Span]) -> HtsResult<bool> {
    if missing.is_empty() { return Ok(false); }
    let deleted = interval(simple.getContig(), simple.getStart().wrapping_add(1), simple.getEnd())?;
    for item in missing {
        if !item.overlaps(Some(&deleted)) || (item.size() - deleted.size()).abs() > 2 {
            return Ok(false);
        }
        let overlap = item.getEnd().min(deleted.getEnd()) - item.getStart().max(deleted.getStart()) + 1;
        if (item.size().min(deleted.size()) - overlap).abs() <= 2 {
            return Ok(true);
        }
    }
    Ok(false)
}

pub fn isConsistentWithCPX(simple: &Record, source: &RelevantAttributes) -> HtsResult<bool> {
    match simple.getAttributeAsString(V::SVTYPE, "").as_deref() {
        Some(V::SYMB_ALT_STRING_INV) => Ok(false),
        Some(V::SYMB_ALT_STRING_DEL) => {
            let m = getMissingAndPresentAndInvertedSegments(&source.referenceSegments, &source.altArrangements)?;
            deletionConsistencyCheck(simple, &m.missing)
        }
        _ => Ok(true),
    }
}

pub fn filterForConsistency(
    calls: &[Record], sources: &HashMap<String, RelevantAttributes>,
    mut reference: impl FnMut(&Span) -> HtsResult<Vec<u8>>,
) -> HtsResult<Vec<Record>> {
    let mut result = Vec::new();
    for record in calls {
        let mut ids = Vec::new();
        for name in strings(record, V::CONTIG_NAMES) {
            let Some(source) = sources.get(&name) else {
                if record.getAttributeAsString(V::SVTYPE, "").as_deref() == Some(V::SYMB_ALT_STRING_INV) {
                    continue;
                }
                return Err(failure("java.lang.NullPointerException: missing CPX source attributes"));
            };
            if isConsistentWithCPX(record, source)? { ids.push(source.id.as_str()); }
        }
        if ids.is_empty() { continue; }
        let mut b = Builder::fromVariant(record);
        b.id(format!("{}_CPX_DERIVED", record.getID()).as_str())
            .attribute(V::CPX_EVENT_KEY, ids.join(","));
        let converted = postProcessConvertShortDupToIns(finish(b)?)?;
        result.extend(postProcessConvertReplacementToFatInsOrInsAndDel(converted, &mut reference)?);
    }
    Ok(result)
}

#[derive(Clone)]
struct AnnotatedInterval<'a> {
    source: &'a Record,
    region: Span,
    kind: String,
    length: i32,
}

impl<'a> AnnotatedInterval<'a> {
    fn new(source: &'a Record) -> HtsResult<Self> {
        Ok(Self {
            source,
            region: interval(source.getContig(), source.getStart(), source.getEnd())?,
            kind: source.getAttributeAsString(V::SVTYPE, "").unwrap_or_default(),
            length: int(source, V::SVLEN)?,
        })
    }
}

impl JavaEq for AnnotatedInterval<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self.region == other.region && self.source.getID() == other.source.getID()
            && self.kind == other.kind && self.length == other.length
            && self.source.getAlleles() == other.source.getAlleles()
    }
}

impl JavaHash for AnnotatedInterval<'_> {
    fn java_hash(&self) -> i32 {
        let alleles = self.source.getAlleles().iter().map(|a| a.hashCode()).fold(1, combine);
        [stringHash(self.source.getID()), stringHash(&self.kind), self.length, alleles]
            .into_iter().fold(self.region.hashCode(), combine)
    }
}

fn indexCalls(records: &[Record]) -> HtsResult<OrderedMap<AnnotatedInterval<'_>, &Record>> {
    // Duplicate records within either source keep only the first observation.
    // The second collection is intentional. It preserves the reference bucket order.
    let mut unique = OrderedSet::new();
    for record in records {
        unique.add(AnnotatedInterval::new(record)?).map_err(unsupported)?;
    }
    let mut map = OrderedMap::new();
    for key in unique.iter().map_err(unsupported)? {
        map.put(key.clone(), key.source).map_err(unsupported)?;
    }
    Ok(map)
}

pub fn removeDuplicates<'a>(less: &'a [Record], more: &'a [Record]) -> HtsResult<Vec<Record>> {
    let mut remaining = indexCalls(less)?;
    let annotated = indexCalls(more)?;
    let mut calls = Vec::new();
    for (key, &record) in annotated.entrySet().map_err(unsupported)? {
        if let Some(other) = remaining.remove(key).map_err(unsupported)? {
            let mut b = Builder::fromVariant(record);
            for field in [V::CPX_EVENT_KEY, V::CONTIG_NAMES] {
                let mut values = strings(record, field);
                values.extend(strings(other, field));
                values.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
                values.dedup();
                b.rmAttribute(field).attribute(field, values.join(","));
            }
            calls.push(finish(b)?);
        } else {
            calls.push(record.clone());
        }
    }
    calls.extend(remaining.values().map_err(unsupported)?.map(|v| (**v).clone()));
    Ok(calls)
}

pub struct ExtractedSimpleVariants {
    pub reInterpretZeroOrOneSegmentCalls: Vec<Record>,
    pub reInterpretMultiSegmentsCalls: Vec<Record>,
}

impl ExtractedSimpleVariants {
    pub fn getReInterpretZeroOrOneSegmentCalls(&self) -> &[Record] {
        &self.reInterpretZeroOrOneSegmentCalls
    }

    pub fn getReInterpretMultiSegmentsCalls(&self) -> &[Record] {
        &self.reInterpretMultiSegmentsCalls
    }

    pub fn getMergedReinterpretedCalls(&self) -> Vec<Record> {
        self.reInterpretZeroOrOneSegmentCalls.iter().chain(&self.reInterpretMultiSegmentsCalls)
            .cloned().collect()
    }
}

/// The input alignment-pair records are required even when the first pass
/// already yielded calls. This consumer does not infer them from raw reads.
pub fn extractWithAlignmentPairCalls(
    complex: &[Record], pairCalls: &[Record],
    reference: impl FnMut(&Span) -> HtsResult<Vec<u8>>,
) -> HtsResult<ExtractedSimpleVariants> {
    extractUsingPairs(complex, reference, |sources, get| filterForConsistency(pairCalls, sources, get))
}

/// Select the source records before parsing. An unrelated malformed contig
/// must not prevent reinterpretation of a different event.
#[cfg(feature = "gkl-bgzf")]
pub fn extract<F>(
    complex: &[Record],
    metadata: &crate::sv_discovery_input_metadata::SvDiscoveryInputMetaData<'_, '_, F>,
    raw: &[ruhtsjdk::htsjdk::samtools::SAMRecord],
    truth: Option<crate::sv_discovery_utils::TruthEvaluation<'_>>,
) -> HtsResult<ExtractedSimpleVariants> {
    use crate::reference_spark_source::ReferenceSparkSource;
    let reference = metadata.getReferenceData().getReferenceBroadcast();
    extractUsingPairs(complex, |span| Ok(reference.getBases(span)?.as_ref().to_vec()), |sources, get| {
        let pairs = reInterpretMultiSegmentComplexVarThroughAlignmentPairIteration(
            sources, metadata, raw, truth,
        )?;
        filterForConsistency(&pairs, sources, get)
    })
}

#[cfg(feature = "gkl-bgzf")]
fn reInterpretMultiSegmentComplexVarThroughAlignmentPairIteration<F>(
    sources: &HashMap<String, RelevantAttributes>,
    metadata: &crate::sv_discovery_input_metadata::SvDiscoveryInputMetaData<'_, '_, F>,
    raw: &[ruhtsjdk::htsjdk::samtools::SAMRecord],
    truth: Option<crate::sv_discovery_utils::TruthEvaluation<'_>>,
) -> HtsResult<Vec<Record>> {
    let names = sources.keys().map(String::as_str).collect::<HashSet<_>>();
    let groups = crate::sv_discover_from_local_assembly::preprocess(metadata, raw, Some(&names))?;
    let relevant = groups.complex.iter().map(|tig| tig.getSourceContig());
    crate::sv_contig_chimeric_alignment_interpreter::discoverVariantsFromChimeras(metadata, relevant, truth)
}

/// Accept the already optimized contigs. The alignment-pair pass must see
/// only COMPLEX signatures that are named by a multi-segment CPX record.
#[cfg(feature = "gkl-bgzf")]
pub fn extractFromClassifiedContigs<F>(
    complex: &[Record],
    metadata: &crate::sv_discovery_input_metadata::SvDiscoveryInputMetaData<'_, '_, F>,
    contigs: &[crate::sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments],
    truth: Option<crate::sv_discovery_utils::TruthEvaluation<'_>>,
) -> HtsResult<ExtractedSimpleVariants> {
    use crate::{
        reference_spark_source::ReferenceSparkSource,
        sv_contig_chimeric_alignment_interpreter::discoverVariantsFromChimeras,
        sv_fine_tuned_alignments::AlignmentSignatureBasicType::COMPLEX,
    };
    let reference = metadata.getReferenceData().getReferenceBroadcast();
    extractUsingPairs(complex, |span| Ok(reference.getBases(span)?.as_ref().to_vec()), |sources, get| {
        let relevant = contigs.iter().filter(|tig| {
            sources.contains_key(tig.getContigName()) && tig.getAlignmentSignatureBasicType() == COMPLEX
        }).map(|tig| tig.getSourceContig());
        let pairs = discoverVariantsFromChimeras(metadata, relevant, truth)?;
        filterForConsistency(&pairs, sources, get)
    })
}

fn extractUsingPairs<R>(
    complex: &[Record], mut reference: R,
    resolve: impl FnOnce(&HashMap<String, RelevantAttributes>, &mut R) -> HtsResult<Vec<Record>>,
) -> HtsResult<ExtractedSimpleVariants>
where R: FnMut(&Span) -> HtsResult<Vec<u8>>,
{
    let (small, multi): (Vec<_>, Vec<_>) = complex.iter()
        .partition(|r| strings(r, V::CPX_SV_REF_SEGMENTS).len() < 2);
    let mut single = Vec::new();
    for record in small {
        single.extend(extractBySegments(record, &mut reference)?);
    }
    let mut direct = Vec::new();
    let mut sources = HashMap::new();
    for record in multi {
        direct.extend(extractBySegments(record, &mut reference)?);
        for name in strings(record, V::CONTIG_NAMES) {
            sources.insert(name, RelevantAttributes::new(record)?);
        }
    }
    let pairs = resolve(&sources, &mut reference)?;
    Ok(ExtractedSimpleVariants {
        reInterpretZeroOrOneSegmentCalls: single,
        reInterpretMultiSegmentsCalls: removeDuplicates(&direct, &pairs)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn words(text: &str) -> Vec<String> {
        text.split_whitespace().map(str::to_owned).collect()
    }

    fn complex(segments: &str, order: &str, alt: usize) -> Record {
        let mut b = builder("CPX", "chr1", 101, 200, 0, Allele::create(b"A", true).unwrap()).unwrap();
        b.id("CPX_chr1:101-200")
            .attribute(V::CPX_SV_REF_SEGMENTS, list(words(segments)))
            .attribute(V::CPX_EVENT_ALT_ARRANGEMENTS, list(words(order)))
            .attribute(V::SEQ_ALT_HAPLOTYPE, "C".repeat(alt))
            .attribute(V::CONTIG_NAMES, "tigA,tigB")
            .attribute(V::MAPPING_QUALITIES, "40,50")
            .attribute(V::MAX_ALIGN_LENGTH, "91");
        finish(b).unwrap()
    }

    fn bases(span: &Span) -> HtsResult<Vec<u8>> {
        Ok(vec![if span.getStart() == 100 { b'C' } else { b'A' }; span.size() as usize])
    }

    #[test]
    fn shared_base_adjustment_controls_insertion_threshold() {
        for (add, count) in [(true, 50), (false, 49)] {
            let allele = Allele::create(b"A", true).unwrap();
            let call = getInsFromOneEnd("chr1", 23, 23, allele,
                &words("UINS-40 -chrX:101-109"), &[], add).unwrap();
            assert_eq!(call.is_some(), count >= MIN_SIZE);
            if let Some(b) = call {
                assert_eq!(int(&finish(b).unwrap(), V::SVLEN).unwrap(), count);
            }
        }
    }

    #[test]
    fn insertion_lengths_and_invalid_segment_indices() {
        for (item, expected) in [("UINS-12", 12), ("3", 50), ("-4", 10),
            ("chr1:1000-1000", 1), ("chr1:1000-1001", 2), ("-chr1:1001-1050", 50)] {
            assert_eq!(getInsLen(item, &[30, 40, 50, 10]).unwrap(), expected);
        }
        for bad in ["0", "5", "-5", "1.2", "UINS", "UINS-x"] {
            assert!(getInsLen(bad, &[30, 40, 50, 10]).is_err());
        }
    }

    #[test]
    fn rightmost_complete_run_and_missing_compaction() {
        let a = words("UINS-58 1 2 2");
        assert_eq!(findAllSegments(&a, 2), Some(1));
        assert_eq!(findAllSegments(&a, 3), None);
        assert_eq!(findAllSegments(&words("UINS-58 1 2 3 1 chrX:10000-10200 1 2 3 UINS-15"), 3), Some(6));
        let regions = ["chr1:30-40", "chr1:10-20", "chr1:21-30", "chr1:43-80"]
            .map(|s| span(s).unwrap());
        assert_eq!(compactifyMissingSegments(&regions).unwrap(),
                   [span("chr1:10-40").unwrap(), span("chr1:43-80").unwrap()]);
        let m = getMissingAndPresentAndInvertedSegments(&regions, &words("-4 1 3 -4")).unwrap();
        assert_eq!(m.missing, [regions[1].clone()]);
        assert_eq!(m.inverted, [4, 4]);
        assert_eq!(m.present, BTreeSet::from([1, 3]));
    }

    #[test]
    fn shared_ends_and_reference_access_order() {
        let zero = extractBySegments(&complex("", "", 12), bases).unwrap();
        assert_eq!(zero.len(), 1);
        assert_eq!(int(&zero[0], V::SVLEN).unwrap(), 10);
        assert_eq!(zero[0].getAttribute(V::CONTIG_NAMES), Some(&Attr::String("tigA,tigB".into())));
        let mut positions = Vec::new();
        let result = extractBySegments(&complex("chr1:101-200", "1 UINS-50", 150), |s| {
            positions.push(s.getStart());
            bases(s)
        }).unwrap();
        assert_eq!(positions, [100, 200]);
        assert_eq!(result[0].getID(), "INS_chr1_200_200_CPX_DERIVED");
        assert_eq!(result[0].getReference().getDisplayString(), "C");
        assert_eq!(result[0].getAttribute(V::CONTIG_NAMES), Some(&list(words("tigA tigB"))));
        assert!(extractBySegments(&complex("chr1:101-200", "1 UINS-49", 149),
            |_| panic!("unexpected reference request")).unwrap().is_empty());
    }

    #[test]
    fn inversion_precedes_gain_and_terminal_threshold_is_inclusive() {
        let records = extractBySegments(&complex("chr1:101-200", "UINS-48 -1 UINS-49", 197), bases).unwrap();
        assert_eq!(records.iter().map(Record::getID).collect::<Vec<_>>(),
                   ["INV_chr1_100_200_CPX_DERIVED", "INS_chr1_200_200_CPX_DERIVED"]);
        assert_eq!(int(&records[1], V::SVLEN).unwrap(), 50);
        assert_eq!(int(&records[0], V::MAX_ALIGN_LENGTH).unwrap(), 91);
    }

    #[test]
    fn multi_segments_use_the_complete_run_before_inversion_and_deletion() {
        let segments = "chr1:101-150 chr1:150-200";
        let records = extractBySegments(&complex(segments, "UINS-49 1 2 -1", 200), bases).unwrap();
        assert_eq!(records.iter().map(Record::getID).collect::<Vec<_>>(),
                   ["INS_chr1_100_100_CPX_DERIVED", "INS_chr1_200_200_CPX_DERIVED"]);
        let mixed = extractBySegments(&complex(segments, "-1 UINS-49", 99), bases).unwrap();
        assert_eq!(mixed.iter().map(Record::getID).collect::<Vec<_>>(),
                   ["INV_chr1_100_150_CPX_DERIVED", "DEL_chr1_150_199_CPX_DERIVED", "INS_chr1_200_200_CPX_DERIVED"]);
    }

    #[test]
    fn replacement_links_keep_the_correct_attributes() {
        let mut b = makeDeletion(&span("chr1:101-201").unwrap(), Allele::create(b"A", true).unwrap()).unwrap();
        b.attribute(V::INSERTED_SEQUENCE_LENGTH, 51).attribute(V::INSERTED_SEQUENCE, "A".repeat(51))
            .attribute(V::HOMOLOGY_LENGTH, 2).attribute(V::INSERTED_SEQUENCE_MAPPINGS, "unused");
        let result = postProcessConvertReplacementToFatInsOrInsAndDel(finish(b).unwrap(), bases).unwrap();
        assert_eq!(result.len(), 2);
        assert!(result[0].getAttribute(V::INSERTED_SEQUENCE_LENGTH).is_none());
        assert!(result[1].getAttribute(V::HOMOLOGY_LENGTH).is_none());
        for (i, r) in result.iter().enumerate() {
            assert_eq!(r.getAttributeAsString(V::LINK, "").as_deref(), Some(result[1-i].getID()));
            assert!(r.getAttribute(V::INSERTED_SEQUENCE_MAPPINGS).is_none());
        }
    }

    #[test]
    fn merge_combines_cross_source_names_and_preserves_richer_fields() {
        let insertion = |id: &str, names: &str, marker: i32| {
            let mut b = makeInsertion("chr1", 150, 150, 65, Allele::create(b"A", true).unwrap()).unwrap();
            b.attribute(V::CPX_EVENT_KEY, id).attribute(V::CONTIG_NAMES, names).attribute("KEEP", marker);
            finish(b).unwrap()
        };
        let merged = removeDuplicates(
            &[insertion("C", "b,a", 1), insertion("D", "discarded", 2)],
            &[insertion("A", "a,c", 9)],
        ).unwrap();
        assert_eq!(merged.len(), 1);
        assert_eq!(merged[0].getAttributeAsString(V::CPX_EVENT_KEY, "").as_deref(), Some("A,C"));
        assert_eq!(merged[0].getAttributeAsString(V::CONTIG_NAMES, "").as_deref(), Some("a,b,c"));
        assert_eq!(int(&merged[0], "KEEP").unwrap(), 9);
    }
}
