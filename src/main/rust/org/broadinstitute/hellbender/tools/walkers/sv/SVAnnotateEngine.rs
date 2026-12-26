//! GATK structural variant consequences on local transcript and BED tracks.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatksv_vcf_constants::{StructuralVariantAnnotationType as Type, *},
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    sv_annotation_utils::locatableToSVInterval,
    sv_call_record_utils::{argument, getComplexSubtype, parseType},
    sv_interval::SVInterval as Span,
    sv_interval_tree::LabeledSVIntervalTree as Tree,
    sv_segment::SVSegment,
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::variantcontext::{
        VariantAttribute as Value, VariantContext as VC, VariantContextBuilder as Builder,
    },
};
use std::collections::{HashMap, HashSet};

const MSV_EXON_OVERLAP_CLASSIFICATIONS: &[&str] = &[
    LOF,
    INT_EXON_DUP,
    DUP_PARTIAL,
    PARTIAL_EXON_DUP,
    COPY_GAIN,
    TSS_DUP,
];
const PROTEIN_CODING_CONSEQUENCES: &[&str] = &[
    LOF,
    INT_EXON_DUP,
    DUP_PARTIAL,
    PARTIAL_EXON_DUP,
    COPY_GAIN,
    TSS_DUP,
    INV_SPAN,
    MSV_EXON_OVERLAP,
    UTR,
    INTRONIC,
    BREAKEND_EXON,
];
const COMPLEX_SUBTYPES_WITH_DISPERSED_DUP: &[&str] = &[
    "dDUP",
    "dupINV",
    "INVdup",
    "dupINVdup",
    "dupINVdel",
    "delINVdup",
    "dDUP_iDEL",
];

pub(crate) struct Transcript {
    pub(crate) gene: String,
    pub(crate) tss: i32,
    pub(crate) parts: Vec<(bool, Span)>,
}
pub(crate) struct GTFIntervalTreesContainer {
    pub(crate) transcripts: Tree<Transcript>,
    pub(crate) promoters: Tree<String>,
    pub(crate) sites: Tree<String>,
}
pub(crate) struct SVAnnotateEngine {
    pub(crate) gtf: Option<GTFIntervalTreesContainer>,
    pub(crate) bed: Option<Tree<Option<String>>>,
    pub(crate) dictionary: SAMSequenceDictionary,
    pub(crate) maxBreakendLen: i32,
}

type Consequences<'a> = HashMap<&'static str, HashSet<Option<&'a str>>>;
fn variantOverlapsTranscriptionStartSite(q: Span, tr: &Transcript) -> bool {
    q.start <= tr.tss && tr.tss < q.end
}
fn variantSpansFeature(q: Span, f: Span) -> bool {
    q.contig == f.contig && q.start <= f.start && q.end >= f.end
}
fn countBreakendsInsideFeature(q: Span, f: Span) -> i32 {
    if !q.overlaps(f) || variantSpansFeature(q, f) {
        0
    } else if variantSpansFeature(f, q) {
        2
    } else {
        1
    }
}
fn updateVariantConsequenceDict<'a>(
    out: &mut Consequences<'a>,
    key: &'static str,
    value: Option<&'a str>,
) {
    out.entry(key).or_default().insert(value);
}
fn getSimpleConsequence(q: Span, tr: &Transcript) -> &'static str {
    let mut value = INTRONIC;
    for &(coding, part) in &tr.parts {
        if q.overlaps(part) {
            if coding {
                return LOF;
            }
            value = UTR;
        }
    }
    value
}
fn annotateInsertion(q: Span, tr: &Transcript) -> &'static str {
    getSimpleConsequence(q, tr)
}
fn annotateDeletion(q: Span, tr: &Transcript) -> &'static str {
    if variantOverlapsTranscriptionStartSite(q, tr) {
        LOF
    } else {
        getSimpleConsequence(q, tr)
    }
}
fn annotateDuplication(q: Span, loc: Span, tr: &Transcript, dispersed: bool) -> &'static str {
    if variantSpansFeature(q, loc) {
        return COPY_GAIN;
    }
    if dispersed {
        return PARTIAL_DISPERSED_DUP;
    }
    if variantOverlapsTranscriptionStartSite(q, tr) {
        return TSS_DUP;
    }
    if !variantSpansFeature(loc, q) {
        return DUP_PARTIAL;
    }
    let (mut cds, mut utr, mut full_cds, mut full_utr) = (0, 0, 0, 0);
    for &(coding, part) in &tr.parts {
        if !q.overlaps(part) {
            continue;
        }
        match (coding, variantSpansFeature(q, part)) {
            (true, true) => full_cds += 1,
            (false, true) => full_utr += 1,
            (true, false) => cds += countBreakendsInsideFeature(q, part),
            (false, false) => utr += countBreakendsInsideFeature(q, part),
        }
    }
    if cds == 2 || (cds == 1 && utr == 1) {
        LOF
    } else if cds == 1 {
        PARTIAL_EXON_DUP
    } else if full_cds > 0 {
        INT_EXON_DUP
    } else if utr > 0 || full_utr > 0 {
        UTR
    } else {
        INTRONIC
    }
}
fn annotateCopyNumberVariant(q: Span, loc: Span, tr: &Transcript) -> &'static str {
    let value = annotateDuplication(q, loc, tr, false);
    if MSV_EXON_OVERLAP_CLASSIFICATIONS.contains(&value) {
        MSV_EXON_OVERLAP
    } else {
        value
    }
}
fn annotateInversion(q: Span, loc: Span, tr: &Transcript) -> &'static str {
    if variantSpansFeature(q, loc) {
        INV_SPAN
    } else {
        annotateDeletion(q, tr)
    }
}
fn annotateTranslocation() -> &'static str {
    LOF
}
fn annotateBreakend(q: Span, tr: &Transcript) -> &'static str {
    match getSimpleConsequence(q, tr) {
        LOF => BREAKEND_EXON,
        other => other,
    }
}
fn annotateTranscript<'a>(
    q: Span,
    kind: Type,
    dispersed: bool,
    loc: Span,
    tr: &'a Transcript,
    out: &mut Consequences<'a>,
) {
    let value = match kind {
        Type::DEL => annotateDeletion(q, tr),
        Type::INS => annotateInsertion(q, tr),
        Type::DUP => annotateDuplication(q, loc, tr, dispersed),
        Type::CNV => annotateCopyNumberVariant(q, loc, tr),
        Type::INV => annotateInversion(q, loc, tr),
        Type::CTX => annotateTranslocation(),
        Type::BND => annotateBreakend(q, tr),
        Type::CPX => return,
    };
    updateVariantConsequenceDict(out, value, Some(&tr.gene));
}
fn annotatePromoterOverlaps<'a>(
    q: Span,
    gtf: &'a GTFIntervalTreesContainer,
    out: &mut Consequences<'a>,
) {
    for (_, gene) in gtf.promoters.overlappers(q) {
        let name = Some(gene.as_str());
        if !out.values().any(|genes| genes.contains(&name)) {
            updateVariantConsequenceDict(out, PROMOTER, name);
        }
    }
}
fn annotateNonCodingOverlaps<'a>(
    q: Span,
    bed: &'a Tree<Option<String>>,
    out: &mut Consequences<'a>,
) {
    for (span, name) in bed.overlappers(q) {
        let key = if variantSpansFeature(q, *span) {
            NONCODING_SPAN
        } else {
            NONCODING_BREAKPOINT
        };
        updateVariantConsequenceDict(out, key, name.as_deref());
    }
}
fn annotateNearestTranscriptionStartSite<'a>(
    q: Span,
    gtf: &'a GTFIntervalTreesContainer,
    out: &mut Consequences<'a>,
) {
    let before = gtf.sites.max(q).filter(|(i, _)| i.contig == q.contig);
    let after = gtf.sites.min(q).filter(|(i, _)| i.contig == q.contig);
    let left = before.map_or(i32::MAX, |(i, _)| i.gapLen(q));
    let right = after.map_or(i32::MAX, |(i, _)| q.gapLen(*i));
    if let Some((_, gene)) = if left < right { before } else { after } {
        updateVariantConsequenceDict(out, NEAREST_TSS, Some(gene));
    }
}
fn getSVType(vc: &VC) -> HtsResult<Type> {
    let alts = vc.getAlternateAlleles();
    if alts.len() > 1 {
        let list = alts
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        return Err(argument(format!(
            "Expected single ALT allele, found multiple: [{list}]"
        )));
    }
    let alt = vc.getAlternateAllele(0).map_err(internal)?;
    if alt.isBreakpoint() {
        return Ok(if vc.hasAttribute("CPX_INTERVALS") {
            Type::CPX
        } else {
            Type::BND
        });
    }
    if alt.isSymbolic() {
        let text = alt.getDisplayString().replace(['<', '>'], "");
        return parseType(text.split(':').next().unwrap_or_default());
    }
    Err(argument(format!("Unexpected ALT allele: {alt}. Expected breakpoint or symbolic ALT allele representing a structural variant record.")))
}
fn annotateGeneOverlaps<'a>(
    q: Span,
    kind: Type,
    dispersed: bool,
    gtf: &'a GTFIntervalTreesContainer,
    out: &mut Consequences<'a>,
) {
    for (span, tr) in gtf.transcripts.overlappers(q) {
        annotateTranscript(q, kind, dispersed, *span, tr, out);
    }
}
fn parseComplexIntervals(parts: Vec<Option<String>>) -> HtsResult<Vec<SVSegment>> {
    let mut segments = Vec::with_capacity(parts.len() + 1);
    for part in parts {
        let part = part.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Cannot invoke \"String.split(String)\" because \"cpxInterval\" is null",
            )
        })?;
        let mut fields = part.trim_end_matches('_').split('_');
        let kind = parseType(fields.next().unwrap_or_default())?;
        let pos = fields.next().ok_or_else(|| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 1 out of bounds for length 1",
            )
        })?;
        segments.push(SVSegment::new(
            kind,
            SimpleInterval::parse(Some(pos)).map_err(internal)?,
        ));
    }
    segments.sort_by(SVSegment::compareTo);
    Ok(segments)
}
fn getComplexAnnotationIntervals(
    parts: Vec<SVSegment>,
    subtype: &str,
) -> HtsResult<Vec<SVSegment>> {
    let mut result = Vec::with_capacity(parts.len());
    let mut inversion = None;
    for segment in parts {
        match segment.getIntervalSVType() {
            Type::INV if matches!(subtype, "dDUP" | "dDUP_iDEL" | "INS_iDEL") => continue,
            Type::INV
                if matches!(
                    subtype,
                    "dupINV" | "INVdup" | "dupINVdup" | "delINVdup" | "dupINVdel"
                ) =>
            {
                inversion = Some(segment.getInterval().clone());
            }
            Type::INS if subtype == "INS_iDEL" => continue,
            _ => result.push(segment),
        }
    }
    if let Some(mut interval) = inversion {
        for dup in result.iter().filter(|s| s.getIntervalSVType() == Type::DUP) {
            interval = interval
                .subtract(Some(dup.getInterval()))
                .map_err(internal)?;
        }
        result.push(SVSegment::new(Type::INV, interval));
    }
    Ok(result)
}
fn getAnnotationTypeForBreakend(
    vc: &VC,
    subtype: Option<&str>,
    max_len: i32,
    len: i32,
    chr2: Option<&str>,
) -> Type {
    if matches!(subtype, Some("CTX_PP/QQ" | "CTX_PQ/QP")) {
        return Type::CTX;
    }
    if max_len > 0 && chr2 == Some(vc.getContig()) && len <= max_len {
        return match vc.getAttributeAsString("STRANDS", None).as_deref() {
            Some("+-") => Type::DEL,
            Some("-+") => Type::DUP,
            _ => Type::BND,
        };
    }
    Type::BND
}
fn getSVSegments(
    vc: &VC,
    kind: Type,
    max_len: i32,
    subtype: Option<&str>,
) -> HtsResult<Vec<SVSegment>> {
    let chrom = vc.getContig();
    let pos = vc.getStart();
    let chr2 = vc.getAttributeAsString("CHR2", None);
    let end2 = vc.getAttributeAsInt("END2", pos).map_err(internal)?;
    let parts = vc.getAttributeAsStringList("CPX_INTERVALS", None);
    let segment = |ty, c: &str, a, b| {
        SimpleInterval::new(Some(c), a, b)
            .map(|i| SVSegment::new(ty, i))
            .map_err(internal)
    };
    let mut out = Vec::new();
    match kind {
        Type::CPX => {
            if parts.is_empty() {
                return Err(user(
                    "Complex (CPX) variant must contain CPX_INTERVALS INFO field",
                ));
            }
            let sub = subtype
                .ok_or_else(|| user("Complex (CPX) variant must contain CPX_TYPE INFO field"))?;
            out = getComplexAnnotationIntervals(parseComplexIntervals(parts)?, sub)?;
            if sub == "dDUP" {
                out.push(segment(Type::INS, chrom, pos, pos.wrapping_add(1))?);
            }
        }
        Type::CTX => {
            if subtype == Some("CTX_INV") && !parts.is_empty() {
                out = getComplexAnnotationIntervals(parseComplexIntervals(parts)?, "CTX_INV")?;
            }
            out.push(segment(kind, chrom, pos, pos)?);
            out.push(segment(kind, chrom, vc.getEnd(), vc.getEnd())?);
            let c=chr2.as_deref().ok_or_else(||user("Translocation (CTX) variant represented as a single record must contain CHR2 INFO field"))?;
            out.push(segment(kind, c, end2, end2)?);
            out.push(segment(
                kind,
                c,
                end2.wrapping_add(1),
                end2.wrapping_add(1),
            )?);
        }
        Type::BND => {
            let len = vc.getAttributeAsInt("SVLEN", 0).map_err(internal)?;
            let ty = getAnnotationTypeForBreakend(vc, subtype, max_len, len, chr2.as_deref());
            if matches!(ty, Type::DEL | Type::DUP) {
                out.push(segment(ty, chrom, pos, pos.wrapping_add(len))?);
            } else {
                out.push(segment(ty, chrom, pos, pos)?);
                if let Some(c) = chr2.as_deref() {
                    let p = if c == chrom && len > 0 {
                        pos.wrapping_add(len)
                    } else {
                        end2
                    };
                    if c != chrom || p != pos {
                        out.push(segment(ty, c, p, p)?);
                    }
                }
            }
        }
        Type::INS => out.push(segment(kind, chrom, pos, pos.wrapping_add(1))?),
        _ => out.push(segment(kind, chrom, pos, vc.getEnd())?),
    }
    Ok(out)
}
fn getSegmentsForNonCodingAnnotations(segments: &mut Vec<SVSegment>, dispersed: bool) {
    if dispersed {
        segments.retain(|s| s.getIntervalSVType() != Type::DUP);
    }
}
fn getSegmentForNearestTSS(segments: &mut Vec<SVSegment>, subtype: Option<&str>) -> HtsResult<()> {
    if matches!(
        subtype,
        Some(
            "INS_iDEL"
                | "dDUP_iDEL"
                | "delINV"
                | "INVdel"
                | "dupINVdel"
                | "delINVdup"
                | "delINVdel"
        )
    ) {
        let mut span = segments
            .first()
            .ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?
            .getInterval()
            .clone();
        for part in &segments[1..] {
            span = span
                .mergeWithContiguous(Some(part.getInterval()))
                .map_err(internal)?;
        }
        segments.clear();
        segments.push(SVSegment::new(Type::DEL, span));
    }
    Ok(())
}
fn isIntergenic(values: &Consequences) -> bool {
    !values
        .keys()
        .any(|key| PROTEIN_CODING_CONSEQUENCES.contains(key))
}
fn includesDispersedDuplication(subtype: Option<&str>) -> bool {
    subtype.is_some_and(|s| COMPLEX_SUBTYPES_WITH_DISPERSED_DUP.contains(&s))
}
fn sortVariantConsequenceDict(values: Consequences) -> HtsResult<Vec<(&'static str, Value)>> {
    let mut result = Vec::with_capacity(values.len() + 1);
    for (key, set) in values {
        let mut genes: Vec<_> = set.into_iter().collect();
        if genes.len() > 1 && genes.iter().any(Option::is_none) {
            return Err(exception(
                "java.lang.NullPointerException",
                "Missing BED name",
            ));
        }
        genes.sort_unstable_by(|a, b| {
            a.unwrap_or_default()
                .encode_utf16()
                .cmp(b.unwrap_or_default().encode_utf16())
        });
        let list = genes
            .into_iter()
            .map(|g| g.map(Value::from).unwrap_or(Value::Null))
            .collect();
        result.push((key, Value::List(list)));
    }
    Ok(result)
}
impl SVAnnotateEngine {
    fn annotateStructuralVariant(&self, vc: &VC) -> HtsResult<Vec<(&'static str, Value)>> {
        let kind = getSVType(vc)?;
        let complex = getComplexSubtype(vc)?;
        let subtype = complex.as_deref();
        let dispersed = includesDispersedDuplication(subtype);
        let mut segments = getSVSegments(vc, kind, self.maxBreakendLen, subtype)?;
        let query =
            |segment: &SVSegment| locatableToSVInterval(segment.getInterval(), &self.dictionary);
        let mut values = Consequences::new();
        if let Some(gtf) = &self.gtf {
            for segment in &segments {
                annotateGeneOverlaps(
                    query(segment)?,
                    segment.getIntervalSVType(),
                    dispersed,
                    gtf,
                    &mut values,
                );
            }
        }
        let intergenic = isIntergenic(&values);
        getSegmentsForNonCodingAnnotations(&mut segments, dispersed);
        if let Some(gtf) = &self.gtf {
            for segment in &segments {
                annotatePromoterOverlaps(query(segment)?, gtf, &mut values);
            }
        }
        if let Some(bed) = &self.bed {
            for segment in &segments {
                annotateNonCodingOverlaps(query(segment)?, bed, &mut values);
            }
        }
        getSegmentForNearestTSS(&mut segments, subtype)?;
        if let Some(gtf) = &self.gtf {
            if intergenic && !values.contains_key(PROMOTER) {
                for segment in &segments {
                    annotateNearestTranscriptionStartSite(query(segment)?, gtf, &mut values);
                }
            }
        }
        let mut output = sortVariantConsequenceDict(values)?;
        if self.gtf.is_some() {
            output.push((INTERGENIC, Value::from(intergenic)));
        }
        Ok(output)
    }
    pub(crate) fn createAnnotatedStructuralVariantContext(&self, vc: VC) -> HtsResult<VC> {
        let attributes = self.annotateStructuralVariant(&vc)?;
        let mut b = Builder::fromOwnedVariant(vc);
        for (key, val) in attributes {
            b.attribute(key, val);
        }
        b.makeOwned().map_err(internal)
    }
}
