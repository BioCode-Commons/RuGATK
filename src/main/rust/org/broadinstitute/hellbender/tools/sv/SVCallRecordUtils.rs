//! Parse the same fields as SVCallRecordUtils.create prior to stratification.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{
        StructuralVariantAnnotationType as Type, ALGORITHMS_ATTRIBUTE, COMPLEX_VARIANT_SUBTYPES,
    },
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    sv_call_record::SVCallRecord,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary, variant::variantcontext::VariantContext as VC,
};
use std::{borrow::Cow, fmt::Display};

#[track_caller]
pub(crate) fn argument(message: impl Display) -> Failure {
    exception("java.lang.IllegalArgumentException", message)
}
#[track_caller]
pub(crate) fn state(message: impl Display) -> Failure {
    exception("java.lang.IllegalStateException", message)
}
pub(crate) fn parseType(name: &str) -> HtsResult<Type> {
    Type::valueOf(name).ok_or_else(|| argument(format!("No enum constant org.broadinstitute.hellbender.tools.spark.sv.utils.GATKSVVCFConstants.StructuralVariantAnnotationType.{name}")))
}
fn inferStructuralVariantType(vc: &VC) -> HtsResult<Type> {
    if let Some(t) = vc
        .getAttributeAsString("SVTYPE", None)
        .as_deref()
        .and_then(Type::valueOf)
    {
        return Ok(t);
    }
    let id = vc.getID();
    let alts = vc.getAlternateAlleles();
    if alts.is_empty() {
        return Err(state(format!("Missing alt allele for variant {id}")));
    }
    if alts.len() == 2
        && ["<DEL>", "<DUP>"]
            .iter()
            .all(|a| alts.iter().any(|b| b.getDisplayString() == *a))
    {
        return Ok(Type::CNV);
    }
    if alts.len() != 1 {
        return Err(state(format!(
            "Non-CNV multiallelic variants not supported (variant {id})"
        )));
    }
    if !alts[0].isSymbolic() {
        return Err(state("Expected symbolic alt allele"));
    }
    Type::valueOf(&alts[0].getDisplayString().replace(['<', '>'], ""))
        .ok_or_else(|| argument(format!("Could not find a valid SV type for variant {id}")))
}
fn parseComplexIntervals(
    vc: &VC,
    dictionary: &SAMSequenceDictionary,
    mut keep: Option<&mut Vec<(Type, SimpleInterval, String)>>,
) -> HtsResult<()> {
    for item in vc
        .getAttributeAsStringList("CPX_INTERVALS", None)
        .into_iter()
        .flatten()
    {
        let (t, interval) = item.split_once('_').ok_or_else(|| {
            argument(format!(
                "Expected complex interval with format \"SVTYPE_chr:pos-end\" but found \"{item}\""
            ))
        })?;
        let v = SimpleInterval::parse(Some(interval)).map_err(argument)?;
        if dictionary
            .getSequence(v.getContig())
            .is_none_or(|seq| seq.getSequenceLength() < v.getEnd())
        {
            return Err(argument(format!("Invalid CPX interval: {interval}")));
        }
        let kind = parseType(t)?;
        if let Some(intervals) = keep.as_mut() {
            let encoded = format!("{t}_{}:{}-{}", v.getContig(), v.getStart(), v.getEnd());
            intervals.push((kind, v, encoded));
        }
    }
    Ok(())
}

fn getLength(vc: &VC) -> HtsResult<Option<i32>> {
    if !vc.hasAttribute("SVLEN") {
        return Err(argument(format!(
            "Expected SVLEN field for variant {}",
            vc.getID()
        )));
    }
    let n = vc
        .getAttributeAsInt("SVLEN", SVCallRecord::UNDEFINED_LENGTH)
        .map_err(argument)?;
    if n == SVCallRecord::UNDEFINED_LENGTH {
        return Ok(None);
    }
    if n < 0 {
        return Err(state(format!(
            "Length must be non-negative or -1 for variant {}",
            vc.getID()
        )));
    }
    Ok(Some(n))
}
pub(crate) fn create<'a>(
    vc: &'a VC,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<SVCallRecord<'a>> {
    createWithIntervals(vc, dictionary, None)
}
pub(crate) fn createWithIntervals<'a>(
    vc: &'a VC,
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&mut Vec<(Type, SimpleInterval, String)>>,
) -> HtsResult<SVCallRecord<'a>> {
    let id = vc.getID();
    let svType = inferStructuralVariantType(vc)?;
    getComplexSubtype(vc)?;
    parseComplexIntervals(vc, dictionary, intervals)?;
    if !vc.hasAttribute(ALGORITHMS_ATTRIBUTE) {
        return Err(argument(format!(
            "Expected {ALGORITHMS_ATTRIBUTE} field for variant {id}"
        )));
    }
    for v in vc
        .getAttributeAsStringList("EVIDENCE", None)
        .into_iter()
        .flatten()
    {
        if !matches!(v.as_str(), "BAF" | "PE" | "RD" | "SR" | ".") {
            return Err(argument(format!("No enum constant org.broadinstitute.hellbender.tools.spark.sv.utils.GATKSVVCFConstants.EvidenceTypes.{v}")));
        }
    }
    if !matches!(svType, Type::DEL | Type::DUP | Type::CNV) {
        if let Some(strands) = vc.getAttributeAsString("STRANDS", None) {
            if strands.encode_utf16().count() != 2 {
                return Err(argument(format!(
                    "Strands field is not 2 characters long for variant {id}"
                )));
            }
            if !strands.starts_with(['+', '-']) {
                return Err(argument(format!(
                    "Valid start strand not found for variant {id}"
                )));
            }
            if !strands.ends_with(['+', '-']) {
                return Err(argument(format!(
                    "Valid end strand not found for variant {id}"
                )));
            }
        }
    }
    let contigA = vc.getContig();
    let positionA = vc.getStart();
    let (contigB, positionB) = match svType {
        Type::BND | Type::CTX => {
            if !vc.hasAttribute("CHR2") || !vc.hasAttribute("END2") {
                return Err(exception("org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    format!("Bad input: Attributes END2 and CHR2 are required for BND and CTX records (variant {id}).")));
            }
            (
                Cow::Owned(vc.getAttributeAsString("CHR2", None).unwrap_or_default()),
                vc.getAttributeAsInt("END2", 0).map_err(argument)?,
            )
        }
        Type::INS => (Cow::Borrowed(contigA), positionA),
        _ => (Cow::Borrowed(contigA), vc.getEnd()),
    };
    let provided = if matches!(svType, Type::INS | Type::CPX) {
        getLength(vc)?
    } else {
        None
    };
    let length = SVCallRecord::inferLength(svType, positionA, positionB, provided);
    Ok(SVCallRecord {
        contigA,
        positionA,
        contigB,
        positionB,
        svType,
        length,
    })
}

pub(crate) fn getComplexSubtype(vc: &VC) -> HtsResult<Option<String>> {
    let ty = vc.getAttributeAsString("CPX_TYPE", None);
    if let Some(t) = &ty {
        if !COMPLEX_VARIANT_SUBTYPES.contains(&t.as_str()) {
            return Err(argument(format!(
                "Invalid CPX subtype: {t}, valid values are: {}",
                COMPLEX_VARIANT_SUBTYPES.join(", ")
            )));
        }
    }
    Ok(ty)
}

pub(crate) fn getVariantBuilder(
    call: crate::sv_call_record::ActiveCall,
) -> HtsResult<ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder> {
    use ruhtsjdk::htsjdk::variant::variantcontext::{
        VariantAttribute as Value, VariantContextBuilder as Builder,
    };
    let filtered = call.site.isFiltered();
    let start = call.site.getStart();
    let mut b = Builder::fromOwnedVariant(call.site);
    let cross = matches!(call.svType, Type::BND | Type::CTX);
    let end = if cross { start } else { call.positionB };
    b.stop(i64::from(end))
        .attribute("END", end)
        .attribute("SVTYPE", format!("{:?}", call.svType));
    if !filtered {
        b.unfiltered();
    }
    if !cross {
        b.rmAttributes(["END2", "CHR2"]);
    }
    if let Some(length) = call.length {
        b.attribute("SVLEN", length);
    } else {
        b.rmAttribute("SVLEN");
    }
    if matches!(call.svType, Type::DEL | Type::DUP | Type::CNV) {
        b.rmAttribute("STRANDS");
    }
    if !call.intervals.is_empty() {
        b.attribute(
            "CPX_INTERVALS",
            Value::List(
                call.intervals
                    .iter()
                    .map(|x| Value::String(x.2.clone()))
                    .collect(),
            ),
        );
    }
    Ok(b)
}
