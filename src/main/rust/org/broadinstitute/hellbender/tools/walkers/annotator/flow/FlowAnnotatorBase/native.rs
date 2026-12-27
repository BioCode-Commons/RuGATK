//! FlowAnnotatorBase calculations shared by the native site annotations.
use super::{HtsResult, ReferenceContext, VC};
use crate::queryname_sam::exception;
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantAttribute as Value};

const GC_CONTENT_SIZE: i32 = 10;

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "Window.rs"]
pub(crate) mod window;

fn isSpecial(allele: &Allele) -> bool {
    allele == &Allele::SPAN_DEL || allele == &Allele::NON_REF_ALLELE
}

// LocalContext.asAttributes retains only the requested output. Each
// invocation visits the VCF alternates in order, including symbolic ones.
pub(crate) fn indelClassify(vc: &VC, length: bool) -> Value {
    let reference = vc.getReference().length();
    let values = vc.getAlternateAlleles().iter().map(|allele| {
        let n = allele.length();
        if length {
            if n == reference || isSpecial(allele) { Value::Null }
            else { Value::Integer((reference - n).abs()) }
        } else {
            match reference.cmp(&n) {
                std::cmp::Ordering::Equal => Value::from("NA"),
                std::cmp::Ordering::Less => Value::from("ins"),
                std::cmp::Ordering::Greater => Value::from("del"),
            }
        }
    }).collect();
    Value::List(values)
}

pub(super) fn gcContent(vc: &VC, reference: Option<&mut ReferenceContext>) -> HtsResult<Option<Value>> {
    let context = reference.ok_or_else(|| {
        exception("java.lang.IllegalStateException", "-R (reference) argument must be provided")
    })?;
    let start = vc.getStart() - GC_CONTENT_SIZE / 2 + 1;
    if start < 1 { return Ok(None); }
    let end = start.saturating_add(GC_CONTENT_SIZE - 1);
    let seq = context.getBases(vc.getContig(), start, end)?;
    if seq.len() != GC_CONTENT_SIZE as usize { return Ok(None); }
    Ok(Some(gcContentOf(&seq)))
}

fn gcContentOf(seq: &[u8]) -> Value {
    let gcCount = seq.iter().filter(|&&b| b == b'G' || b == b'C').count();
    Value::Float(gcCount as f32 / seq.len() as f32)
}
