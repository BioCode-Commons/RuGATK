//! Borrowed site-only projection for SVStratify. No genotype materialization
//! is needed by any stratum. The original context is retained for writing.
#![allow(non_snake_case)]
use crate::gatksv_vcf_constants::StructuralVariantAnnotationType as Type;

#[path = "SVLocatable.rs"]
pub(crate) mod locatable;

pub(crate) struct SVCallRecord<'a> {
    pub(crate) contigA: &'a str,
    pub(crate) positionA: i32,
    pub(crate) contigB: std::borrow::Cow<'a, str>,
    pub(crate) positionB: i32,
    pub(crate) svType: Type,
    pub(crate) length: Option<i32>,
}
impl SVCallRecord<'_> {
    pub(crate) const UNDEFINED_LENGTH: i32 = -1;
    pub(crate) fn inferLength(
        svType: Type,
        positionA: i32,
        positionB: i32,
        length: Option<i32>,
    ) -> Option<i32> {
        match svType {
            Type::DEL | Type::DUP | Type::CNV | Type::INV => {
                Some(positionB.wrapping_sub(positionA).wrapping_add(1))
            }
            Type::BND | Type::CTX => None,
            Type::INS | Type::CPX => length,
        }
    }
}

// Owned representation for the streaming concordance queues. Truth records
// retain only the fields used to compare calls and annotate their matches.
use crate::{
    failure::HtsResult, simple_interval::SimpleInterval, sv_call_record_utils::argument,
    variant_context_getters_native::getAttributeAsInt,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext as VC};
#[derive(Clone)]
pub(crate) struct ActiveCall {
    pub(crate) site: VC,
    pub(crate) positionB: i32,
    pub(crate) contigB: String,
    pub(crate) svType: Type,
    pub(crate) length: Option<i32>,
    pub(crate) depthOnly: bool,
    pub(crate) subtype: Option<String>,
    pub(crate) strands: Option<String>,
    pub(crate) intervals: Vec<(Type, SimpleInterval, String)>,
}
impl ActiveCall {
    pub(crate) fn new(
        projected: &SVCallRecord,
        input: &VC,
        site: VC,
        intervals: Vec<(Type, SimpleInterval, String)>,
    ) -> HtsResult<Self> {
        Ok(Self::prepare(projected, input, intervals)(site))
    }
    // Capture only the small derived fields before the projection's borrow
    // ends. A caller retaining the full input site can move it into the call.
    pub(crate) fn prepare(
        projected: &SVCallRecord,
        input: &VC,
        mut intervals: Vec<(Type, SimpleInterval, String)>,
    ) -> impl FnOnce(VC) -> Self {
        intervals.sort_by(|a, b| a.2.encode_utf16().cmp(b.2.encode_utf16()));
        let algorithms = input.getAttributeAsStringList("ALGORITHMS", None);
        let depthOnly = algorithms.len() == 1 && algorithms[0].as_deref() == Some("depth");
        let positionB = projected.positionB;
        let contigB = projected.contigB.to_string();
        let svType = projected.svType;
        let length = projected.length;
        let subtype = input.getAttributeAsString("CPX_TYPE", None);
        let strands = input.getAttributeAsString("STRANDS", None);
        move |site| Self {
            positionB,
            contigB,
            svType,
            length,
            subtype,
            strands,
            site,
            depthOnly,
            intervals,
        }
    }
    pub(crate) fn isIntrachromosomal(&self) -> bool {
        locatable::SVLocatable::isIntrachromosomal(self)
    }
    pub(crate) fn isCarrier(&self, g: &Genotype) -> HtsResult<bool> {
        if self.site.getAlternateAlleles().is_empty() {
            return Ok(false);
        }
        if !g.hasExtendedAttribute("ECN") {
            return Err(argument("Genotype missing required field ECN"));
        }
        let expected = getAttributeAsInt(g, "ECN", 0)?;
        if expected == 0 {
            return Ok(false);
        }
        if g.isCalled() {
            return Ok(g
                .getAlleles()
                .iter()
                .any(|a| !a.isReference() && !a.isNoCall()));
        }
        let cn = getAttributeAsInt(g, "CN", getAttributeAsInt(g, "RD_CN", expected)?)?;
        Ok(match self.svType {
            Type::DEL => cn < expected,
            Type::DUP => cn > expected,
            Type::CNV => cn != expected,
            _ => false,
        })
    }
}
