//! Reference-dependent FlowAnnotatorBase operations for the germline caller.
use super::{exception, isSpecial, HtsResult, ReferenceContext, Value, VC, GC_CONTENT_SIZE};
use crate::{
    gatk_vcf_constants::FLOW_GC_CONTENT,
    variant_annotator_engine_native::hmer_indel_nuc,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder;

#[path = "../CycleSkipStatus.rs"]
mod cycle_skip_status;
#[path = "../HmerIndelLength.rs"]
mod hmer_indel_length;
#[path = "../HmerMotifs.rs"]
mod hmer_motifs;
#[path = "../VariantType.rs"]
mod variant_type;

const MOTIF_SIZE: usize = 5;
// FlowBasedRead.DEFAULT_FLOW_ORDER. CycleSkipStatus requires an actual order.
const DEFAULT_FLOW_ORDER: &str = "TGCA";

#[derive(Clone, Copy, Default)]
pub(crate) struct Selection {
    gc: bool,
    hmerLength: bool,
    hmerNucleotide: bool,
    motifs: bool,
    variantType: bool,
    cycleSkip: bool,
}

impl Selection {
    pub(crate) fn select(&mut self, name: &str) -> bool {
        let field = match name {
            "GcContent" => &mut self.gc,
            "HmerIndelLength" => &mut self.hmerLength,
            "HmerIndelNuc" => &mut self.hmerNucleotide,
            "HmerMotifs" => &mut self.motifs,
            "VariantType" => &mut self.variantType,
            "CycleSkipStatus" => &mut self.cycleSkip,
            _ => return false,
        };
        *field = true;
        true
    }

    pub(crate) fn getKeyNames(self) -> impl Iterator<Item = &'static str> {
        [
            (self.cycleSkip, cycle_skip_status::getKeyNames()[0]),
            (self.gc, FLOW_GC_CONTENT),
            (self.hmerLength, hmer_indel_length::getKeyNames()[0]),
            (self.hmerNucleotide, hmer_indel_nuc::getKeyNames()[0]),
            (self.motifs, hmer_motifs::getKeyNames()[0]),
            (self.motifs, hmer_motifs::getKeyNames()[1]),
            (self.variantType, variant_type::getKeyNames()[0]),
        ].into_iter().filter_map(|(enabled, key)| enabled.then_some(key))
    }

    pub(crate) fn needsRef(self) -> bool {
        self.gc || self.needsHmer()
    }

    fn needsHmer(self) -> bool {
        self.hmerLength || self.hmerNucleotide || self.motifs || self.variantType || self.cycleSkip
    }

    pub(crate) fn annotate(
        self,
        reference: &mut ReferenceContext,
        locus: (i32, i32),
        vc: VC,
        order: Option<&str>,
    ) -> HtsResult<VC> {
        let start = (locus.0 - 10).max(1);
        self.annotateWindow(reference, start, locus.1.saturating_add(10), vc, order)
    }

    pub(crate) fn annotateWindow(
        self,
        reference: &mut ReferenceContext,
        start: i32,
        end: i32,
        vc: VC,
        order: Option<&str>,
    ) -> HtsResult<VC> {
        let bases = reference.getBases(vc.getContig(), start, end)?;
        let window = Window { bases: &bases, start };
        let mut result = VariantContextBuilder::fromVariant(&vc);
        if self.gc {
            let begin = vc.getStart() - GC_CONTENT_SIZE / 2 + 1;
            if let Some(seq) = window.getRefMotif(begin, GC_CONTENT_SIZE as usize) {
                result.attribute(FLOW_GC_CONTENT, super::gcContentOf(seq));
            }
        }
        if self.needsHmer() {
            let orderToUse = order.unwrap_or(DEFAULT_FLOW_ORDER);
            let rows = window.isHmerIndel(&vc, orderToUse)?;
            let alts = vc.getAlternateAlleles();
            if let Some(rows) = &rows {
                if self.hmerLength {
                    result.attribute(hmer_indel_length::getKeyNames()[0],
                        Value::List(rows.iter().map(|r| Value::Integer(r.length)).collect()));
                }
                if self.hmerNucleotide {
                    result.attribute(
                        hmer_indel_nuc::getKeyNames()[0],
                        hmer_indel_nuc::formatNucleotides(rows.iter().map(|r| r.nucleotide)),
                    );
                }
            }
            if self.variantType {
                result.attribute(variant_type::getKeyNames()[0], Value::from(variant_type::variantType(&vc, rows.as_deref())));
            }
            if self.motifs || self.cycleSkip {
                let left = window.getLeftMotif(&vc);
                let right = window.getRightMotif(&vc, rows.as_deref())?;
                if self.cycleSkip {
                    let mut values = Vec::with_capacity(alts.len());
                    for (i, alt) in alts.iter().enumerate() {
                        let value = if isSpecial(alt) || alt.length() != vc.getReference().length() {
                            "NA"
                        } else {
                            let missing = |field: &str| exception("java.lang.NullPointerException",
                                format!("Cannot invoke \"java.util.List.get(int)\" because \"localContext.{field}\" is null"));
                            let left = left.as_ref().ok_or_else(|| missing("leftMotif"))?;
                            let hmers = rows.as_ref().ok_or_else(|| missing("rightMotif"))?;
                            // Java concatenates a null element as "null" when
                            // getRightMotif could not fill a clipped motif.
                            let suffix = right.as_ref().map(|s| s[i].as_str())
                                .or(hmers[i].right.as_deref()).unwrap_or("null");
                            cycle_skip_status::cycleSkip(vc.getReference(), alt, &left[i], suffix, orderToUse)?
                        };
                        values.push(Value::from(value));
                    }
                    if order.is_some() {
                        result.attribute(cycle_skip_status::getKeyNames()[0], Value::List(values));
                    }
                }
                if self.motifs {
                    for (key, values) in [(hmer_motifs::getKeyNames()[0], left), (hmer_motifs::getKeyNames()[1], right)] {
                        if let Some(values) = values {
                            result.attribute(key, Value::List(values.into_iter().map(Value::String).collect()));
                        }
                    }
                }
            }
        }
        result.makeOwned().map_err(|e| crate::failure::Failure(3, e.to_string()))
    }
}

struct Window<'a> {
    bases: &'a [u8],
    start: i32,
}

#[derive(Default)]
struct Hmer {
    length: i32,
    nucleotide: Option<char>,
    right: Option<String>,
}

impl Window<'_> {
    fn getRefMotif(&self, start: i32, length: usize) -> Option<&[u8]> {
        let i = usize::try_from(start.wrapping_sub(self.start)).ok()?;
        self.bases.get(i..i + length)
    }
}
