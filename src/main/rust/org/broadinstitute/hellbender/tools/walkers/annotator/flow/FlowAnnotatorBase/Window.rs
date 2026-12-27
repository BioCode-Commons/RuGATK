//! Reference-dependent FlowAnnotatorBase operations for the germline caller.
use super::{exception, isSpecial, HtsResult, ReferenceContext, Value, VC, GC_CONTENT_SIZE};
use crate::{flow_based_key_codec::baseArrayToKey, gatk_vcf_constants::*};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContextBuilder};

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
            (self.cycleSkip, FLOW_CYCLESKIP_STATUS),
            (self.gc, FLOW_GC_CONTENT),
            (self.hmerLength, FLOW_HMER_INDEL_LENGTH),
            (self.hmerNucleotide, FLOW_HMER_INDEL_NUC),
            (self.motifs, FLOW_LEFT_MOTIF),
            (self.motifs, FLOW_RIGHT_MOTIF),
            (self.variantType, FLOW_VARIANT_TYPE),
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
        let bases = reference.getBases(vc.getContig(), start, locus.1.saturating_add(10))?;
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
                    result.attribute(FLOW_HMER_INDEL_LENGTH,
                        Value::List(rows.iter().map(|r| Value::Integer(r.length)).collect()));
                }
                if self.hmerNucleotide {
                    result.attribute(FLOW_HMER_INDEL_NUC, Value::List(rows.iter().map(|r| {
                        r.nucleotide.map_or(Value::Null, |c| Value::String(c.to_string()))
                    }).collect()));
                }
            }
            if self.variantType {
                result.attribute(FLOW_VARIANT_TYPE, Value::from(variantType(&vc, rows.as_deref())));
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
                            cycleSkip(vc.getReference(), alt, &left[i], suffix, orderToUse)?
                        };
                        values.push(Value::from(value));
                    }
                    if order.is_some() {
                        result.attribute(FLOW_CYCLESKIP_STATUS, Value::List(values));
                    }
                }
                if self.motifs {
                    for (key, values) in [(FLOW_LEFT_MOTIF, left), (FLOW_RIGHT_MOTIF, right)] {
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

    fn getReferenceHmerPlus(&self, start: i32) -> Option<&[u8]> {
        let seq = self.bases.get(usize::try_from(start - self.start).ok()?..)?;
        let first = seq.first()?;
        let n = seq.iter().take_while(|b| *b == first).count();
        Some(&seq[..seq.len().min(n + MOTIF_SIZE)])
    }

    fn isHmerIndel(&self, vc: &VC, order: &str) -> HtsResult<Option<Vec<Hmer>>> {
        let mut rows = Vec::with_capacity(vc.getAlternateAlleles().len());
        // The reference haplotype and its key are the same for every alternate.
        let mut shared = None;
        for alt in vc.getAlternateAlleles() {
            let mut entry = Hmer::default();
            if !isSpecial(alt) {
                if shared.is_none() {
                    let index = vc.getStart() - 1 - self.start;
                    let before = self.bases.get(index as usize).ok_or_else(|| {
                        let msg = if index < 0 {
                            format!("the index cannot be negative: {index}")
                        } else {
                            format!("the index points past the last element of the collection or array: {index} > {}", self.bases.len() as i64 - 1)
                        };
                        exception("java.lang.IllegalArgumentException", &msg)
                    })?;
                    let Some(after) = self.getReferenceHmerPlus(vc.getEnd().saturating_add(1)) else {
                        return Ok(None);
                    };
                    let prefix = std::slice::from_ref(before);
                    let hap = [prefix, vc.getReference().getBases(), after].concat();
                    let key = baseArrayToKey(&hap, order)?;
                    shared = Some((prefix, after, hap, key));
                }
                if let Some((before, after, hap, key)) = &shared {
                    let altKey = baseArrayToKey(&[*before, alt.getBases(), *after].concat(), order)?;
                    if key.len() == altKey.len() {
                        let mut diffs = key.iter().zip(&altKey).enumerate().filter(|(_, (a, b))| a != b);
                        if let Some((i, (&a, &b))) = diffs.next() {
                            if diffs.next().is_none() && a.max(b) != 0 {
                                entry.length = a.max(b);
                                let nuc = order.as_bytes()[i % order.encode_utf16().count()];
                                entry.nucleotide = char::from_u32(nuc as i8 as u16 as u32);
                                if alt.length() != vc.getReference().length() {
                                    let from = key[..=i].iter().sum::<i32>() as usize;
                                    entry.right = Some(String::from_utf8_lossy(
                                        &hap[from..hap.len().min(from + MOTIF_SIZE)]
                                    ).into_owned());
                                }
                            }
                        }
                    }
                }
            }
            rows.push(entry);
        }
        Ok(Some(rows))
    }

    fn getLeftMotif(&self, vc: &VC) -> Option<Vec<String>> {
        let m = self.getRefMotif(vc.getStart() - MOTIF_SIZE as i32, MOTIF_SIZE)?;
        let reference = vc.getReference();
        Some(vc.getAlternateAlleles().iter().map(|a| {
            if reference.length() == a.length() {
                String::from_utf8_lossy(m).into_owned()
            } else {
                let mut motif = String::from_utf8_lossy(&m[1..]).into_owned();
                motif.push(char::from(reference.getBases()[0]));
                motif
            }
        }).collect())
    }

    fn getRightMotif(&self, vc: &VC, rows: Option<&[Hmer]>) -> HtsResult<Option<Vec<String>>> {
        let start = vc.getStart().wrapping_add(vc.getReference().length());
        let Some(m) = self.getRefMotif(start, MOTIF_SIZE) else { return Ok(None) };
        let rows = rows.ok_or_else(|| exception("java.lang.NullPointerException",
            "Cannot invoke \"java.util.List.size()\" because \"localContext.rightMotif\" is null"))?;
        Ok(Some(rows.iter().map(|r| r.right.clone().unwrap_or_else(||
            String::from_utf8_lossy(m).into_owned())).collect()))
    }
}

fn variantType(vc: &VC, rows: Option<&[Hmer]>) -> &'static str {
    let alts = vc.getAlternateAlleles();
    if alts.iter().all(|a| isSpecial(a) || a.length() == vc.getReference().length()) {
        "snp"
    } else if rows.is_some_and(|rows| alts.iter().zip(rows).all(|(a, r)| isSpecial(a) || r.length != 0)) {
        "h-indel"
    } else {
        "non-h-indel"
    }
}

fn cycleSkip(reference: &Allele, alt: &Allele, left: &str, right: &str, order: &str) -> HtsResult<&'static str> {
    let key = |a: &Allele| baseArrayToKey(&[left.as_bytes(), a.getBases(), right.as_bytes()].concat(), order);
    let r = key(reference)?;
    let t = key(alt)?;
    Ok(if r.len() != t.len() {
        "cycle-skip"
    } else if r.iter().zip(&t).any(|(&x, &y)| (x == 0) ^ (y == 0)) {
        "possible-cycle-skip"
    } else {
        "non-skip"
    })
}
