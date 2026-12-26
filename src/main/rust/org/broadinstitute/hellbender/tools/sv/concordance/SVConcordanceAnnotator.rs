//! The per-genotype contingency scheme differs from the Picard summary's
//! GA4GH scheme. In particular, NO_CALL and IS_MIXED produce EMPTY.
#![allow(non_snake_case)]
use crate::{
    canonical_sv_linkage::CanonicalLinkageResult,
    failure::HtsResult,
    gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    sv_allele_counter::SVAlleleCounter,
    sv_call_record::ActiveCall as Call,
    sv_call_record_utils::{argument, getVariantBuilder},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantAttribute as Value, VariantContext as VC,
    VariantContextBuilder as Builder, VariantType,
};
use rupicard_core::picard::{
    cmdline::command_line_program::NativeResult,
    vcf::{
        genotype_concordance_counts::GenotypeConcordanceCounts as Counts,
        genotype_concordance_scheme::{GenotypeConcordanceScheme as Scheme, SchemeDefinition},
        genotype_concordance_states::{
            CallState as Eval, ContingencyState, TruthAndCallStates as States, TruthState as Truth,
        },
        genotype_concordance_summary_metrics::GenotypeConcordanceSummaryMetrics as Metrics,
    },
};
use std::{cell::OnceCell, collections::HashSet, sync::Arc};
struct SVGenotypeConcordanceScheme;
impl SchemeDefinition for SVGenotypeConcordanceScheme {
    fn initiateScheme(&self, s: &mut Scheme) -> NativeResult<()> {
        use ContingencyState::*;
        const E: &[ContingencyState] = &[EMPTY];
        const N: &[ContingencyState] = &[NA];
        for state in [Eval::MISSING, Eval::HOM_REF] {
            s.addRow(
                state,
                &[&[TN], &[TN], &[TN, FN], &[FN], &[FN], E, N, N, N, N, N],
            )?;
        }
        s.addRow(
            Eval::HET_REF_VAR1,
            &[
                &[FP, TN],
                &[FP, TN],
                &[TP, TN],
                &[TP, FN],
                &[TP, FN],
                E,
                N,
                N,
                N,
                N,
                N,
            ],
        )?;
        s.addRow(
            Eval::HET_REF_VAR2,
            &[
                &[FP, TN],
                &[FP, TN],
                &[FP, TN, FN],
                &[TP, FP, FN],
                &[FP, FN],
                E,
                N,
                N,
                N,
                N,
                N,
            ],
        )?;
        s.addRow(
            Eval::HET_VAR1_VAR2,
            &[
                &[FP],
                &[FP],
                &[TP, FP],
                &[TP],
                &[TP, FP, FN],
                E,
                N,
                N,
                N,
                N,
                N,
            ],
        )?;
        s.addRow(
            Eval::HOM_VAR1,
            &[&[FP], &[FP], &[TP, FP], &[TP, FN], &[TP], E, N, N, N, N, N],
        )?;
        s.addRow(
            Eval::HOM_VAR2,
            &[
                &[FP],
                &[FP],
                &[FP, FN],
                &[TP, FN],
                &[FP, FN],
                E,
                N,
                N,
                N,
                N,
                N,
            ],
        )?;
        for state in [Eval::NO_CALL, Eval::IS_MIXED] {
            s.addRow(state, &[E, E, E, E, E, E, N, N, N, N, N])?;
        }
        Ok(())
    }
}
fn getTruthState(g: Option<&Genotype>) -> Truth {
    let Some(g) = g else { return Truth::NO_CALL };
    if g.isHomRef() {
        Truth::HOM_REF
    } else if g.isHet() {
        Truth::HET_REF_VAR1
    } else if g.isHomVar() {
        Truth::HOM_VAR1
    } else if g.isNoCall() || g.getPloidy() == 0 {
        Truth::NO_CALL
    } else {
        Truth::IS_MIXED
    }
}
fn getEvalState(g: &Genotype) -> Eval {
    if g.isHomRef() {
        Eval::HOM_REF
    } else if g.isHet() {
        Eval::HET_REF_VAR1
    } else if g.isHomVar() {
        Eval::HOM_VAR1
    } else if g.isNoCall() || g.getPloidy() == 0 {
        Eval::NO_CALL
    } else {
        Eval::IS_MIXED
    }
}
fn copyNumbersMatch(g: &Genotype, t: Option<&Genotype>) -> HtsResult<Option<i32>> {
    let Some(t) = t else { return Ok(None) };
    if !g.hasExtendedAttribute("CN") || !t.hasExtendedAttribute("CN") {
        return Ok(None);
    }
    use crate::variant_context_getters_native::getAttributeAsInt;
    let left = getAttributeAsInt(g, "CN", -1)?;
    let right = getAttributeAsInt(t, "CN", -1)?;
    Ok(Some(i32::from(left == right)))
}
fn hasAlleleFrequencyAnnotations(v: &VC) -> bool {
    ["AC", "AF", "AN"]
        .iter()
        .all(|k| !matches!(v.getAttribute(k), None | Some(Value::Null)))
}
fn annotateAlleles(
    builder: &mut Builder,
    eval: Option<SVAlleleCounter>,
    truth: Option<&VC>,
    calculatedTruth: Option<SVAlleleCounter>,
) -> HtsResult<()> {
    if let Some(c) = eval {
        builder
            .attribute("AC", c.counts)
            .attribute("AF", c.frequencies)
            .attribute("AN", c.number);
    }
    let Some(t) = truth else {
        builder.rmAttributes(["TRUTH_AC", "TRUTH_AF", "TRUTH_AN"]);
        return Ok(());
    };
    if hasAlleleFrequencyAnnotations(t) {
        for k in ["AC", "AF", "AN"] {
            if let Some(v) = t.getAttribute(k) {
                builder.attribute(format!("TRUTH_{k}"), v.clone());
            }
        }
    } else {
        // As in SVConcordanceAnnotator use the evaluation alleles for both.
        let c = calculatedTruth.ok_or("Missing calculated allele count")?;
        builder
            .attribute("TRUTH_AC", c.counts)
            .attribute("TRUTH_AF", c.frequencies)
            .attribute("TRUTH_AN", c.number);
    }
    Ok(())
}
pub(crate) struct SVConcordanceAnnotator {
    samples: HashSet<String>,
    scheme: Scheme,
    // A fixed concordance scheme has one ordered string per pair. Populate
    // only requested pairs so that an unsupported pair fails at the call site.
    labels: [[OnceCell<String>; Eval::ALL.len()]; Truth::ALL.len()],
}
impl SVConcordanceAnnotator {
    pub(crate) fn new(samples: HashSet<String>) -> HtsResult<Self> {
        Ok(Self {
            samples,
            labels: Default::default(),
            scheme: Scheme::new(SVGenotypeConcordanceScheme).map_err(internal)?,
        })
    }
    fn getContingencyStateString(&self, ts: Truth, cs: Eval) -> HtsResult<String> {
        let label = &self.labels[ts.ordinal() as usize][cs.ordinal() as usize];
        if let Some(text) = label.get() {
            return Ok(text.clone());
        }
        let text = self
            .scheme
            .getContingencyStateString(ts, cs)
            .map_err(internal)?;
        Ok(label.get_or_init(|| text).clone())
    }
    pub(crate) fn annotate(
        &self,
        eval: Call,
        closest: Option<(&Call, CanonicalLinkageResult)>,
        strata: Vec<String>,
    ) -> HtsResult<VC> {
        let v = &eval.site;
        let t = closest.map(|pair| &pair.0.site);
        let isCnv = eval.svType == Type::CNV;
        let mut counts = Counts::new();
        let mut matched = 0;
        let mut valid = 0;
        let calls = v.getGenotypes().toArray().map_err(internal)?;
        let mut annotations = Vec::with_capacity(calls.len());
        for (index, g) in calls.iter().enumerate() {
            let name = g.getSampleName().ok_or("Missing sample")?;
            let mut annotation = None;
            if self.samples.contains(name) {
                let other = match t {
                    Some(t) => {
                        // Header sample names are unique. Matching sample order
                        // needs no reconstructed lookup table on each truth VC.
                        let at = t
                            .getGenotypes()
                            .getGenotypes()
                            .map_err(internal)?
                            .get(index);
                        match at {
                            Some(m) if m.getSampleName() == Some(name) => Some(m.as_ref()),
                            _ => t.getGenotype(name).map_err(internal)?.map(|x| x.as_ref()),
                        }
                    }
                    None => None,
                };
                if isCnv {
                    let m = copyNumbersMatch(g, other)?;
                    if let Some(yes) = m {
                        valid += 1;
                        matched += yes
                    }
                    annotation = Some(m.map(Value::Integer).unwrap_or(Value::Null));
                } else {
                    if v.getAlternateAlleles().len() > 1 {
                        return Err(argument(format!(
                            "Record {} is multiallelic but this is not supported",
                            v.getID()
                        )));
                    }
                    let (ts, cs) = (getTruthState(other), getEvalState(g));
                    counts.increment(States::new(ts, cs));
                    let text = self.getContingencyStateString(ts, cs)?;
                    annotation = Some(Value::String(text));
                }
            }
            annotations.push(annotation);
        }
        let evalCounts = (!isCnv && v.hasGenotypes() && !hasAlleleFrequencyAnnotations(v))
            .then(|| SVAlleleCounter::new(v.getAlternateAlleles(), v))
            .transpose()?;
        let truthCounts = t
            .filter(|t| !isCnv && !hasAlleleFrequencyAnnotations(t))
            .map(|t| SVAlleleCounter::new(v.getAlternateAlleles(), t))
            .transpose()?;
        let mut b = getVariantBuilder(eval)?;
        // The evidence and both allele counters have now been read. Drop
        // the builder's old genotype context before constructing the new
        // genotypes, so that owned FORMAT maps can move without a deep copy.
        b.noGenotypes();
        let key = if isCnv { "TRUTH_CN_EQUAL" } else { "CONC_ST" };
        let mut genotypes = Vec::with_capacity(calls.len());
        for (g, value) in calls.into_iter().zip(annotations) {
            let empty = g.getPloidy() == 0;
            let mut genotype = GenotypeBuilder::fromOwnedGenotype(Arc::unwrap_or_clone(g));
            if let Some(value) = value {
                genotype.attribute(key, value).map_err(internal)?;
            }
            if empty {
                genotype.alleles(vec![Allele::NO_CALL]);
            }
            genotypes.push(Arc::new(genotype.into_genotype()));
        }
        b.genotypeList(genotypes).attribute(
            "STRAT",
            Value::List(strata.into_iter().map(Value::String).collect()),
        );
        b.attribute("STATUS", if t.is_some() { "TP" } else { "FP" })
            .rmAttribute("TRUTH_VID");
        if let Some((truth, link)) = closest {
            b.attribute("TRUTH_VID", truth.site.getID());
            for (k, f) in [
                ("TRUTH_RECIPROCAL_OVERLAP", link.reciprocalOverlap),
                ("TRUTH_SIZE_SIMILARITY", link.sizeSimilarity),
            ] {
                if let Some(f) = f {
                    b.attribute(k, f);
                } else {
                    b.rmAttribute(k);
                }
            }
            for (k, n) in [
                ("TRUTH_DISTANCE_START", link.breakpointDistance1),
                ("TRUTH_DISTANCE_END", link.breakpointDistance2),
            ] {
                if let Some(n) = n {
                    b.attribute(k, n);
                } else {
                    b.rmAttribute(k);
                }
            }
        }
        if isCnv {
            b.rmAttribute("CNV_CONCORDANCE");
            if valid > 0 {
                b.attribute("CNV_CONCORDANCE", matched as f64 / valid as f64);
            }
        } else {
            if t.is_some() {
                let m = Metrics::fromCounts(VariantType::SYMBOLIC, &counts, "truth", "eval", true)
                    .map_err(internal)?;
                for (k, f) in [
                    ("GENOTYPE_CONCORDANCE", m.GENOTYPE_CONCORDANCE),
                    (
                        "NON_REF_GENOTYPE_CONCORDANCE",
                        m.NON_REF_GENOTYPE_CONCORDANCE,
                    ),
                    ("HET_PPV", m.HET_PPV),
                    ("HET_SENSITIVITY", m.HET_SENSITIVITY),
                    ("HOMVAR_PPV", m.HOMVAR_PPV),
                    ("HOMVAR_SENSITIVITY", m.HOMVAR_SENSITIVITY),
                    ("VAR_PPV", m.VAR_PPV),
                    ("VAR_SENSITIVITY", m.VAR_SENSITIVITY),
                    ("VAR_SPECIFICITY", m.VAR_SPECIFICITY),
                ] {
                    if f.is_nan() {
                        b.rmAttribute(k);
                    } else {
                        b.attribute(k, f);
                    }
                }
            }
            annotateAlleles(&mut b, evalCounts, t, truthCounts)?;
        }
        b.makeOwned().map_err(internal)
    }
}
