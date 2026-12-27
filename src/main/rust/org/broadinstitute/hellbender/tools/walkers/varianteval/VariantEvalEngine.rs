//! Group variants by source and sample, then select the best comparison at each start.
use super::{
    manager::StratificationManager,
    strat::{Locus, Stratifier},
    *,
};
use crate::simple_interval::SimpleInterval;
pub(super) struct VariantEvalEngine<'a> {
    options: VariantEvalArgumentCollection<'a>,
    stratManager: StratificationManager,
    processed: i64,
    keys: Vec<usize>,
    unmatched: Vec<usize>,
    evals: Vec<Evaluation>,
    checkNovelty: bool,
}
struct Evaluation {
    vc: VC,
    singleton: bool,
}
#[derive(PartialEq)]
enum Match {
    Absent,
    Lenient,
    Strict,
}
fn doEvalAndCompMatch(eval: &VC, comp: &VC, strict: bool) -> Match {
    let evalType = eval.getType();
    let compType = comp.getType();
    if evalType == VariantType::NO_VARIATION || compType == VariantType::NO_VARIATION {
        return Match::Lenient;
    }
    if compType != evalType {
        return Match::Absent;
    }
    if eval.getAlternateAlleles().first() == comp.getAlternateAlleles().first()
        && eval.getReference() == comp.getReference()
    {
        Match::Strict
    } else if strict {
        Match::Absent
    } else {
        Match::Lenient
    }
}
fn findMatchingComp<'a>(
    eval: Option<&VC>,
    mut comps: impl Iterator<Item = &'a VC>,
    strict: bool,
) -> Option<&'a VC> {
    let Some(eval) = eval else {
        return comps.next();
    };
    let mut first = None;
    for comp in comps {
        match doEvalAndCompMatch(eval, comp, strict) {
            Match::Strict => return Some(comp),
            Match::Lenient if first.is_none() => first = Some(comp),
            _ => (),
        }
    }
    first
}
fn getSubsetOfVariantContext(vc: &VC, subset: &[String], keep: bool) -> HtsResult<Evaluation> {
    let sub = if vc.hasGenotypes() && vc.isBiallelic() && !keep && !subset.is_empty() {
        // VariantEval supplies a set of names here: the header union, a
        // single sample or the unique members of a pedigree family. Iterate
        // in exactly that order without building two more sets of names.
        use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypesContext, VariantContextBuilder};
        let mut calls = Vec::with_capacity(subset.len().min(vc.getNSamples() as usize));
        let alt = &vc.getAlternateAlleles()[0];
        let mut observed = false;
        for name in subset {
            if let Some(gt) = vc.getGenotype(name.as_str()).map_err(user)? {
                observed = observed || gt.getAlleles().contains(alt);
                calls.push(gt.clone());
            }
        }
        // The reference is retained even when the subset has no calls.
        let alleles = if observed { vc.getAlleles().to_vec() } else { vec![vc.getReference().clone()] };
        let mut builder = VariantContextBuilder::fromVariant(vc);
        builder.alleles(alleles).genotypes(GenotypesContext::fromGenotypes(calls));
        builder.makeOwned().map_err(user)?
    } else if vc.hasGenotypes() {
        vc.subContextFromSamplesWithAlleles(subset, !keep)
            .map_err(user)?
    } else {
        vc.clone()
    };
    ensureAnnotations(vc, sub)
}
fn ensureAnnotations(vc: &VC, mut sub: VC) -> HtsResult<Evaluation> {
    use ruhtsjdk::htsjdk::variant::variantcontext::{VariantContextBuilder, VariantContextUtils};
    let count = |v: &VC| -> HtsResult<i32> {
        Ok(v.getHetCount().map_err(user)? + 2 * v.getHomVarCount().map_err(user)?)
    };
    let singleton = vc
        .getAttributeAsBoolean("ISSINGLETON", false)
        .map_err(user)?
        || (vc.hasGenotypes() && count(vc)? == 1 && count(&sub)? == 1);
    // As in the Java engine, keep all three annotations if present, even
    // when subsetting the genotypes. Recompute the complete set otherwise.
    if vc.hasGenotypes() && !["AC", "AF", "AN"].iter().all(|key| sub.hasAttribute(key)) {
        let mut builder = VariantContextBuilder::fromVariant(&sub);
        VariantContextUtils::calculateChromosomeCountsForBuilder(&mut builder, true)
            .map_err(user)?;
        sub = builder.make().map_err(user)?;
    }
    Ok(Evaluation { vc: sub, singleton })
}
impl<'a> VariantEvalEngine<'a> {
    pub fn new(
        options: VariantEvalArgumentCollection<'a>,
        ranges: &[SimpleInterval],
    ) -> HtsResult<Self> {
        let processed = ranges
            .iter()
            .map(|r| i64::from(r.getEnd()) - i64::from(r.getStart()) + 1)
            .sum();
        let stratManager = StratificationManager::new(&options, ranges)?;
        let checkNovelty = options.strata.contains(&Stratifier::Novelty)
            && options.tracks.iter().any(|input| input.known);
        Ok(Self {
            evals: Vec::new(),
            checkNovelty,
            options,
            stratManager,
            processed,
            keys: Vec::new(),
            unmatched: Vec::new(),
        })
    }
    pub fn apply(
        &mut self,
        records: &[Vec<VC>],
        refBases: &[u8],
        intervals: Option<&mut (dyn interval_stratification::Source + 'static)>,
    ) -> HtsResult<()> {
        let opt = &self.options;
        let byFilter = opt.strata.contains(&Stratifier::Filter);
        let bySample = opt.strata.contains(&Stratifier::Sample);
        let inputs = &opt.tracks;
        let mut vec = variant_eval_context::VariantEvalContext {
            referenceContext: refBases,
            variantMap: records,
            featureContext: intervals,
            sampleNames: &opt.samples,
        };
        let samples = vec.getSampleNamesForEvaluation();
        // With no comparison track, evaluate once with a missing comparison.
        let compEnd = inputs.len().max(opt.nEval + 1);
        for t in 0..if opt.merge { 1 } else { opt.nEval } {
            let end = if opt.merge { opt.nEval } else { t + 1 };
            let evalName = inputs[t].name;
            // Family and Sample are mutually exclusive stratifiers. A
            // traversal group is either the full cohort or a named subset.
            let individuals = samples.iter().take(if bySample { samples.len() } else { 0 })
                .map(|s| (Some(s.as_str()), std::slice::from_ref(s)));
            let families = opt.families.iter().filter(|(name, _)| name != family::ALL)
                .map(|(name, members)| (Some(name.as_str()), members.as_slice()));
            for (sample, subset) in std::iter::once((None, samples))
                .chain(individuals).chain(families) {
                let evals = &mut self.evals;
                evals.clear();
                for vc in records[t..end].iter().flatten() {
                    if (!byFilter && vc.isFiltered()) || (sample.is_some() && !vc.hasGenotypes()) {
                        continue;
                    }
                    evals.push(getSubsetOfVariantContext(vc, subset, opt.keepAC0)?);
                }
                for i in 0..evals.len().max(1) {
                    let eval = evals.get(i).map(|entry| &entry.vc);
                    let singleton = evals.get(i).is_some_and(|entry| entry.singleton);
                    let known = self.checkNovelty && novelty::isKnown(eval, inputs, records);
                    let overlapping = vec.queryFeaturesIncludingOverlapping(eval)?;
                    for index in opt.nEval..compEnd {
                        let group = vec.getVariantsForFeature(index);
                        let eligible = group.iter().filter(|vc| byFilter || !vc.isFiltered());
                        let comp = findMatchingComp(eval, eligible, opt.strict);
                        let locus = Locus {
                            refBases: vec.getReferenceContext(),
                            overlapping,
                            eval,
                            comp,
                            afScale: opt.afScale,
                            compName: inputs.get(index).map(|t| t.name),
                            evalName,
                            sample: sample.unwrap_or(sample::ALL),
                            known,
                        };
                        self.stratManager.getKeys(
                            &locus, &opt.jexlExpressions, &mut self.keys,
                        )?;
                        if self.keys.is_empty() {
                            continue;
                        }
                        // Whether a remaining comparison matches any evaluation is
                        // independent of the stratification key. Preserve input order.
                        let unmatched = &mut self.unmatched;
                        unmatched.clear();
                        if group.len() > usize::from(comp.is_some()) {
                            for (otherIndex, other) in group.iter().enumerate() {
                                if comp.is_some_and(|m| std::ptr::eq(m, other))
                                    || (!byFilter && other.isFiltered())
                                {
                                    continue;
                                }
                                if !evals.iter().any(|e| {
                                    doEvalAndCompMatch(&e.vc, other, opt.strict) != Match::Absent
                                }) {
                                    unmatched.push(otherIndex);
                                }
                            }
                        }
                        for &key in &self.keys {
                            let context = &mut self.stratManager.contexts[key];
                            context.apply(opt, eval, comp, singleton)?;
                            for &otherIndex in unmatched.iter() {
                                context.apply(opt, None, Some(&group[otherIndex]), false)?;
                            }
                        }
                    }
                }
            }
        }
        self.evals.clear();
        Ok(())
    }
    pub fn finalizeReport(&self, path: &Path) -> HtsResult<()> {
        use evaluator::Module;
        // Explicit MetricsCollection requests can omit a contributor.
        // Match the first dereference in Java's setData argument order,
        // after traversal and before the report file is opened.
        let modules = &self.options.modules;
        if !self.stratManager.contexts.is_empty() && modules.contains(&Module::MetricsCollection) {
            for (module, field, variable) in [
                (Module::CompOverlap, "concordantRate", "compOverlap"),
                (Module::IndelSummary, "n_SNPs", "indelSummary"),
                (Module::CountVariants, "nSNPs", "countVariants"),
                (Module::MultiallelicSummary, "nIndels", "multiallelicSummary"),
                (Module::TiTvVariantEvaluator, "tiTvRatio", "tiTvVariantEvaluator"),
            ] {
                if !modules.contains(&module) {
                    return Err(crate::queryname_sam::exception(
                        "java.lang.NullPointerException",
                        format!(r#"Cannot read field "{field}" because "{variable}" is null"#),
                    ));
                }
            }
        }
        writer::writeReport(path, &self.options, &self.stratManager, self.processed)
    }
}
