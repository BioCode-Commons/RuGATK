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
    if eval.getType() == VariantType::NO_VARIATION || comp.getType() == VariantType::NO_VARIATION {
        return Match::Lenient;
    }
    if comp.getType() != eval.getType() {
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
fn findMatchingComp<'a>(eval: Option<&VC>, comps: &[&'a VC], strict: bool) -> Option<&'a VC> {
    let Some(eval) = eval else {
        return comps.first().copied();
    };
    let mut first = None;
    for &comp in comps {
        match doEvalAndCompMatch(eval, comp, strict) {
            Match::Strict => return Some(comp),
            Match::Lenient if first.is_none() => first = Some(comp),
            _ => (),
        }
    }
    first
}
fn getSubsetOfVariantContext(vc: &VC, subset: &[String], keep: bool) -> HtsResult<Evaluation> {
    let sub = if vc.hasGenotypes() {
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
        })
    }
    pub fn apply(
        &mut self,
        records: &[Vec<VC>],
        refBases: &[u8],
        mut intervals: Option<&mut (dyn interval_stratification::Source + 'static)>,
    ) -> HtsResult<()> {
        let opt = &self.options;
        let byFilter = opt.strata.contains(&Stratifier::Filter);
        let bySample = opt.strata.contains(&Stratifier::Sample);
        let inputs = &opt.tracks;
        let mut comps = Vec::with_capacity(inputs.len() - opt.nEval);
        for (track, group) in inputs[opt.nEval..].iter().zip(&records[opt.nEval..]) {
            comps.push((
                Some(track.name),
                group
                    .iter()
                    .filter(|vc| byFilter || !vc.isFiltered())
                    .collect::<Vec<_>>(),
            ));
        }
        let absent = [(None, Vec::new())];
        let comps = if comps.is_empty() {
            &absent[..]
        } else {
            comps.as_slice()
        };
        for t in 0..if opt.merge { 1 } else { opt.nEval } {
            let end = if opt.merge { opt.nEval } else { t + 1 };
            let evalName = inputs[t].name;
            for sample in
                std::iter::once(None).chain(opt.samples.iter().filter(|_| bySample).map(Some))
            {
                let subset = sample.map_or(opt.samples.as_slice(), std::slice::from_ref);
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
                    let overlapping = match (eval, intervals.as_mut()) {
                        (Some(vc), Some(source)) => source.overlaps(vc)?,
                        _ => false,
                    };
                    for (compName, compSet) in comps {
                        let comp = findMatchingComp(eval, compSet, opt.strict);
                        let locus = Locus {
                            refBases,
                            overlapping,
                            eval,
                            compName: *compName,
                            evalName,
                            sample: sample.map_or(sample::ALL, String::as_str),
                            known,
                        };
                        self.stratManager.getKeys(&locus, &mut self.keys)?;
                        for &key in &self.keys {
                            let context = &mut self.stratManager.contexts[key];
                            context.apply(opt, eval, comp, singleton)?;
                            for &other in compSet {
                                if !comp.is_some_and(|m| std::ptr::eq(m, other))
                                    && !evals.iter().any(|e| {
                                        doEvalAndCompMatch(&e.vc, other, opt.strict)
                                            != Match::Absent
                                    })
                                {
                                    context.apply(opt, None, Some(other), false)?;
                                }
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
        writer::writeReport(path, &self.options, &self.stratManager, self.processed)
    }
}
