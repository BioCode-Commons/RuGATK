//! One set of evaluator instances per complete stratification state.
use super::{evaluator::Module, *};
#[derive(Default)]
pub(super) struct EvaluationContext {
    count: count::CountVariants,
    mendelian: mendelian::MendelianViolationEvaluator,
    titv: titv::TiTvVariantEvaluator,
    overlap: comp_overlap::CompOverlap,
    pub histogram: histogram::IndelLengthHistogram,
    indels: indel::IndelSummary,
    multi: multi::MultiallelicSummary,
    summary: summary::VariantSummary,
    validation: validation::ValidationReport,
    gt: genotype_filter::GenotypeFilterSummary,
    missing: missing_comp::PrintMissingComp,
    theta: theta::ThetaVariantEvaluator,
    af: variant_af::VariantAFEvaluator,
}
impl EvaluationContext {
    pub fn apply(
        &mut self,
        options: &VariantEvalArgumentCollection,
        eval: Option<&VC>,
        comp: Option<&VC>,
        singleton: bool,
    ) -> HtsResult<()> {
        for module in &options.modules {
            match module {
                Module::MendelianViolationEvaluator => {
                    if let Some(vc) = eval {
                        self.mendelian.update1(vc, &options.trios, options.mendelianViolationQualThreshold)?;
                    }
                }
                Module::CountVariants => {
                    if let Some(vc) = eval {
                        self.count.update1(vc, singleton, options.keepAC0)?;
                    }
                }
                Module::TiTvVariantEvaluator => self.titv.update2(eval, comp)?,
                Module::CompOverlap => self.overlap.update2(eval, comp)?,
                Module::IndelLengthHistogram => {
                    if let Some(vc) = eval {
                        self.histogram.update1(vc, options.keepAC0)?;
                    }
                }
                Module::ValidationReport => {
                    if let Some(vc) = comp {
                        self.validation.update2(eval, vc, &options.samples)?;
                    }
                }
                Module::MetricsCollection => (),
                Module::GenotypeFilterSummary => {
                    if let Some(vc) = eval {
                        self.gt.update1(vc)?;
                    }
                }
                Module::PrintMissingComp => self.missing.update2(eval, comp),
                Module::IndelSummary
                | Module::MultiallelicSummary
                | Module::VariantSummary
                | Module::ThetaVariantEvaluator
                | Module::VariantAFEvaluator => {
                    let Some(vc) = eval else {
                        continue;
                    };
                    if !options.keepAC0 && vc.isMonomorphicInSamples().map_err(user)? {
                        continue;
                    }
                    match module {
                        Module::IndelSummary => self.indels.update2(vc, comp, singleton)?,
                        Module::MultiallelicSummary => self.multi.update2(vc, comp),
                        Module::ThetaVariantEvaluator => self.theta.update1(vc)?,
                        Module::VariantAFEvaluator => self.af.update1(vc)?,
                        _ => self.summary.update2(vc, comp)?,
                    }
                }
            }
        }
        Ok(())
    }
    pub fn finalizeEvaluation(
        &self,
        module: Module,
        processed: i64,
        samples: &[String],
    ) -> HtsResult<Vec<String>> {
        Ok(match module {
            Module::MendelianViolationEvaluator => self.mendelian.finalizeEvaluation(),
            Module::CountVariants => self.count.finalizeEvaluation(processed),
            Module::TiTvVariantEvaluator => self.titv.finalizeEvaluation(),
            Module::CompOverlap => self.overlap.finalizeEvaluation(),
            Module::ValidationReport => self.validation.finalizeEvaluation(),
            Module::GenotypeFilterSummary => self.gt.finalizeEvaluation(),
            Module::ThetaVariantEvaluator => self.theta.finalizeEvaluation(),
            Module::VariantAFEvaluator => self.af.finalizeEvaluation(),
            Module::PrintMissingComp => self.missing.finalizeEvaluation(),
            Module::IndelSummary => self.indels.finalizeEvaluation(),
            Module::MultiallelicSummary => self.multi.finalizeEvaluation(processed),
            Module::MetricsCollection => metrics::setData(
                &self.overlap,
                &self.indels,
                &self.count,
                &self.multi,
                &self.titv,
            ),
            Module::VariantSummary => self.summary.finalizeEvaluation(processed, samples)?,
            Module::IndelLengthHistogram => {
                return Err("Histogram needs one row for each length".into())
            }
        })
    }
}
