use super::*;
use crate::simple_interval::SimpleInterval;
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
// Java orders stratifiers by name, including required ones.
pub(super) enum Stratifier {
    AlleleCount,
    AlleleFrequency,
    CompFeatureInput,
    Contig,
    CpG,
    EvalFeatureInput,
    Filter,
    FilterType,
    IndelSize,
    IntervalStratification,
    JexlExpression,
    Novelty,
    OneBPIndel,
    Sample,
    TandemRepeat,
    VariantType,
}
pub(super) fn initializeStratificationObjects(
    args: &ParsedArguments,
) -> HtsResult<Vec<Stratifier>> {
    use Stratifier::*;
    let mut strata = vec![CompFeatureInput, EvalFeatureInput];
    if args.get("do-not-use-all-standard-stratifications") != Some("true") {
        strata.extend([JexlExpression, Novelty]);
    }
    for name in args.values("stratification-module") {
        strata.push(match name.as_str() {
            "AlleleCount" => AlleleCount,
            "AlleleFrequency" => AlleleFrequency,
            "IndelSize" => IndelSize,
            "OneBPIndel" => OneBPIndel,
            "CompFeatureInput" => CompFeatureInput,
            "Contig" => Contig,
            "EvalFeatureInput" => EvalFeatureInput,
            "Filter" => Filter,
            "JexlExpression" => JexlExpression,
            "Novelty" => Novelty,
            "Sample" => Sample,
            "VariantType" => VariantType,
            "CpG" => CpG,
            "FilterType" => FilterType,
            "IntervalStratification" => IntervalStratification,
            "TandemRepeat" => TandemRepeat,
            "Degeneracy" | "Family" | "FunctionalClass" | "SnpEffPositionModifier" => {
                return Err(Failure(
                    69,
                    format!("VariantEval stratifier {name} is unavailable in this build."),
                ))
            }
            _ => return Err(arguments::missing(name)),
        });
    }
    strata.sort();
    strata.dedup();
    Ok(strata)
}
pub(super) struct Locus<'a> {
    pub refBases: &'a [u8],
    pub overlapping: bool,
    pub eval: Option<&'a VC>,
    pub evalName: &'a str,
    pub compName: Option<&'a str>,
    pub sample: &'a str,
    pub known: bool,
}
impl Stratifier {
    pub fn getFormat(self) -> &'static str {
        if matches!(self, Self::AlleleCount | Self::IndelSize) {
            "%d"
        } else {
            "%s"
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::AlleleCount => "AlleleCount",
            Self::AlleleFrequency => "AlleleFrequency",
            Self::IndelSize => "IndelSize",
            Self::OneBPIndel => "OneBPIndel",
            Self::CompFeatureInput => "CompFeatureInput",
            Self::Contig => "Contig",
            Self::CpG => "CpG",
            Self::FilterType => "FilterType",
            Self::IntervalStratification => "IntervalStratification",
            Self::TandemRepeat => "TandemRepeat",
            Self::EvalFeatureInput => "EvalFeatureInput",
            Self::Filter => "Filter",
            Self::JexlExpression => "JexlExpression",
            Self::Novelty => "Novelty",
            Self::Sample => "Sample",
            Self::VariantType => "VariantType",
        }
    }
    pub fn states(
        self,
        options: &VariantEvalArgumentCollection,
        ranges: &[SimpleInterval],
    ) -> Vec<String> {
        match self {
            Self::AlleleCount => (0..=options.nchrom).map(|n| n.to_string()).collect(),
            Self::AlleleFrequency => allele_frequency::states(),
            Self::IndelSize => indel_size::states(),
            Self::OneBPIndel => one_bp::ALL.map(str::to_owned).to_vec(),
            Self::CpG => cpg::ALL.map(str::to_owned).to_vec(),
            Self::FilterType => options.filterNames.clone(),
            Self::IntervalStratification => {
                interval_stratification::ALL.map(str::to_owned).to_vec()
            }
            Self::TandemRepeat => tandem::ALL.map(str::to_owned).to_vec(),
            Self::CompFeatureInput => comp_feature_input::states(options),
            Self::EvalFeatureInput => eval_feature_input::states(options),
            Self::Contig => contig::states(ranges),
            Self::Filter => filter::ALL.map(str::to_owned).to_vec(),
            Self::JexlExpression => vec!["none".into()],
            Self::Novelty => novelty::ALL.map(str::to_owned).to_vec(),
            Self::Sample => sample::states(&options.samples),
            Self::VariantType => variant_type::states(),
        }
    }
    pub fn getRelevantStates<'a>(
        self,
        loc: &Locus<'a>,
        names: &'a [String],
    ) -> HtsResult<impl Iterator<Item = &'a str>> {
        let fixed = self.fixedStates(loc, names)?;
        let filters = if self == Self::FilterType {
            loc.eval
        } else {
            None
        };
        Ok(fixed
            .into_iter()
            .flatten()
            .chain(filter_type::getRelevantStates(filters)))
    }
    fn fixedStates<'a>(
        self,
        loc: &Locus<'a>,
        names: &'a [String],
    ) -> HtsResult<[Option<&'a str>; 3]> {
        let [first, second] = match self {
            Self::FilterType => [None, None],
            Self::CpG => cpg::getRelevantStates(loc.refBases),
            Self::TandemRepeat => return tandem::getRelevantStates(loc.eval, loc.refBases),
            Self::IntervalStratification => {
                interval_stratification::getRelevantStates(loc.eval, loc.overlapping)
            }
            Self::OneBPIndel => return Ok(one_bp::getRelevantStates(loc.eval)),
            Self::AlleleCount | Self::AlleleFrequency | Self::IndelSize => {
                let Some(vc) = loc.eval else {
                    return Ok([None; 3]);
                };
                let index = match self {
                    Self::AlleleCount => {
                        allele_count::getRelevantStates(vc, names.len() as i32 - 1)?
                    }
                    Self::AlleleFrequency => allele_frequency::getRelevantStates(vc),
                    _ => indel_size::getRelevantStates(vc),
                };
                [index.and_then(|i| names.get(i)).map(String::as_str), None]
            }
            Self::CompFeatureInput => comp_feature_input::getRelevantStates(loc.compName),
            Self::EvalFeatureInput => eval_feature_input::getRelevantStates(loc.evalName),
            Self::Contig => contig::getRelevantStates(loc.eval),
            Self::Filter => filter::getRelevantStates(loc.eval),
            Self::JexlExpression => [Some("none"), None],
            Self::Novelty => novelty::getRelevantStates(loc.known),
            Self::Sample => sample::getRelevantStates(loc.sample),
            Self::VariantType => variant_type::getRelevantStates(loc.eval),
        };
        Ok([first, second, None])
    }
}
