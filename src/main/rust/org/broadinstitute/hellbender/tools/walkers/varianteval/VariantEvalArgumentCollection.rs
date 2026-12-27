use crate::sample_db::{PedigreeValidationType, SampleDB, Trio};
use super::evaluator::Module;
use super::*;
pub(super) const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("eval", "eval", false, true).required().taggable(),
    Spec::new("comparison", "comp", false, true).taggable(),
    Spec::new("dbsnp", "D", false, false).taggable(),
    Spec::new("selectExps", "select", false, true),
    Spec::new("selectNames", "select-name", false, true),
    Spec::new("knownNames", "known-name", false, true),
    Spec::new("pedigree", "ped", false, false),
    Spec::new("pedigreeValidationType", "pedValidationType", false, false),
    Spec::new("mendelian-violation-qual-threshold", "mvq", false, false),
    Spec::new("eval-module", "EV", false, true),
    Spec::new("do-not-use-all-standard-modules", "no-ev", true, false),
    Spec::new("stratification-module", "ST", false, true),
    Spec::new(
        "do-not-use-all-standard-stratifications",
        "no-st",
        true,
        false,
    ),
    Spec::new("require-strict-allele-match", "strict", true, false),
    Spec::new("keep-ac0", "keep-ac0", true, false),
    Spec::new("merge-evals", "merge-evals", true, false),
    Spec::new("sample-ploidy", "ploidy", false, false),
    Spec::new("strat-intervals", "strat-intervals", false, false).taggable(),
    Spec::new("num-samples", "", false, false),
    Spec::new("ignore-variants-starting-outside-interval", "", true, false),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];
pub(super) struct Track<'a> {
    pub path: &'a str,
    pub name: &'a str,
    pub tag: Option<&'a str>,
    pub eval: bool,
    pub known: bool,
}
pub(super) fn tracks<'a>(args: &'a ParsedArguments) -> HtsResult<Vec<Track<'a>>> {
    let mut result = Vec::new();
    for (key, default) in [("eval", "eval"), ("comparison", "comp"), ("dbsnp", "dbsnp")] {
        for (i, path) in args.values(key).iter().enumerate() {
            let tag = args.tags(key).get(i).and_then(Option::as_deref);
            let name = if key == "dbsnp" {
                default
            } else {
                tag.unwrap_or(default)
            };
            let known = key == "dbsnp"
                || (key == "comparison" && args.values("knownNames").iter().any(|n| n == name));
            result.push(Track {
                path,
                name,
                tag,
                eval: key == "eval",
                known,
            });
        }
    }
    Ok(result)
}
#[derive(Clone, Copy)]
pub(super) enum StratifyingScale {
    Linear,
    Logarithmic,
}
pub(super) struct VariantEvalArgumentCollection<'a> {
    pub tracks: Vec<Track<'a>>,
    pub nEval: usize,
    pub nchrom: usize,
    pub filterNames: Vec<String>,
    pub samples: Vec<String>,
    pub trios: Vec<Trio>,
    pub families: family::Families,
    pub mendelianViolationQualThreshold: f64,
    pub jexlExpressions: jexl_expression::JexlExpression,
    pub strata: Vec<strat::Stratifier>,
    pub modules: Vec<Module>,
    pub merge: bool,
    pub strict: bool,
    pub keepAC0: bool,
    pub afScale: StratifyingScale,
}
pub(super) fn missing(name: &str) -> Failure {
    Failure(1,format!("Module {name} could not be found; please check that you have specified the class name correctly"))
}
impl<'a> VariantEvalArgumentCollection<'a> {
    pub fn new(
        args: &ParsedArguments,
        tracks: Vec<Track<'a>>,
        samples: Vec<String>,
        readers: &[VCFFileReader],
        alleleFrequencyQC: bool,
    ) -> HtsResult<Self> {
        let strictness = PedigreeValidationType::parse(args.get("pedigreeValidationType"))?;
        let key = "mendelian-violation-qual-threshold";
        let mendelianViolationQualThreshold = if let Some(raw) = args.get(key) {
            use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
            parseDouble(&JStr::from(raw)).map_err(|_| Failure(1,format!(
                "Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
            )))?
        } else { 50. };
        let db = if args.has("pedigree") {
            SampleDB::createSampleDBFromPedigreeAndDataSources(args.get("pedigree"), &samples, strictness)?
        } else { SampleDB::default() };
        let nEval = tracks.iter().filter(|t| t.eval).count();
        let enabled = |key| args.get(key) == Some("true");
        let read_int = |key, default| -> HtsResult<i32> {
            args.get(key)
                .map(|s| crate::apply_bqsr_unique_arguments::integer(key, s))
                .transpose()
                .map(|n| n.unwrap_or(default))
        };
        let ploidy = read_int("sample-ploidy", 2)?;
        let n = read_int("num-samples", 0)?;
        let jexlExpressions = jexl_expression::JexlExpression::new(
            args.values("selectNames"), args.values("selectExps"),
        )?;
        let (strata, modules, afScale) = if alleleFrequencyQC {
            allele_frequency_qc::AlleleFrequencyQC::variantEvalArgs()
        } else {
            let strata = strat::initializeStratificationObjects(args)?;
            (strata, evaluator::initializeEvaluationObjects(args)?, StratifyingScale::Linear)
        };
        let byFamily = strata.contains(&strat::Stratifier::Family);
        let trios = if byFamily || modules.contains(&Module::MendelianViolationEvaluator) {
            db.getTrios()?
        } else { Vec::new() };
        let families = if byFamily {
            if strata.contains(&strat::Stratifier::Sample) {
                return Err(Failure(1, "Argument ST has a bad value: Variants cannot be stratified by sample and family at the same time".into()));
            }
            if trios.is_empty() {
                return Err(Failure(1, "Argument ST has a bad value: Cannot stratify by family without *.ped file".into()));
            }
            family::getFamilyNamesForEvaluation(&db)
        } else { Vec::new() };
        let filterNames = if strata.contains(&strat::Stratifier::FilterType) {
            filter_type::states(&readers[..nEval])
        } else {
            Vec::new()
        };
        let nchrom = if strata.contains(&strat::Stratifier::AlleleCount) {
            allele_count::chromosomes(
                nEval,
                enabled("merge-evals"),
                if samples.is_empty() {
                    n
                } else {
                    samples.len() as i32
                },
                ploidy,
            )?
        } else {
            0
        };
        Ok(Self {
            tracks,
            nEval,
            nchrom,
            filterNames,
            jexlExpressions,
            samples,
            trios,
            families,
            mendelianViolationQualThreshold,
            strata,
            modules,
            merge: enabled("merge-evals"),
            strict: enabled("require-strict-allele-match"),
            keepAC0: alleleFrequencyQC || enabled("keep-ac0"),
            afScale,
        })
    }
}
