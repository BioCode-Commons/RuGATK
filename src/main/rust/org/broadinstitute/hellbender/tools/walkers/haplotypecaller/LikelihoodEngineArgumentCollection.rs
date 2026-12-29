//! Native binding of LikelihoodEngineArgumentCollection, including the
//! nested PairHMM and PDPairHMM argument collections. Path arguments stay
//! on ParsedArguments until an engine actually consumes them.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::{doubleArg, integerArg, non_nullable},
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(crate) const ENGINES: &[&str] = &["PairHMM", "FlowBased", "FlowBasedHMM"];

pub(crate) fn check_enum(
    args: &ParsedArguments<'_>,
    key: &str,
    class: &str,
    allowed: &[&str],
) -> HtsResult<()> {
    if let Some(v) = args
        .get(key)
        .filter(|s| *s != "null" && !allowed.contains(s))
    {
        return Err(Failure(1, format!("Argument {key} has a bad value: {v}. '{v}' is not a valid value for {class}. Allowed values are Possible values: {{{}}} ", allowed.join(", "))));
    }
    Ok(())
}

pub(crate) struct LikelihoodEngineArgumentCollection {
    pub(crate) gcpHMM: i8,
    pub(crate) pcrErrorModel: Option<PCRErrorModel>,
    pub(crate) minUsableIndelScoreToUse: i8,
    pub(crate) flatDeletionPenalty: i8,
    pub(crate) flatInsertionPenalty: i8,
}

impl LikelihoodEngineArgumentCollection {
    pub(crate) const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("likelihood-calculation-engine", "", false, false),
        Spec::new("base-quality-score-threshold", "", false, false),
        Spec::new("pair-hmm-gap-continuation-penalty", "", false, false),
        Spec::new("phred-scaled-global-read-mismapping-rate", "", false, false),
        Spec::new("pair-hmm-implementation", "pairHMM", false, false),
        Spec::new("native-pair-hmm-threads", "", false, false),
        Spec::new("native-pair-hmm-use-double-precision", "", true, false),
        Spec::new(
            "dragen-pd-pair-hmm-implementation",
            "pdPpairHMM",
            false,
            false,
        ),
        Spec::new("native-dragen-pd-pair-avx-level", "", false, false),
        Spec::new("native-dragen-pd-pair-hmm-threads", "", false, false),
        Spec::new("native-dragen-pd-pair-memory-limit", "", false, false),
        Spec::new("native-dragen-pd-pair-open-mp-settings", "", false, false),
        Spec::new("pair-hmm-results-file", "", false, false).taggable(),
        Spec::new("pcr-indel-model", "", false, false),
        Spec::new("disable-cap-base-qualities-to-map-quality", "", true, false),
        Spec::new("disable-symmetric-hmm-normalizing", "", true, false),
        Spec::new(
            "enable-dynamic-read-disqualification-for-genotyping",
            "",
            true,
            false,
        ),
        Spec::new("dynamic-read-disqualification-threshold", "", false, false),
        Spec::new(
            "expected-mismatch-rate-for-read-disqualification",
            "",
            false,
            false,
        ),
        Spec::new("dragstr-het-hom-ratio", "", false, false),
        Spec::new("dragstr-params-path", "", false, false).taggable(),
        Spec::new("dont-use-dragstr-pair-hmm-scores", "", true, false),
        Spec::new("flow-hmm-engine-min-indel-adjust", "", false, false),
        Spec::new("flow-hmm-engine-flat-deletion-penatly", "", false, false),
        Spec::new("flow-hmm-engine-flat-insertion-penatly", "", false, false),
    ];

    pub(crate) fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let check =
            |key: &str, class: &str, allowed: &[&str]| check_enum(args, key, class, allowed);
        if let Some(raw) = args.get("base-quality-score-threshold") {
            if raw == "null" {
                return Err(non_nullable("base-quality-score-threshold"));
            }
            integerArg(args, "base-quality-score-threshold", 18)
                .ok().and_then(|n| i8::try_from(n).ok())
                .ok_or_else(|| Failure(1, format!("Argument base-quality-score-threshold has a bad value: {raw}. Failure constructing 'Byte' from the string '{raw}'.")))?;
        }
        check("likelihood-calculation-engine", "Implementation", ENGINES)?;
        let gcpHMM = integerArg(args, "pair-hmm-gap-continuation-penalty", 10)? as i8;
        integerArg(args, "phred-scaled-global-read-mismapping-rate", 45)?;
        check(
            "pair-hmm-implementation",
            "Implementation",
            &[
                "EXACT",
                "ORIGINAL",
                "LOGLESS_CACHING",
                "AVX_LOGLESS_CACHING",
                "AVX_LOGLESS_CACHING_OMP",
                "FASTEST_AVAILABLE",
            ],
        )?;
        integerArg(args, "native-pair-hmm-threads", 4)?;
        check(
            "dragen-pd-pair-hmm-implementation",
            "Implementation",
            &[
                "LOGLESS_CACHING",
                "AVX_LOGLESS_CACHING",
                "FASTEST_AVAILABLE",
            ],
        )?;
        integerArg(args, "native-dragen-pd-pair-hmm-threads", 8)?;
        check(
            "native-dragen-pd-pair-avx-level",
            "AVXLevel",
            &["FASTEST_AVAILABLE", "SCALAR", "AVX2", "AVX512"],
        )?;
        integerArg(args, "native-dragen-pd-pair-memory-limit", 1024)?;
        check(
            "native-dragen-pd-pair-open-mp-settings",
            "OpenMPSetting",
            &["FASTEST_AVAILABLE", "ENABLE", "DISABLE"],
        )?;
        check(
            "pcr-indel-model",
            "PCRErrorModel",
            &["NONE", "HOSTILE", "AGGRESSIVE", "CONSERVATIVE"],
        )?;
        let pcrErrorModel = match args.get("pcr-indel-model") {
            Some("NONE") => Some(PCRErrorModel::NONE),
            Some("HOSTILE") => Some(PCRErrorModel::HOSTILE),
            Some("AGGRESSIVE") => Some(PCRErrorModel::AGGRESSIVE),
            Some("null") => None,
            _ => Some(PCRErrorModel::CONSERVATIVE),
        };
        doubleArg(
            args,
            "expected-mismatch-rate-for-read-disqualification",
            0.02,
        )?;
        doubleArg(args, "dynamic-read-disqualification-threshold", 1.0)?;
        integerArg(args, "dragstr-het-hom-ratio", 2)?;
        let minUsableIndelScoreToUse =
            integerArg(args, "flow-hmm-engine-min-indel-adjust", 6)? as i8;
        let flatDeletionPenalty =
            integerArg(args, "flow-hmm-engine-flat-deletion-penatly", 45)? as i8;
        let flatInsertionPenalty =
            integerArg(args, "flow-hmm-engine-flat-insertion-penatly", 45)? as i8;
        Ok(Self {
            gcpHMM,
            pcrErrorModel,
            minUsableIndelScoreToUse,
            flatDeletionPenalty,
            flatInsertionPenalty,
        })
    }
}
