#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    mark_duplicates_scoring_strategy::MarkDuplicatesScoringStrategy,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(crate) const ARGUMENTS: [Spec<'static>; 12] = [
    Spec::new("duplicate-scoring-strategy", "DS", false, false),
    Spec::new("do-not-mark-unmapped-mates", "", true, false),
    Spec::new("duplicate-tagging-policy", "", false, false),
    Spec::new("remove-all-duplicates", "", true, false),
    Spec::new("remove-sequencing-duplicates", "", true, false),
    Spec::new("flow-quality-sum-strategy", "", true, false),
    Spec::new("single-end-reads-end-position-significant", "", true, false),
    Spec::new("flow-end-pos-uncertainty", "", false, false),
    Spec::new("single-end-reads-clipping-is-end", "", true, false),
    Spec::new("flow-skip-start-homopolymers", "", false, false),
    Spec::new("flow-q-is-known-end", "", true, false),
    Spec::new("flowbased", "", true, false),
];
#[derive(Copy, Clone, PartialEq, Eq)]
pub(crate) enum DuplicateTaggingPolicy {
    DontTag,
    OpticalOnly,
    All,
}

pub(crate) struct MarkDuplicatesSparkArgumentCollection {
    pub(crate) duplicatesScoringStrategy: MarkDuplicatesScoringStrategy,
    pub(crate) dontMarkUnmappedMates: bool,
    pub(crate) taggingPolicy: DuplicateTaggingPolicy,
    pub(crate) removeAllDuplicates: bool,
    pub(crate) removeSequencingDuplicates: bool,
}

impl MarkDuplicatesSparkArgumentCollection {
    pub(crate) fn parse(args: &ParsedArguments) -> HtsResult<Self> {
        let strategy = MarkDuplicatesScoringStrategy::valueOf(
            args.get("duplicate-scoring-strategy")
                .unwrap_or("SUM_OF_BASE_QUALITIES"),
        )?;
        let policy=match args.get("duplicate-tagging-policy").unwrap_or("DontTag"){
            "DontTag"=>DuplicateTaggingPolicy::DontTag,
            "OpticalOnly"=>DuplicateTaggingPolicy::OpticalOnly,
            "All"=>DuplicateTaggingPolicy::All,
            raw=>return Err(Failure(1,format!("Argument duplicate-tagging-policy has a bad value: {raw}. '{raw}' is not a valid value for DuplicateTaggingPolicy. Allowed values are Possible values: {{DontTag, OpticalOnly, All}} "))),
        };
        let exclusive = [
            "duplicate-tagging-policy",
            "remove-all-duplicates",
            "remove-sequencing-duplicates",
        ];
        let mut present = exclusive.into_iter().filter(|x| args.has(x));
        if let Some(first) = present.next() {
            let conflicts = present.collect::<Vec<_>>();
            if !conflicts.is_empty() {
                return Err(Failure(
                    1,
                    format!(
                        "Argument '{first}' cannot be used in conjunction with argument(s) {}",
                        conflicts.join(", ")
                    ),
                ));
            }
        }
        if ARGUMENTS[5..].iter().any(|x| args.has(x.name)) {
            return Err(Failure(
                69,
                "Flow-based duplicate marking is unavailable.".into(),
            ));
        }
        Ok(Self {
            duplicatesScoringStrategy: strategy,
            dontMarkUnmappedMates: args.get("do-not-mark-unmapped-mates") == Some("true"),
            taggingPolicy: policy,
            removeAllDuplicates: args.get("remove-all-duplicates") == Some("true"),
            removeSequencingDuplicates: args.get("remove-sequencing-duplicates") == Some("true"),
        })
    }
}
