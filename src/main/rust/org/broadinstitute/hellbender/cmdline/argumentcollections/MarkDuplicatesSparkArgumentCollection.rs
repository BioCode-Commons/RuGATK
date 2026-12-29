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
    pub(crate) flow: FlowArguments,
    pub(crate) duplicatesScoringStrategy: MarkDuplicatesScoringStrategy,
    pub(crate) dontMarkUnmappedMates: bool,
    pub(crate) taggingPolicy: DuplicateTaggingPolicy,
    pub(crate) removeAllDuplicates: bool,
    pub(crate) removeSequencingDuplicates: bool,
}

impl MarkDuplicatesSparkArgumentCollection {
    pub(crate) fn parse(args: &ParsedArguments, announceMode: bool) -> HtsResult<Self> {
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
        Ok(Self {
            flow: FlowArguments::parse(args, announceMode)?,
            duplicatesScoringStrategy: strategy,
            dontMarkUnmappedMates: args.get("do-not-mark-unmapped-mates") == Some("true"),
            taggingPolicy: policy,
            removeAllDuplicates: args.get("remove-all-duplicates") == Some("true"),
            removeSequencingDuplicates: args.get("remove-sequencing-duplicates") == Some("true"),
        })
    }
}

pub(crate) struct FlowArguments {
    pub(crate) qualitySum: bool,
    pub(crate) significantEnd: bool,
    pub(crate) uncertainty: i32,
    pub(crate) clipped: bool,
    pub(crate) skip: i32,
    pub(crate) qKnown: bool,
}

impl FlowArguments {
    const fn getFlowModeArgValues() -> [(&'static str, &'static str); 4] {
        [
            ("single-end-reads-end-position-significant", "true"),
            ("single-end-reads-clipping-is-end", "true"),
            ("flow-end-pos-uncertainty", "1"),
            ("flow-skip-start-homopolymers", "0"),
        ]
    }

    fn parse(args: &ParsedArguments, announceMode: bool) -> HtsResult<Self> {
        use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
        let integer = |name: &str, raw: &str| -> HtsResult<i32> {
            // Avoid constructing a UTF-16 string for the two preset literals.
            match raw {
                "0" => Ok(0),
                "1" => Ok(1),
                _ => parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                    "Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
                ))),
            }
        };
        let number = |name: &str| args.get(name).map_or(Ok(0), |raw| integer(name, raw));
        let mut fields = Self {
            qualitySum: args.get("flow-quality-sum-strategy") == Some("true"),
            significantEnd: args.get("single-end-reads-end-position-significant") == Some("true"),
            uncertainty: number("flow-end-pos-uncertainty")?,
            clipped: args.get("single-end-reads-clipping-is-end") == Some("true"),
            skip: number("flow-skip-start-homopolymers")?,
            qKnown: args.get("flow-q-is-known-end") == Some("true"),
        };
        if args.get("flowbased") == Some("true") {
            crate::mode_argument_utils::setArgValues(
                args, &ARGUMENTS, &Self::getFlowModeArgValues(), announceMode.then_some("flowbased"),
                |name, value| {
                    match name {
                        "single-end-reads-end-position-significant" => fields.significantEnd = value == "true",
                        "single-end-reads-clipping-is-end" => fields.clipped = value == "true",
                        "flow-end-pos-uncertainty" => fields.uncertainty = integer(name, value)?,
                        "flow-skip-start-homopolymers" => fields.skip = integer(name, value)?,
                        _ => return Err(Failure(3, format!("Unexpected flow mode argument: {name}"))),
                    }
                    Ok(())
                },
            )?;
        }
        Ok(fields)
    }

    pub(crate) fn isFlowEnabled(&self) -> bool {
        self.qualitySum || self.significantEnd || self.clipped || self.skip != 0
    }
}
