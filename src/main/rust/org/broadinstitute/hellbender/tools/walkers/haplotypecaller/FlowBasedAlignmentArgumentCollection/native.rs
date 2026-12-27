//! FlowBasedAlignmentArgumentCollection, common to the two flow engines.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    flow_based_argument_collection_native::{integerArg, FlowBasedArgumentCollection},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(crate) struct FlowBasedAlignmentArgumentCollection {
    pub flow: FlowBasedArgumentCollection,
    pub flowOrderCycleLength: i32,
    pub flowLikelihoodParallelThreads: i32,
    pub flowLikelihoodOptimizedComp: bool,
    pub trimToHaplotype: bool,
    pub exactMatching: bool,
    pub reuseReaderMatrix: bool,
}
impl FlowBasedAlignmentArgumentCollection {
    pub fn arguments() -> impl Iterator<Item = Spec<'static>> {
        FlowBasedArgumentCollection::ARGUMENTS
            .into_iter()
            .map(|(s, _)| s)
            .chain([
                Spec::new("flow-likelihood-parallel-threads", "", false, false),
                Spec::new("flow-likelihood-optimized-comp", "", true, false),
                Spec::new("trim-to-haplotype", "", true, false),
                Spec::new("exact-matching", "", true, false),
            ])
    }
    pub fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            flow: FlowBasedArgumentCollection::parse(args)?,
            reuseReaderMatrix: FlowBasedArgumentCollection::ARGUMENTS
                .iter()
                .all(|(spec, _)| args.get(spec.name).is_none()),
            flowOrderCycleLength: integerArg(args, "flow-order-cycle-length", 4)?,
            flowLikelihoodParallelThreads: integerArg(args, "flow-likelihood-parallel-threads", 0)?,
            flowLikelihoodOptimizedComp: args.get("flow-likelihood-optimized-comp") == Some("true"),
            trimToHaplotype: args.get("trim-to-haplotype") != Some("false"),
            exactMatching: args.get("exact-matching") == Some("true"),
        })
    }
}
