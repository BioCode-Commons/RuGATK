//! The Java factory fixes FlagFieldLogic.OR for both factory methods.
#![allow(non_snake_case)]
use crate::{
    canonical_sv_collapser::{BreakpointSummaryStrategy, CanonicalSVCollapser},
    cnv_linkage::CNVLinkage,
    sv_cluster_arguments::SVClusterEngineArgumentsCollection,
    sv_cluster_engine::{ClusteringType, Linkage, SVClusterEngine},
};
pub(crate) fn createCanonical(
    ty: ClusteringType,
    collapser: CanonicalSVCollapser,
    enableCNV: bool,
    params: SVClusterEngineArgumentsCollection,
) -> SVClusterEngine {
    SVClusterEngine::new(ty, collapser, Linkage::Canonical(params, enableCNV))
}
pub(crate) fn createCNVDefragmenter(
    mut collapser: CanonicalSVCollapser,
    paddingFraction: f64,
    minSampleOverlap: f64,
) -> SVClusterEngine {
    collapser.breakpointSummaryStrategy = BreakpointSummaryStrategy::MinMax;
    SVClusterEngine::new(
        ClusteringType::SingleLinkage,
        collapser,
        Linkage::Defragment(CNVLinkage {
            bins: None,
            paddingFraction,
            minSampleOverlap,
        }),
    )
}

pub(crate) fn createBinnedCNVDefragmenter(
    mut collapser: CanonicalSVCollapser,
    paddingFraction: f64,
    minSampleOverlap: f64,
    bins: crate::binned_cnv_linkage::BinnedCNVLinkage,
) -> SVClusterEngine {
    collapser.breakpointSummaryStrategy = BreakpointSummaryStrategy::MinMax;
    SVClusterEngine::new(
        ClusteringType::SingleLinkage,
        collapser,
        Linkage::Defragment(CNVLinkage {
            bins: Some(bins),
            paddingFraction,
            minSampleOverlap,
        }),
    )
}
