//! Annotation.java. The base marker itself is excluded from annotation
//! groups. Barclay registers each subinterface by its simple class name.
#![allow(non_snake_case)]
#[path = "StandardAnnotation.rs"]
mod standard;
#[path = "StandardHCAnnotation.rs"]
mod standard_hc;
#[path = "StandardMutectAnnotation.rs"]
mod standard_mutect;
#[path = "flow/StandardFlowBasedAnnotation.rs"]
mod standard_flow;
#[path = "JumboInfoAnnotation.rs"]
mod jumbo_info;
#[path = "JumboGenotypeAnnotation.rs"]
mod jumbo_genotype;

pub(crate) use standard::StandardAnnotation;
pub(crate) use standard_flow::StandardFlowBasedAnnotation;
pub(crate) use standard_hc::StandardHCAnnotation;
pub(crate) use standard_mutect::StandardMutectAnnotation;
pub(crate) use jumbo_info::JumboInfoAnnotation;
pub(crate) use jumbo_genotype::JumboGenotypeAnnotation;

pub(crate) trait Annotation {
    const NAME: &'static str;

    fn isMember(interfaces: &[&str]) -> bool {
        interfaces.contains(&Self::NAME)
    }
}
