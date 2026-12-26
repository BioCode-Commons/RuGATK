//! VQSR training information, detached from the full input variant.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

#[derive(Default)]
pub(crate) struct VariantDatum {
    pub annotations: Vec<f64>,
    pub isNull: Vec<bool>,
    pub isKnown: bool,
    pub isAggregate: bool,
    pub lod: f64,
    pub atTruthSite: bool,
    pub atTrainingSite: bool,
    pub atAntiTrainingSite: bool,
    pub isTransition: bool,
    pub isSNP: bool,
    pub failingSTDThreshold: bool,
    pub prior: f64,
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub worstAnnotation: Option<usize>,
    pub worstValue: f64,
    pub alleles: Option<[Allele; 2]>,
}
