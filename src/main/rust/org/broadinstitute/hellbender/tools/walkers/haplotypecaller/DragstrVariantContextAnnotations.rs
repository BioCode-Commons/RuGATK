//! INFO header lines and per-call STR annotations.
use crate::{dragstr_params::DragstrParams, failure::HtsResult};

pub const DRAGSTRINFO_KEY: &str = "DRAGstrInfo";
pub const DRAGSTRPARAMS_KEY: &str = "DRAGstrParams";

use crate::{annotation_utils_native::formatDecimals, failure::Failure};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        VariantAttribute, VariantBoxedArray, VariantContext, VariantContextBuilder,
        VariantContextWithBoxedArrays,
    },
    vcf::{VCFHeaderLineType, VCFInfoHeaderLine, VCFMetadataLine},
};

fn error(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}

pub fn vcfHeaderLines() -> HtsResult<Vec<VCFMetadataLine>> {
    Ok(vec![
        VCFInfoHeaderLine::new(
            DRAGSTRINFO_KEY,
            2,
            VCFHeaderLineType::Integer,
            "Indicates the period and repeat count",
        )
        .map_err(error)?
        .into(),
        VCFInfoHeaderLine::new(
            DRAGSTRPARAMS_KEY,
            3,
            VCFHeaderLineType::Float,
            "Parameters used (GOP, GCP, API)",
        )
        .map_err(error)?
        .into(),
    ])
}

fn parameters(params: &DragstrParams, period: i32, repeats: i32) -> HtsResult<[String; 3]> {
    let values = [
        params.gop(period, repeats)?,
        params.gcp(period, repeats)?,
        params.api(period, repeats)?,
    ];
    Ok(values.map(formatDecimals::<1>))
}

/// Preserve the upstream int[] and String[] INFO types for callers that
/// inspect boxed array identity, even though the second header type is Float.
pub fn annotateVariantContextWithDragstrParametersUsed(
    vc: &VariantContext,
    dragstrParams: &DragstrParams,
    period: i32,
    repeats: i32,
) -> HtsResult<VariantContextWithBoxedArrays> {
    let values = parameters(dragstrParams, period, repeats)?;
    let mut builder = VariantContextBuilder::fromVariant(vc);
    builder.attribute(
        DRAGSTRINFO_KEY,
        VariantAttribute::Integers(vec![period, repeats]),
    );
    let context = builder.makeOwned().map_err(error)?;
    context
        .withBoxedArrays([(
            DRAGSTRPARAMS_KEY,
            VariantBoxedArray::strings(values.map(Some)),
        )])
        .map_err(error)
}

/// For immediate VCF serialization only. The ordinary encoder consumes an
/// immutable snapshot of strings, not a Java boxed array view.
pub fn annotateForVCF(
    vc: &VariantContext,
    dragstrParams: &DragstrParams,
    period: i32,
    repeats: i32,
) -> HtsResult<VariantContext> {
    let values = parameters(dragstrParams, period, repeats)?;
    let mut builder = VariantContextBuilder::fromVariant(vc);
    builder.attribute(
        DRAGSTRINFO_KEY,
        VariantAttribute::Integers(vec![period, repeats]),
    );
    builder.attribute(
        DRAGSTRPARAMS_KEY,
        VariantAttribute::List(values.into_iter().map(VariantAttribute::String).collect()),
    );
    builder.makeOwned().map_err(error)
}
