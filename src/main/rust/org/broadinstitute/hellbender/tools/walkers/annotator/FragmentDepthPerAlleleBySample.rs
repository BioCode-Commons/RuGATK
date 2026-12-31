//! VCF FORMAT header key for FragmentDepthPerAlleleBySample.
use crate::gatk_vcf_constants::FRAGMENT_ALLELE_DEPTHS;

pub(crate) const NAME: &str = "FragmentDepthPerAlleleBySample";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[FRAGMENT_ALLELE_DEPTHS]
}

/// Use the same allele subset, reference tie break and threshold as FORMAT/AD.
/// Each likelihood column here is one fragment, even when it has two reads.
pub(crate) fn annotate(
    sample: &crate::depth_per_allele_by_sample_native::SampleDepth<'_, '_>,
    gb: &mut ruhtsjdk::htsjdk::variant::variantcontext::GenotypeBuilder,
) -> crate::failure::HtsResult<()> {
    use crate::{
        copy_number_argument_validation_utils::illegalArgument,
        variant_walker_base_native::internal,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute;
    if !sample.gt.isCalled() {
        return Ok(());
    }
    let Some(lh) = sample.likelihoods else {
        return Ok(());
    };
    let counts = sample
        .counts(lh)?
        .ok_or_else(|| illegalArgument(sample.site.missing("not a  subset")))?;
    gb.attribute(FRAGMENT_ALLELE_DEPTHS, VariantAttribute::Integers(counts))
        .map_err(internal)?;
    Ok(())
}
