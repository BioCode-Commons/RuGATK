//! FORMAT/DP is informative depth after restricting to the site's alleles.
#![allow(non_snake_case)]
use crate::{depth_per_allele_by_sample_native::SampleDepth, failure::HtsResult};
use ruhtsjdk::htsjdk::variant::variantcontext::GenotypeBuilder;

#[derive(Default)]
pub struct DepthPerSampleHC {
    droppedElementLogged: bool,
}

impl DepthPerSampleHC {
    pub fn annotate(
        &mut self,
        input: &SampleDepth<'_, '_>,
        gb: &mut GenotypeBuilder,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        let vc = input.site.vc;
        let Some(lh) = input.likelihoods.filter(|_| input.gt.isCalled()) else {
            if !self.droppedElementLogged {
                warn(&crate::annotation_utils_native::generateMissingDataWarning(
                    vc,
                    input.gt,
                    input.likelihoods.is_some(),
                ));
                self.droppedElementLogged = true;
            }
            return Ok(());
        };
        let depth = if lh.evidenceCount == 0 {
            0
        } else if let Some(depth) = input.depth {
            depth
        } else if let Some(counts) = input.counts(lh)? {
            counts.into_iter().sum()
        } else {
            warn(&input.site.missing("not a strict subset"));
            return Ok(());
        };
        gb.DP(depth);
        Ok(())
    }
}
