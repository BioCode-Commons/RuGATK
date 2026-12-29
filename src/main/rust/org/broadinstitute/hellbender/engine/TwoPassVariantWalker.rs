//! Ordered callbacks for two complete traversals of the driving variants.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    multiple_pass_variant_walker::MultiplePassVariantWalker,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait TwoPassVariantWalker {
    fn firstPassApply(&mut self, vc: VariantContext, interval: &SimpleInterval) -> HtsResult<()>;
    fn afterFirstPass(&mut self) -> HtsResult<()>;
    fn secondPassApply(&mut self, vc: VariantContext, interval: &SimpleInterval) -> HtsResult<()>;
    fn readFilterSummary(&self) -> String;
}

impl<W: TwoPassVariantWalker> MultiplePassVariantWalker for W {
    fn numberOfPasses(&self) -> i32 {
        2
    }

    fn nthPassApply(
        &mut self,
        variant: VariantContext,
        interval: &SimpleInterval,
        n: i32,
    ) -> HtsResult<()> {
        match n {
            0 => self.firstPassApply(variant, interval),
            1 => self.secondPassApply(variant, interval),
            _ => Err(unexpected(n)),
        }
    }

    fn afterNthPass(&mut self, n: i32) -> HtsResult<()> {
        match n {
            0 => self.afterFirstPass(),
            2.. => Err(unexpected(n)),
            _ => Ok(()),
        }
    }

    fn readFilterSummary(&self) -> String {
        TwoPassVariantWalker::readFilterSummary(self)
    }
}

fn unexpected(n: i32) -> Failure {
    Failure(3, format!(
        "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: This two-pass walker should never reach (zero-indexed) pass {n}"
    ))
}
