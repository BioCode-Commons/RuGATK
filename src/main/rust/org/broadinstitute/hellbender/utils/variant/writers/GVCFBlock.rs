//! State and output fields shared by HC GVCF blocks.
use super::{internal, Genotype, HtsResult, VariantContext};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder;

pub(super) struct GVCFBlock {
    pub startingVC: VariantContext,
    pub minGQ: i32,
    pub maxGQ: i32,
    pub end: i32,
    pub DPs: Vec<i32>,
}
impl GVCFBlock {
    pub fn new(startingVC: VariantContext, minGQ: i32, maxGQ: i32) -> HtsResult<Self> {
        let end = startingVC
            .getAttributeAsInt("END", startingVC.getStart())
            .map_err(internal)?;
        let g = super::genotype(&startingVC)?;
        let mut DPs = Vec::new();
        if g.hasDP() {
            DPs.push(g.getDP().max(0));
        }
        Ok(Self {
            startingVC,
            minGQ,
            maxGQ,
            end,
            DPs,
        })
    }
    pub fn withinBounds(&self, GQ: i32) -> bool {
        GQ >= self.minGQ && GQ < self.maxGQ
    }
    pub fn getMinDP(&self) -> i32 {
        *self.DPs.iter().min().expect("nonempty depth list")
    }
    pub fn getMedianDP(&mut self) -> i32 {
        // All depths were clipped to nonnegative Java ints. The median is
        // an exact integer or half-integer; (low + high + 1) / 2 is Math.round.
        let n = self.DPs.len();
        let (left, high, _) = self.DPs.select_nth_unstable(n / 2);
        if n % 2 == 1 {
            *high
        } else {
            let low = *left.iter().max().expect("lower median");
            ((i64::from(low) + i64::from(*high) + 1) / 2) as i32
        }
    }
    pub fn isContiguous(&self, vc: &VariantContext) -> bool {
        vc.getContig() == self.startingVC.getContig()
            && vc.getStart() <= self.end.wrapping_add(1)
            && vc.getEnd() >= self.startingVC.getStart().wrapping_sub(1)
    }
    pub fn toVariantContext(&self, genotype: Genotype) -> HtsResult<VariantContext> {
        let mut vcb = VariantContextBuilder::fromVariant(&self.startingVC);
        vcb.attributes(None)
            .stop(i64::from(self.end))
            .attribute("END", self.end);
        vcb.genotypeList([genotype]);
        vcb.makeOwned().map_err(internal)
    }
}
