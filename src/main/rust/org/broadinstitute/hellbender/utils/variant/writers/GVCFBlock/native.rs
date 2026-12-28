//! State and output fields shared by HC GVCF blocks.
use super::{internal, Genotype, HtsResult, VariantContext};
use ruhtsjdk::htsjdk::{samtools::util::CoordMath, variant::variantcontext::VariantContextBuilder};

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
        crate::math_utils_native::roundedIntegerMedian(&mut self.DPs)
    }
    pub fn isContiguous(&self, vc: &VariantContext) -> bool {
        // Locatable.withinDistanceOf(this, 1) expands this block with Java
        // int arithmetic. CoordMath keeps the endpoint tests even on wrap.
        vc.getContig() == self.startingVC.getContig()
            && CoordMath::overlaps(
                vc.getStart(),
                vc.getEnd(),
                self.startingVC.getStart().wrapping_sub(1),
                self.end.wrapping_add(1),
            )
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
