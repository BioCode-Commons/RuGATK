//! Single-sample reference bands for ordinary HC (no posterior adjustment).
use super::{
    exception, genotype, gvcf_block::GVCFBlock, internal, Genotype, HtsResult, VariantContext,
};
use crate::{failure::Failure, gatk_variant_context_utils_native::calculateGQFromPLs};
use ruhtsjdk::htsjdk::variant::variantcontext::GenotypeBuilder;

pub(super) struct HomRefBlock {
    pub block: GVCFBlock,
    pub ploidy: i32,
    pub minPLs: Option<Vec<i32>>,
    minGQ: i32,
}

fn checkPosterior(g: &Genotype) -> HtsResult<()> {
    if g.hasExtendedAttribute("PP") {
        return Err(Failure(
            69,
            "HC reference blocks with posterior probabilities require PP aggregation".into(),
        ));
    }
    Ok(())
}

impl HomRefBlock {
    pub fn new(vc: VariantContext, lower: i32, upper: i32, defaultPloidy: i32) -> HtsResult<Self> {
        let block = GVCFBlock::new(vc, lower, upper)?;
        let ploidy = block
            .startingVC
            .getMaxPloidy(defaultPloidy)
            .map_err(internal)?;
        let g = genotype(&block.startingVC)?;
        checkPosterior(g)?;
        // The block owns its running minima; never mutate a shared genotype.
        let minPLs = g.getPL().map(<[i32]>::to_vec);
        let minGQ = match &minPLs {
            Some(pls) => calculateGQFromPLs(pls)?,
            None => g.getGQ(),
        };
        Ok(Self {
            block,
            ploidy,
            minPLs,
            minGQ,
        })
    }
    pub fn createHomRefGenotype(
        &mut self,
        sampleName: &str,
        floorBlocks: bool,
    ) -> HtsResult<Genotype> {
        let alleles = vec![self.block.startingVC.getReference().clone(); self.ploidy as usize];
        let mut gb = GenotypeBuilder::withAlleles(sampleName, alleles);
        if floorBlocks {
            gb.GQ(self.block.minGQ);
        } else {
            if let Some(pls) = &self.minPLs {
                gb.PLFromSlice(pls);
            }
            gb.GQ(self.minGQ);
            if !self.block.DPs.is_empty() {
                gb.attribute("MIN_DP", self.block.getMinDP())
                    .map_err(internal)?;
            }
        }
        if !self.block.DPs.is_empty() {
            gb.DP(self.block.getMedianDP());
        }
        Ok(gb.into_genotype())
    }
    pub fn toVariantContext(
        &mut self,
        sampleName: &str,
        floorBlocks: bool,
    ) -> HtsResult<VariantContext> {
        let g = self.createHomRefGenotype(sampleName, floorBlocks)?;
        self.block.toVariantContext(g)
    }
    pub fn add(&mut self, pos: i32, newEnd: i32, g: &Genotype) -> HtsResult<()> {
        let end = self.block.end;
        let invalid = |msg: String| exception("java.lang.IllegalArgumentException", msg);
        if pos > end.wrapping_add(1) {
            return Err(invalid(format!(
                "adding genotype at pos {pos} isn't contiguous with previous end {end}"
            )));
        }
        if pos < end.wrapping_add(1) {
            return Err(invalid(format!(
                "adding genotype at pos {pos} overlaps previous end {end}"
            )));
        }
        if g.getPloidy() != self.ploidy {
            return Err(invalid(format!(
                "cannot add a genotype with a different ploidy: {} != {}",
                g.getPloidy(),
                self.ploidy
            )));
        }
        if !self.block.withinBounds(g.getGQ().min(99)) {
            return Err(invalid(format!(
                "cannot add a genotype with GQ={} because it's not within bounds [{},{})",
                g.getGQ(),
                self.block.minGQ,
                self.block.maxGQ
            )));
        }
        checkPosterior(g)?;
        if let Some(pls) = g.getPL() {
            if let Some(minima) = self.minPLs.as_mut() {
                if pls.len() != minima.len() {
                    return Err(exception(
                        "org.broadinstitute.hellbender.exceptions.GATKException",
                        format!(
                            "trying to merge different PL array sizes: {} != {}",
                            pls.len(),
                            minima.len()
                        ),
                    ));
                }
                for (v, p) in minima.iter_mut().zip(pls) {
                    *v = (*v).min(*p);
                }
            } else {
                self.minPLs = Some(pls.to_vec());
            }
        }
        self.minGQ = match &self.minPLs {
            Some(pls) => calculateGQFromPLs(pls)?,
            None if self.minGQ == -1 => g.getGQ(),
            None => self.minGQ.min(g.getGQ()),
        };
        self.block.end = newEnd;
        if g.hasDP() {
            self.block.DPs.push(g.getDP().max(0));
        }
        Ok(())
    }
}
