//! Single-sample reference bands for HC, including posterior-adjusted calls.
use super::{
    exception, genotype, gvcf_block::GVCFBlock, internal, Genotype, HtsResult, VariantContext,
};
use crate::{failure::Failure, gatk_variant_context_utils_native::calculateGQFromPLs};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypeBuilder, VariantAttribute as Value};

use posterior_probabilities_utils::{parsePosteriorsIntoPhredSpace, PhredPosteriors};

pub(super) struct HomRefBlock {
    pub block: GVCFBlock,
    pub ploidy: i32,
    pub minPLs: Option<Vec<i32>>,
    minPPs: Option<PhredPosteriors>,
    minGQ: i32,
}

impl HomRefBlock {
    pub fn new(vc: VariantContext, lower: i32, upper: i32, defaultPloidy: i32) -> HtsResult<Self> {
        let block = GVCFBlock::new(vc, lower, upper)?;
        let ploidy = block
            .startingVC
            .getMaxPloidy(defaultPloidy)
            .map_err(internal)?;
        let g = genotype(&block.startingVC)?;
        // The block owns its running minima; never mutate a shared genotype.
        let mut minPLs = g.getPL().map(<[i32]>::to_vec);
        let mut minPPs = None;
        updatePosteriors(&mut minPPs, &mut minPLs, true, g)?;
        let minGQ = match getMinPPs(&minPPs, &minPLs).or(minPLs.as_deref()) {
            Some(pls) => calculateGQFromPLs(pls)?,
            None => g.getGQ(),
        };
        Ok(Self {
            block,
            ploidy,
            minPLs,
            minPPs,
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
        if let Some(pps) = getMinPPs(&self.minPPs, &self.minPLs) {
            let values = pps.iter().copied().map(Value::Integer).collect();
            gb.attribute(crate::gatk_vcf_constants::PHRED_SCALED_POSTERIORS_KEY, Value::List(values))
                .map_err(internal)?;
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
        let firstPL = self.minPLs.is_none();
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
        updatePosteriors(&mut self.minPPs, &mut self.minPLs, firstPL, g)?;
        self.minGQ = match getMinPPs(&self.minPPs, &self.minPLs).or(self.minPLs.as_deref()) {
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

fn updatePosteriors(
    minPPs: &mut Option<PhredPosteriors>,
    minPLs: &mut Option<Vec<i32>>,
    firstPL: bool,
    g: &Genotype,
) -> HtsResult<()> {
    let Some(pp) = parsePosteriorsIntoPhredSpace(g)? else {
        return Ok(());
    };
    let Some(previous) = minPPs else {
        // If this read installed minPLs, the PL fallback aliases that array.
        // A later read's fallback has its own storage, even for equal values.
        *minPPs = match pp {
            PhredPosteriors::UsePL => g.getPL().map(|v| {
                if firstPL {
                    PhredPosteriors::UsePL
                } else {
                    PhredPosteriors::Values(v.to_vec())
                }
            }),
            values => Some(values),
        };
        return Ok(());
    };
    let incoming = match &pp {
        PhredPosteriors::UsePL => g.getPL().ok_or_else(|| {
            Failure(3, "java.lang.NullPointerException: Cannot read the array length because \"pps\" is null".into())
        })?,
        PhredPosteriors::Values(values) => values.as_slice(),
    };
    let minima = match previous {
        PhredPosteriors::UsePL => minPLs.as_mut().expect("PP alias requires an existing PL array"),
        PhredPosteriors::Values(values) => values,
    };
    if incoming.len() != minima.len() {
        return Err(exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!(
                "trying to merge different PP array sizes: {} != {}",
                incoming.len(),
                minima.len()
            ),
        ));
    }
    for (value, &posterior) in minima.iter_mut().zip(incoming) {
        *value = (*value).min(posterior);
    }
    Ok(())
}

fn getMinPPs<'a>(
    minPPs: &'a Option<PhredPosteriors>,
    minPLs: &'a Option<Vec<i32>>,
) -> Option<&'a [i32]> {
    match minPPs.as_ref()? {
        PhredPosteriors::UsePL => minPLs.as_deref(),
        PhredPosteriors::Values(values) => Some(values),
    }
}

#[path = "../../../../tools/walkers/variantutils/PosteriorProbabilitiesUtils/phred.rs"]
mod posterior_probabilities_utils;
