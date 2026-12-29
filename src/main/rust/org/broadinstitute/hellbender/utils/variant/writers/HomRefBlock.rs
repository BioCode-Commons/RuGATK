//! Single-sample reference bands, including phred-scaled posterior annotations.
use super::{
    exception, genotype, gvcf_block::GVCFBlock, internal, Genotype, HtsResult, VariantContext,
};
use crate::{
    gatk_variant_context_utils_native::calculateGQFromPLs,
    gatk_vcf_constants::PHRED_SCALED_POSTERIORS_KEY,
    posterior_probabilities_utils_native::parsePosteriorsIntoPhredSpace,
};
use ruhtsjdk::htsjdk::variant::variantcontext::GenotypeBuilder;
use std::borrow::Cow;

enum PosteriorMinima {
    Absent,
    SharedWithPL,
    Separate(Vec<i32>),
}

pub struct HomRefBlock {
    pub(super) block: GVCFBlock,
    pub(super) ploidy: i32,
    pub(super) minPLs: Option<Vec<i32>>,
    minPPs: PosteriorMinima,
    minGQ: i32,
}

impl super::ReferenceBlock for HomRefBlock {
    type Parameters = ();
    fn isContiguous(&self, vc: &VariantContext) -> bool {
        self.block.isContiguous(vc)
    }
    fn toVariantContext(&mut self, name: &str, floor: bool) -> HtsResult<VariantContext> {
        HomRefBlock::toVariantContext(self, name, floor)
    }
    fn addSite(
        c: &mut super::GVCFBlockCombiner,
        vc: VariantContext,
    ) -> HtsResult<Option<VariantContext>> {
        c.addHomRefSite(vc)
    }
}

fn posteriors(g: &Genotype) -> HtsResult<Option<Option<Cow<'_, [i32]>>>> {
    g.withExtendedAttribute(PHRED_SCALED_POSTERIORS_KEY, |value| {
        value
            .map(|pp| parsePosteriorsIntoPhredSpace(g, pp))
            .transpose()
    })
}

fn updateMinima(name: &str, minima: &mut [i32], values: &[i32]) -> HtsResult<()> {
    if values.len() != minima.len() {
        return Err(exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!(
                "trying to merge different {name} array sizes: {} != {}",
                values.len(),
                minima.len()
            ),
        ));
    }
    for (v, p) in minima.iter_mut().zip(values) {
        *v = (*v).min(*p);
    }
    Ok(())
}

impl HomRefBlock {
    pub fn new(vc: VariantContext, lower: i32, upper: i32, defaultPloidy: i32) -> HtsResult<Self> {
        let block = GVCFBlock::new(vc, lower, upper)?;
        if upper > 100 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "upperGQBound must be <= 100",
            ));
        }
        if lower > upper {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("bad lowerGQBound {lower} as it's >= upperGQBound {upper}"),
            ));
        }
        let ploidy = block
            .startingVC
            .getMaxPloidy(defaultPloidy)
            .map_err(internal)?;
        let g = genotype(&block.startingVC)?;
        let minPLs = g.getPL().map(<[i32]>::to_vec);
        let minPPs = match posteriors(g)?.flatten() {
            None => PosteriorMinima::Absent,
            Some(Cow::Borrowed(_)) => PosteriorMinima::SharedWithPL,
            Some(Cow::Owned(pp)) => PosteriorMinima::Separate(pp),
        };
        let mut result = Self {
            minGQ: g.getGQ(),
            block,
            ploidy,
            minPLs,
            minPPs,
        };
        if let Some(v) = result.getMinPPs().or_else(|| result.getMinPLs()) {
            result.minGQ = calculateGQFromPLs(v)?;
        }
        Ok(result)
    }
    pub fn getMinPLs(&self) -> Option<&[i32]> {
        self.minPLs.as_deref()
    }
    pub fn getMinPPs(&self) -> Option<&[i32]> {
        match &self.minPPs {
            PosteriorMinima::Absent => None,
            PosteriorMinima::SharedWithPL => self.getMinPLs(),
            PosteriorMinima::Separate(v) => Some(v),
        }
    }
    pub fn getPloidy(&self) -> i32 {
        self.ploidy
    }
    pub fn getMinGQ(&self) -> i32 {
        self.minGQ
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
        if let Some(pps) = self.getMinPPs() {
            gb.attribute(PHRED_SCALED_POSTERIORS_KEY, pps.to_vec())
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
                updateMinima("PL", minima, pls)?;
            } else {
                self.minPLs = Some(pls.to_vec());
            }
        }
        if let Some(pp) = posteriors(g)? {
            match (&mut self.minPPs, pp) {
                (slot @ PosteriorMinima::Absent, Some(Cow::Borrowed(_))) if firstPL => {
                    *slot = PosteriorMinima::SharedWithPL;
                }
                (slot @ PosteriorMinima::Absent, Some(values)) => {
                    *slot = PosteriorMinima::Separate(values.into_owned());
                }
                (PosteriorMinima::Absent, None) => {}
                (PosteriorMinima::Separate(minima), Some(values)) => {
                    updateMinima("PP", minima, &values)?;
                }
                (PosteriorMinima::SharedWithPL, Some(values)) => {
                    updateMinima("PP", self.minPLs.as_mut().expect("shared with PL"), &values)?;
                }
                (_, None) => {
                    return Err(exception(
                        "java.lang.NullPointerException",
                        "Cannot read the array length because \"pps\" is null",
                    ))
                }
            }
        }
        self.minGQ = match self.getMinPPs().or_else(|| self.getMinPLs()) {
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
