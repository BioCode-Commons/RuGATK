//! TLOD bounds and the summary of a contiguous somatic reference block.
use super::somatic_gvcf_block_combiner::LodScale;
use super::{
    exception, genotype, gvcf_block::GVCFBlock, internal, Genotype, HtsResult, ReferenceBlock,
    SomaticGVCFBlockCombiner, VariantContext,
};
use crate::gatk_vcf_constants::{MIN_DP_FORMAT_KEY, TUMOR_LOG_10_ODDS_KEY};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypeBuilder, VariantAttribute};
use rupicard_jdk::java::lang::{double, j_str::JStr};

pub struct TLODBlock {
    pub(super) block: GVCFBlock,
    minBlockLOD: f64,
    scale: LodScale,
}

pub(super) fn lod(g: &Genotype) -> HtsResult<f64> {
    let raw = match g.getExtendedAttribute(TUMOR_LOG_10_ODDS_KEY) {
        Some(VariantAttribute::String(value)) => value,
        Some(VariantAttribute::Double(value)) => return Ok(value),
        None | Some(VariantAttribute::Null) => return Err(exception(
            "java.lang.NullPointerException",
            "Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)\" is null"
        )),
        Some(value) => value.to_string(),
    };
    double::parseDouble(&JStr::from(raw.as_str()))
        .map_err(|e| crate::failure::Failure(3, e.to_string()))
}

impl TLODBlock {
    pub fn new(
        startingVC: VariantContext,
        lower: i32,
        upper: i32,
        partitionPrecision: i32,
    ) -> HtsResult<Self> {
        let block = GVCFBlock::new(startingVC, lower, upper)?;
        let g = genotype(&block.startingVC)?;
        let initial = if g.hasExtendedAttribute(TUMOR_LOG_10_ODDS_KEY) {
            Some(lod(g)?)
        } else {
            None
        };
        Self::fromBlock(block, LodScale::new(partitionPrecision), initial)
    }

    pub(super) fn fromBlock(
        block: GVCFBlock,
        scale: LodScale,
        initial: Option<f64>,
    ) -> HtsResult<Self> {
        let mut result = Self {
            block,
            minBlockLOD: f64::INFINITY,
            scale,
        };
        if let Some(value) = initial {
            result.setMinBlockLod(value)?;
        }
        Ok(result)
    }
    fn convertLODtoInt(&self, value: f64) -> i32 {
        self.scale.bin(value)
    }
    fn convertIntToLOD(&self, value: i32) -> f64 {
        f64::from(value) / self.scale.multiplier
    }
    pub fn getMinBlockLOD(&self) -> f64 {
        self.minBlockLOD
    }
    pub fn getLODLowerBound(&self) -> f64 {
        self.convertIntToLOD(self.block.minGQ)
    }
    pub fn getLODUpperBound(&self) -> f64 {
        self.convertIntToLOD(self.block.maxGQ)
    }
    pub fn withinBounds(&self, value: f64) -> bool {
        self.block.withinBounds(self.convertLODtoInt(value))
    }
    pub fn createHomRefGenotype(
        &mut self,
        sampleName: &str,
        _floorBlock: bool,
    ) -> HtsResult<Genotype> {
        let alleles = vec![self.block.startingVC.getReference().clone(); 2];
        let mut gb = GenotypeBuilder::withAlleles(sampleName, alleles);
        gb.attribute(TUMOR_LOG_10_ODDS_KEY, self.minBlockLOD)
            .map_err(internal)?;
        if !self.block.DPs.is_empty() {
            gb.DP(self.block.getMedianDP());
            gb.attribute(MIN_DP_FORMAT_KEY, self.block.getMinDP())
                .map_err(internal)?;
        }
        Ok(gb.into_genotype())
    }
    pub fn add(&mut self, pos: i32, newEnd: i32, g: &Genotype) -> HtsResult<()> {
        self.addParsed(pos, newEnd, g, None)
    }
    pub(super) fn addParsed(
        &mut self,
        pos: i32,
        newEnd: i32,
        g: &Genotype,
        parsed: Option<f64>,
    ) -> HtsResult<()> {
        let end = self.block.end;
        if pos != end.wrapping_add(1) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("adding genotype at pos {pos} isn't contiguous with previous end {end}"),
            ));
        }
        self.setMinBlockLod(match parsed {
            Some(value) => value,
            None => lod(g)?,
        })?;
        self.block.end = newEnd;
        if g.hasDP() {
            self.block.DPs.push(g.getDP().max(0));
        }
        Ok(())
    }
    fn setMinBlockLod(&mut self, value: f64) -> HtsResult<()> {
        if !self.withinBounds(value) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "cannot add a genotype with LOD={} because it's not within bounds [{},{})",
                    double::toString(value),
                    double::toString(self.getLODLowerBound()),
                    double::toString(self.getLODUpperBound())
                ),
            ));
        }
        if self.minBlockLOD == f64::INFINITY || value < self.minBlockLOD {
            self.minBlockLOD = value;
        }
        Ok(())
    }
    pub fn toString(&self) -> String {
        format!(
            "TLODBlock{{minLOD={}, maxLOD={}}}",
            double::toString(self.getLODLowerBound()),
            double::toString(self.getLODUpperBound())
        )
    }
}

impl ReferenceBlock for TLODBlock {
    type Parameters = LodScale;
    fn isContiguous(&self, vc: &VariantContext) -> bool {
        self.block.isContiguous(vc)
    }
    fn toVariantContext(&mut self, name: &str, floor: bool) -> HtsResult<VariantContext> {
        let genotype = self.createHomRefGenotype(name, floor)?;
        self.block.toVariantContext(genotype)
    }
    fn addSite(
        c: &mut SomaticGVCFBlockCombiner,
        vc: VariantContext,
    ) -> HtsResult<Option<VariantContext>> {
        c.addHomRefSite(vc)
    }
}
