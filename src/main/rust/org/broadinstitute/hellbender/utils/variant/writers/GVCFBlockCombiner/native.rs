//! GVCF block submission and the range headers shared with sites-only walkers.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, Genotype, VariantContext},
    vcf::{
        VCFFormatHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineType, VCFStandardHeaderLines,
    },
};

#[path = "../GVCFBlock/native.rs"]
mod gvcf_block;
#[path = "../HomRefBlock/native.rs"]
mod hom_ref_block;
use hom_ref_block::HomRefBlock;

pub(crate) fn genotype(vc: &VariantContext) -> HtsResult<&Genotype> {
    vc.getGenotypeByIndex(0)
        .map_err(internal)?
        .map(AsRef::as_ref)
        .ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })
}

#[derive(Default)]
struct State {
    floorBlocks: bool,
    toOutput: Vec<VariantContext>,
    nextAvailable: Option<(String, i32)>,
    sampleName: Option<String>,
    currentBlock: Option<HomRefBlock>,
}

pub struct GVCFBlockCombiner {
    state: State,
    gqPartitions: Vec<(i32, i32)>,
}
impl GVCFBlockCombiner {
    pub(crate) fn parsePartitions(gqPartitions: &[i32]) -> Result<Self, String> {
        let mut ranges = Vec::with_capacity(gqPartitions.len() + 1);
        let mut lastThreshold = 0;
        for &value in gqPartitions {
            if value < 0 {
                return Err("The list of GQ partitions contains a non-positive integer.".to_owned());
            } else if value > 100 {
                return Err(format!("The value {value} in the list of GQ partitions is greater than VCFConstants.MAX_GENOTYPE_QUAL + 1 = 100."));
            } else if value < lastThreshold {
                return Err(format!("The list of GQ partitions is out of order. Previous value is {lastThreshold} but the next is {value}."));
            } else if value == lastThreshold {
                return Err(format!(
                    "The value {value} appears more than once in the list of GQ partitions."
                ));
            }
            ranges.push((lastThreshold, value));
            lastThreshold = value;
        }
        if lastThreshold < 100 {
            ranges.push((lastThreshold, 100))
        }
        Ok(Self {
            state: State::default(),
            gqPartitions: ranges,
        })
    }
    fn rangeToVCFHeaderLine((lower, upper): (i32, i32)) -> HtsResult<VCFHeaderLine> {
        VCFHeaderLine::new(
            format!("GVCFBlock{lower}-{upper}"),
            format!("minGQ={lower}(inclusive),maxGQ={upper}(exclusive)"),
        )
        .map_err(internal)
    }
    pub(crate) fn addRangesToHeader(&self, header: &mut VCFHeader) -> HtsResult<()> {
        header.addMetaDataLine(
            VCFStandardHeaderLines::getInfoLine("END")
                .map_err(internal)?
                .clone(),
        );
        header.addMetaDataLine(
            VCFFormatHeaderLine::new(
                "MIN_DP",
                1,
                VCFHeaderLineType::Integer,
                "Minimum DP observed within the GVCF block",
            )
            .map_err(internal)?,
        );
        for &interval in &self.gqPartitions {
            header.addMetaDataLine(Self::rangeToVCFHeaderLine(interval)?)
        }
        Ok(())
    }
    pub(crate) fn validateForSubmission(&self, vc: &VariantContext) -> HtsResult<()> {
        if !vc.hasGenotypes() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "GVCF assumes that the VariantContext has genotypes",
            ));
        }
        if vc.getNSamples() != 1 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "GVCF assumes that the VariantContext has exactly one genotype but saw {}",
                    vc.getNSamples()
                ),
            ));
        }
        Ok(())
    }
}

impl GVCFBlockCombiner {
    pub fn new(gqPartitions: &[i32], floorBlocks: bool) -> HtsResult<Self> {
        Self::withPartitions(gqPartitions, floorBlocks)
            .map_err(|msg| exception("java.lang.IllegalArgumentException", msg))
    }

    pub(crate) fn withPartitions(gqPartitions: &[i32], floorBlocks: bool) -> Result<Self, String> {
        if gqPartitions.is_empty() {
            return Err("collection must not be null or empty.".into());
        }
        let mut this = Self::parsePartitions(gqPartitions)?;
        this.state.floorBlocks = floorBlocks;
        Ok(this)
    }

    /// Equivalent to a new combiner with exactly the same GQ ranges and
    /// floor-blocks flag. Spark finishes and drains each partition first.
    pub(crate) fn resetForPartition(&mut self) {
        let state = &mut self.state;
        state.toOutput.clear();
        state.currentBlock = None;
        state.nextAvailable = None;
        state.sampleName = None;
    }

    fn genotypeCanBeMergedInCurrentBlock(&self, g: &Genotype) -> bool {
        self.state.currentBlock.as_ref().is_some_and(|current| {
            current.block.withinBounds(g.getGQ().min(99))
                && current.ploidy == g.getPloidy()
                && (current.minPLs.is_none()
                    || !g.hasPL()
                    || current.minPLs.as_deref().map(<[i32]>::len) == g.getPL().map(<[i32]>::len))
        })
    }
    fn createNewBlock(&self, vc: VariantContext, gq: i32, ploidy: i32) -> HtsResult<HomRefBlock> {
        let partition = self.gqPartitions.partition_point(|&(_, upper)| gq >= upper);
        let &(lower, upper) = self
            .gqPartitions
            .get(partition)
            .filter(|(lower, _)| gq >= *lower)
            .ok_or_else(|| {
                exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!("GQ {gq} didn't fit into any partition"),
                )
            })?;
        HomRefBlock::new(vc, lower, upper, ploidy)
    }
    fn completedBlock(&mut self) -> HtsResult<Option<VariantContext>> {
        let state = &mut self.state;
        state
            .currentBlock
            .as_mut()
            .map(|block| {
                block.toVariantContext(state.sampleName.as_deref().unwrap_or(""), state.floorBlocks)
            })
            .transpose()
    }
    fn emitCurrentBlock(&mut self) -> HtsResult<()> {
        if let Some(out) = self.completedBlock()? {
            self.state.toOutput.push(out);
            self.state.currentBlock = None;
        }
        Ok(())
    }

    pub(crate) fn addHomRefSite(&mut self, vc: VariantContext) -> HtsResult<Option<VariantContext>> {
        if let Some((contig, end)) = &self.state.nextAvailable {
            // A deletion suppresses fully covered confidence sites only.
            if vc.getStart() <= *end && vc.getContig() == contig && vc.getEnd() <= *end {
                return Ok(None);
            }
            self.state.nextAvailable = None;
        }
        let g = genotype(&vc)?;
        if self.genotypeCanBeMergedInCurrentBlock(g) {
            let end = vc
                .getAttributeAsInt("END", vc.getStart())
                .map_err(internal)?;
            let block = self.state.currentBlock.as_mut().expect("mergeable block");
            block.add(vc.getStart(), end, g)?;
            Ok(None)
        } else {
            let previous = self.completedBlock()?;
            let gq = if g.hasGQ() { g.getGQ().min(99) } else { 0 };
            let ploidy = g.getPloidy();
            self.state.currentBlock = Some(self.createNewBlock(vc, gq, ploidy)?);
            Ok(previous)
        }
    }

    /// Submit a single-sample call from HC without posterior adjustment.
    pub fn submit(&mut self, vc: VariantContext) -> HtsResult<()> {
        self.submitWithHomRef(vc, Self::addHomRefSite)
    }

    /// Reblocking overrides only addHomRefSite. Preserve the order of sample
    /// validation, non-contiguous flush and allele classification in submit.
    pub(crate) fn submitWithHomRef(
        &mut self,
        vc: VariantContext,
        add: impl FnOnce(&mut Self, VariantContext) -> HtsResult<Option<VariantContext>>,
    ) -> HtsResult<()> {
        self.validateForSubmission(&vc)?;
        if self.state.sampleName.is_none() {
            self.state.sampleName = genotype(&vc)?.getSampleName().map(str::to_owned);
        }
        if self
            .state
            .currentBlock
            .as_ref()
            .is_some_and(|b| !b.block.isContiguous(&vc))
        {
            self.emitCurrentBlock()?;
        }
        let g = genotype(&vc)?;
        let homRef = g.isHomRef()
            || (g.isNoCall()
                && g.hasPL()
                && *g.getPL().and_then(|v| v.first()).ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        "Index 0 out of bounds for length 0",
                    )
                })? == 0);
        if homRef && vc.hasAlternateAllele(&Allele::NON_REF_ALLELE) && vc.isBiallelic() {
            if let Some(completed) = add(self, vc)? {
                self.state.toOutput.push(completed);
            }
        } else {
            self.emitCurrentBlock()?;
            self.state.nextAvailable = Some((vc.getContig().to_owned(), vc.getEnd()));
            self.state.toOutput.push(vc);
        }
        Ok(())
    }
    pub fn hasFinalizedItems(&self) -> bool {
        !self.state.toOutput.is_empty()
    }
    pub(crate) fn drainFinalizedItems(&mut self) -> std::vec::Drain<'_, VariantContext> {
        self.state.toOutput.drain(..)
    }
    pub fn consumeFinalizedItems(&mut self) -> Vec<VariantContext> {
        std::mem::take(&mut self.state.toOutput)
    }
    pub fn signalEndOfInput(&mut self) -> HtsResult<()> {
        self.emitCurrentBlock()
    }
}
