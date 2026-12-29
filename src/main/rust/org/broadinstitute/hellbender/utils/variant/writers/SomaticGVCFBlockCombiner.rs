//! Somatic reference blocks use scaled, half-open TLOD ranges.
use super::{
    exception, genotype, gvcf_block::GVCFBlock, internal, tlod_block::lod, BlockCombiner,
    HtsResult, State, TLODBlock, VariantContext,
};
use rupicard_jdk::java::util::formatter::DoubleFormat;

pub type SomaticGVCFBlockCombiner = BlockCombiner<TLODBlock>;

#[derive(Clone, Copy)]
pub struct LodScale {
    precision: i32,
    pub(super) multiplier: f64,
}
impl LodScale {
    pub(super) fn new(precision: i32) -> Self {
        Self {
            precision,
            multiplier: 10.0_f64.powf(f64::from(precision)),
        }
    }
    pub(super) fn bin(self, value: f64) -> i32 {
        (value * self.multiplier).floor() as i32
    }
}

fn invalid(message: impl Into<String>) -> crate::failure::Failure {
    exception("java.lang.IllegalArgumentException", message.into())
}

fn decimal(value: f64) -> String {
    DoubleFormat::parse("%f")
        .and_then(|f| f.format(value))
        .expect("static %f format")
}

impl SomaticGVCFBlockCombiner {
    pub fn new(partitions: &[f64], _defaultPloidy: i32) -> HtsResult<Self> {
        let (gqPartitions, precision) = Self::parsePartitions(partitions)?;
        Ok(Self {
            state: State::new(false),
            gqPartitions,
            parameters: LodScale::new(precision),
        })
    }
    pub fn withPartitionPrecision(
        partitions: &[f64],
        defaultPloidy: i32,
        precision: i32,
    ) -> HtsResult<Self> {
        // The Java super-constructor builds the ranges with inferred precision.
        // The explicit override applies to subsequent lookups, not to the ranges.
        let mut result = Self::new(partitions, defaultPloidy)?;
        result.parameters = LodScale::new(precision);
        Ok(result)
    }
    pub fn partitionPrecision(&self) -> i32 {
        self.parameters.precision
    }
    pub(crate) fn scale(&self) -> f64 {
        self.parameters.multiplier
    }
    pub fn convertLODtoInt(value: f64, precision: i32) -> i32 {
        LodScale::new(precision).bin(value)
    }
    fn calculatePartitionPrecision(partitions: &[f64]) -> HtsResult<i32> {
        let mut smallestDelta = f64::INFINITY;
        let mut lastLOD = f64::NEG_INFINITY;
        for &value in partitions {
            if value == lastLOD {
                return Err(invalid(format!(
                    "The value {} appears more than once in the list of TLOD partitions.",
                    decimal(value)
                )));
            }
            if !(value > lastLOD) {
                return Err(invalid(format!("The list of TLOD partitions is out of order. Previous value is {} but the next is {}.", decimal(lastLOD), decimal(value))));
            }
            smallestDelta = smallestDelta.min(value - lastLOD);
            lastLOD = value;
        }
        Ok((-smallestDelta.log10()).ceil() as i32)
    }
    fn parsePartitions(partitions: &[f64]) -> HtsResult<(Vec<(i32, i32)>, i32)> {
        let precision = Self::calculatePartitionPrecision(partitions)?;
        if partitions.is_empty() {
            return Err(invalid(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        let mut ranges = Vec::with_capacity(partitions.len() + 1);
        let mut last = i32::MIN;
        for &value in partitions {
            let threshold = Self::convertLODtoInt(value, precision);
            // Guava TreeRangeMap.put ignores an empty range.
            if last < threshold {
                ranges.push((last, threshold));
            }
            last = threshold;
        }
        if last < i32::MAX {
            ranges.push((last, i32::MAX));
        }
        Ok((ranges, precision))
    }
    fn genotypeCanBeMergedInCurrentBlock(&self, bin: i32) -> bool {
        self.state
            .currentBlock
            .as_ref()
            .is_some_and(|current| current.block.withinBounds(bin))
    }
    fn createNewBlock(&self, vc: VariantContext, value: f64, bin: i32) -> HtsResult<TLODBlock> {
        let index = self
            .gqPartitions
            .partition_point(|&(_, upper)| bin >= upper);
        let Some(&(lower, upper)) = self.gqPartitions.get(index) else {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!(
                    "LOD for genotype {} from {} didn't fit into any partition",
                    genotype(&vc)?.toString(),
                    vc.toString().map_err(internal)?
                ),
            ));
        };
        TLODBlock::fromBlock(
            GVCFBlock::new(vc, lower, upper)?,
            self.parameters,
            Some(value),
        )
    }
    pub(super) fn addHomRefSite(
        &mut self,
        vc: VariantContext,
    ) -> HtsResult<Option<VariantContext>> {
        if self.state.coveredByDeletion(&vc) {
            return Ok(None);
        }
        let g = genotype(&vc)?;
        let value = lod(g)?;
        let bin = self.parameters.bin(value);
        if self.genotypeCanBeMergedInCurrentBlock(bin) {
            let end = vc
                .getAttributeAsInt("END", vc.getStart())
                .map_err(internal)?;
            let current = self
                .state
                .currentBlock
                .as_mut()
                .expect("mergeable TLOD block");
            current.addParsed(vc.getStart(), end, g, Some(value))?;
            Ok(None)
        } else {
            let previous = self.completedBlock()?;
            self.state.currentBlock = Some(self.createNewBlock(vc, value, bin)?);
            Ok(previous)
        }
    }
}
