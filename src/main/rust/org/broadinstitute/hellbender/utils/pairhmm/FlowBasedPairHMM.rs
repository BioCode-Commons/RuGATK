//! GATK FlowBasedPairHMM. A gap moves by one complete cycle of four flows.
#![allow(non_snake_case)]

use super::{
    jdk_math::JdkMath,
    model::{ProbabilityTable, Transitions},
    Log10Math,
};
use crate::{
    flow_based_haplotype::FlowBasedHaplotype,
    flow_based_key_codec::baseArrayToKeySpace,
    flow_based_read::FlowBasedRead,
    reference_types::{Failure, HtsResult},
};
use jni::{JNIEnv, JavaVM};

pub const FLOW_SIZE: usize = 4;
const PAD: usize = FLOW_SIZE + 1;
const DEFAULT_INDEL_NO_DATA_FILL: u8 = 40;
const DEFAULT_MATCH_NO_DATA_FILL: u8 = 10;
// LoglessPairHMM.INITIAL_CONDITION is exactly 2^1020.
const INITIAL_CONDITION: f64 = f64::from_bits(2043_u64 << 52);

#[derive(Clone, Copy, Default)]
struct Cell {
    matched: f64,
    inserted: f64,
    deleted: f64,
}

pub struct FlowBasedPairHMM<'vm> {
    math: Log10Math<'vm>,
    table: ProbabilityTable,
    initialLog10: f64,
    maxReadLength: i32,
    maxHaplotypeLength: i32,
    stride: usize,
    previousHaplotypeLength: Option<usize>,
    transition: Vec<Transitions>,
    prior: Vec<f64>,
    matrix: Vec<Cell>,
    mLogLikelihoodArray: Option<Vec<f64>>,
}

impl<'vm> FlowBasedPairHMM<'vm> {
    pub fn new(vm: &'vm JavaVM) -> HtsResult<Self> {
        let math = Log10Math::new(JdkMath::new(vm)?);
        let initialLog10 = math.ops.log10(INITIAL_CONDITION);
        let table = ProbabilityTable::new(&math);
        math.ops.check().map_err(|e| Failure(3, e.into()))?;
        Ok(Self {
            math,
            table,
            initialLog10,
            maxReadLength: 0,
            maxHaplotypeLength: 0,
            stride: 0,
            previousHaplotypeLength: None,
            transition: Vec::new(),
            prior: Vec::new(),
            matrix: Vec::new(),
            mLogLikelihoodArray: None,
        })
    }

    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        if haplotypeMaxLength <= 0 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: haplotypeMaxLength must be > 0 but got {haplotypeMaxLength}"
            )));
        }
        let padded = |n: i32| {
            let size = n.wrapping_add(PAD as i32);
            usize::try_from(size)
                .map_err(|_| Failure(3, format!("java.lang.NegativeArraySizeException: {size}")))
        };
        let rows = padded(readMaxLength)?;
        let stride = padded(haplotypeMaxLength)?;
        let cells = rows
            .checked_mul(stride)
            .ok_or_else(|| Failure(3, "java.lang.OutOfMemoryError: Java heap space".into()))?;
        self.maxReadLength = readMaxLength;
        self.maxHaplotypeLength = haplotypeMaxLength;
        self.stride = stride;
        self.previousHaplotypeLength = None;
        self.transition.clear();
        self.prior = vec![0.0; cells];
        self.matrix = vec![Cell::default(); cells];
        Ok(())
    }

    pub fn getLogLikelihoodArray(&self) -> Option<&[f64]> {
        self.mLogLikelihoodArray.as_deref()
    }

    pub fn findMaxReadLengthFlow(reads: &[FlowBasedRead]) -> i32 {
        reads
            .iter()
            .map(|r| r.getKey().len() as i32)
            .max()
            .unwrap_or(0)
    }

    fn findMaxAlleleLengthFlow(alleles: &[FlowBasedHaplotype]) -> i32 {
        alleles
            .iter()
            .map(FlowBasedHaplotype::getKeyLength)
            .max()
            .unwrap_or(0)
    }

    /// Return [allele][read]. The inherited flat result is instead read-major.
    pub fn computeLog10LikelihoodsFlowBased(
        &mut self,
        env: &mut JNIEnv,
        processedReads: &[FlowBasedRead],
        processedHaplotypes: &[FlowBasedHaplotype],
    ) -> HtsResult<Vec<Vec<f64>>> {
        if processedReads.is_empty() {
            return Ok(vec![Vec::new(); processedHaplotypes.len()]);
        }
        let readMaxLength = Self::findMaxReadLengthFlow(processedReads);
        let haplotypeMaxLength = Self::findMaxAlleleLengthFlow(processedHaplotypes);
        if self.stride == 0
            || readMaxLength > self.maxReadLength
            || haplotypeMaxLength > self.maxHaplotypeLength
        {
            self.initialize(readMaxLength, haplotypeMaxLength)?;
        }
        let readCount = processedReads.len();
        let alleleCount = processedHaplotypes.len();
        self.mLogLikelihoodArray = Some(vec![0.0; readCount * alleleCount]);
        let mut logLikelihoods: Vec<_> = (0..alleleCount)
            .map(|_| Vec::with_capacity(readCount))
            .collect();
        for (r, read) in processedReads.iter().enumerate() {
            let ins = read.getReadInsQuals();
            let del = read.getReadDelQuals();
            let gcp = read.getOverallGCP();
            let (ins, del, gcp) = env.with_local_frame(16, |env| -> HtsResult<_> {
                let bases = read.getBases(env)?;
                let order = read.getFlowOrderString(env)?;
                let mut convert = |qualities: Option<&[u8]>, default| {
                    let scores = qualities.ok_or_else(|| Failure(3,
                        "java.lang.NullPointerException: Cannot read the array length because \"baseSpacedArrayToConvert\" is null".into()
                    ))?;
                    baseArrayToKeySpace(env, &bases, read.getKeyLength(), scores, default, &order)
                };
                Ok((
                    convert(ins, DEFAULT_INDEL_NO_DATA_FILL)?,
                    convert(del, DEFAULT_INDEL_NO_DATA_FILL)?,
                    convert(gcp, DEFAULT_MATCH_NO_DATA_FILL)?,
                ))
            })?;
            for (a, allele) in processedHaplotypes.iter().enumerate() {
                let flowOrder = allele.getFlowOrderArray();
                let readOrder = read.getFlowOrderArray();
                let mut startingPoint = 0;
                if !flowOrder.is_empty() {
                    let first = readOrder.first().ok_or_else(|| Failure(3,
                        "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into()
                    ))?;
                    startingPoint = flowOrder.iter().position(|x| x == first).unwrap_or(0);
                }
                let lk = self.subComputekeayLikelihoodGivenHaplotypeKeysLog10(
                    startingPoint,
                    allele,
                    read,
                    &ins,
                    &del,
                    &gcp,
                )?;
                logLikelihoods[a].push(lk);
                if let Some(flat) = &mut self.mLogLikelihoodArray {
                    flat[r * alleleCount + a] = lk;
                }
            }
        }
        Ok(logLikelihoods)
    }

    fn initializeProbabilities(&mut self, ins: &[u8], del: &[u8], gcp: &[u8]) -> HtsResult<()> {
        self.transition.clear();
        for i in 0..ins.len() {
            self.transition
                .push(self.table.qualToTransProbs(ins[i], del[i], gcp[i])?);
        }
        Ok(())
    }

    fn initializePriors(
        &mut self,
        allele: &FlowBasedHaplotype,
        read: &FlowBasedRead,
    ) -> HtsResult<()> {
        let readOrder = read.getFlowOrderArray();
        let haplotypeOrder = allele.getFlowOrderArray();
        for (i, _) in read.getKey().iter().enumerate() {
            let row = (i + PAD) * self.stride + PAD;
            for (j, &run) in allele.getKey().iter().enumerate() {
                self.prior[row + j] = if haplotypeOrder[j] == readOrder[i] {
                    read.getProb(i as i32, run)?
                } else {
                    0.0
                };
            }
        }
        Ok(())
    }

    fn subComputekeayLikelihoodGivenHaplotypeKeysLog10(
        &mut self,
        hapStartIndex: usize,
        allele: &FlowBasedHaplotype,
        read: &FlowBasedRead,
        insertionGOP: &[u8],
        deletionGOP: &[u8],
        overallGCP: &[u8],
    ) -> HtsResult<f64> {
        let n = allele.getKey().len();
        let width = n + PAD;
        let endI = read.getKey().len() + FLOW_SIZE;
        let stride = self.stride;
        let end = endI * stride;
        // Only the final row is cleared. Other cells retain their values
        // between calls, including the padding addressed by a four-flow gap.
        for cell in &mut self.matrix[end + 1..end + width] {
            cell.matched = 0.0;
            cell.inserted = 0.0;
        }
        if self.previousHaplotypeLength != Some(n) {
            let initial = INITIAL_CONDITION / n as f64;
            for j in 0..width {
                for i in 0..PAD {
                    self.matrix[i * stride + j].deleted = initial;
                }
            }
            self.previousHaplotypeLength = Some(n);
        }
        // The original passes isFirstHaplotype = true for every allele.
        self.initializeProbabilities(insertionGOP, deletionGOP, overallGCP)?;
        self.initializePriors(allele, read)?;
        for i in PAD..=endI {
            // Java's transition row 1 stores the first flow's probabilities.
            let t = &self.transition[i - PAD];
            let start = ((hapStartIndex + i) % FLOW_SIZE) + FLOW_SIZE;
            for j in (start..width).step_by(FLOW_SIZE) {
                let index = i * stride + j;
                let diagonal = self.matrix[index - stride - 1];
                let above = self.matrix[index - FLOW_SIZE * stride];
                let left = self.matrix[index - FLOW_SIZE];
                self.matrix[index] = Cell {
                    matched: self.prior[index]
                        * (diagonal.matched * t.stay_matched
                            + diagonal.inserted * t.gap_close
                            + diagonal.deleted * t.gap_close),
                    inserted: above.matched * t.insertion_open + above.inserted * t.gap_extend,
                    deleted: left.matched * t.deletion_open + left.deleted * t.gap_extend,
                };
            }
        }
        let mut sum = 0.0;
        for cell in &self.matrix[end + 1..end + width] {
            sum += cell.matched + cell.inserted;
        }
        let result = self.math.ops.log10(sum) - self.initialLog10;
        self.math.ops.check().map_err(|e| Failure(3, e.into()))?;
        Ok(result)
    }
}
