//! FlowBasedPairHMM from GATK 4.7. Only every fourth column participates.
//! Store the four active rows, interleaving the zero boundary at the start
//! of each row. The accumulation order matches the padded Java matrix.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    flow_based_haplotype_native::FlowBasedHaplotype,
    flow_based_key_codec::baseArrayToKeySpace,
    flow_based_read_native::FlowBasedRead,
    n2_memory_pairhmm::State,
    pairhmm_model_native::{qualToTransProbs, Transitions},
    qual_quantizer::log10,
};
const FLOW_SIZE: usize = 4;
const INITIAL_CONDITION: f64 = f64::from_bits(2043u64 << 52);
const DEFAULT_INDEL_NO_DATA_FILL: u8 = 40;
const DEFAULT_MATCH_NO_DATA_FILL: u8 = 10;

#[derive(Default)]
pub(crate) struct FlowBasedPairHMM {
    cells: Vec<State>,
    transition: Vec<Transitions>,
}

impl FlowBasedPairHMM {
    fn initializeProbabilities(
        &mut self,
        bases: &[u8],
        readKeyLength: usize,
        order: &[u8],
        penalties: (&[u8], &[u8], &[u8]),
    ) -> HtsResult<()> {
        let insertion = baseArrayToKeySpace(
            bases,
            readKeyLength,
            penalties.0,
            DEFAULT_INDEL_NO_DATA_FILL,
            order,
        )?;
        let deletion = baseArrayToKeySpace(
            bases,
            readKeyLength,
            penalties.1,
            DEFAULT_INDEL_NO_DATA_FILL,
            order,
        )?;
        let gcp = baseArrayToKeySpace(
            bases,
            readKeyLength,
            penalties.2,
            DEFAULT_MATCH_NO_DATA_FILL,
            order,
        )?;
        self.transition.clear();
        for i in 0..readKeyLength {
            self.transition
                .push(qualToTransProbs(insertion[i], deletion[i], gcp[i])?);
        }
        Ok(())
    }

    // Read transitions are shared across all the haplotypes of one sample.
    pub fn computeLog10LikelihoodsFlowBased(
        &mut self,
        haplotypes: &[FlowBasedHaplotype],
        bases: &[u8],
        matrix: &FlowBasedRead,
        order: &[u8],
        penalties: (&[u8], &[u8], &[u8]),
        values: &mut [Vec<f64>],
    ) -> HtsResult<()> {
        let first = matrix.key.iter().position(|&k| k != 0).unwrap_or_default();
        let end = matrix
            .key
            .iter()
            .rposition(|&k| k != 0)
            .map_or(first, |i| i + 1);
        // applyAlignment strips empty leading and trailing flows without
        // spreading probabilities. Preserve the phase shift in getFlowOrder.
        let mut rotated = [0u8; FLOW_SIZE];
        for (i, x) in rotated.iter_mut().enumerate() {
            *x = order[(first + i) % FLOW_SIZE];
        }
        self.initializeProbabilities(
            bases,
            end - first,
            &rotated[..FLOW_SIZE.min(end - first)],
            penalties,
        )?;
        for (h, out) in haplotypes.iter().zip(values) {
            let start = h
                .flowOrderArray
                .iter()
                .position(|&x| x == rotated[0])
                .unwrap_or(0);
            let score = self
                .subComputekeayLikelihoodGivenHaplotypeKeysLog10(start, h, matrix, first, &rotated);
            out.push(score);
        }
        Ok(())
    }

    fn subComputekeayLikelihoodGivenHaplotypeKeysLog10(
        &mut self,
        start: usize,
        h: &FlowBasedHaplotype,
        read: &FlowBasedRead,
        first: usize,
        order: &[u8; FLOW_SIZE],
    ) -> f64 {
        let width = h.key.len().div_ceil(FLOW_SIZE) + 1;
        let cells = &mut self.cells;
        cells.resize(width * FLOW_SIZE, State::default());
        cells.fill(State::default());
        let initial = State {
            deleted: INITIAL_CONDITION / h.key.len() as f64,
            ..State::default()
        };
        let mut sum = 0.;
        for (i, t) in self.transition.iter().enumerate() {
            let phase = (start + i) % FLOW_SIZE;
            let row = (i % FLOW_SIZE) * width;
            let previous = ((i + FLOW_SIZE - 1) % FLOW_SIZE) * width;
            let terminal = i + 1 == self.transition.len();
            let mut left = State::default();
            for (k, j) in (phase..h.key.len()).step_by(FLOW_SIZE).enumerate() {
                let diagonal = if i == 0 {
                    initial
                } else {
                    cells[previous + k + usize::from(phase != 0)]
                };
                let prior = if order[i % FLOW_SIZE] == h.flowOrderArray[j] {
                    read.alignedProb(first + i, h.key[j] as usize)
                        .expect("valid flow column")
                } else {
                    0.
                };
                let dest = &mut cells[row + k + 1];
                left = State {
                    matched: prior
                        * (diagonal.matched * t.matchToMatch
                            + diagonal.inserted * t.indelToMatch
                            + diagonal.deleted * t.indelToMatch),
                    inserted: dest.matched * t.matchToInsertion
                        + dest.inserted * t.insertionToInsertion,
                    deleted: left.matched * t.matchToDeletion + left.deleted * t.deletionToDeletion,
                };
                *dest = left;
                if terminal {
                    sum += left.matched + left.inserted;
                }
            }
        }
        log10(sum) - log10(INITIAL_CONDITION)
    }
}
