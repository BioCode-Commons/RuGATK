//! Linear-space probabilities for the LOGLESS_CACHING PairHMM.
#![allow(non_snake_case)]
use super::{model::ProbabilityTable, Log10Math, Qualities};
use crate::reference_types::{Failure, HtsResult};

const INITIAL_CONDITION: f64 = f64::from_bits(2043u64 << 52); // 2^1020, exactly representable.
const TRISTATE_CORRECTION: f64 = 3.0;

#[derive(Default, Clone, Copy)]
struct Cell {
    matched: f64,
    inserted: f64,
    deleted: f64,
}

pub struct LoglessPairHMM<'vm> {
    math: Log10Math<'vm>,
    initialLog10: f64,
    table: ProbabilityTable,
}

impl<'vm> LoglessPairHMM<'vm> {
    pub(crate) fn new(math: Log10Math<'vm>) -> HtsResult<Self> {
        let initialLog10 = math.ops.log10(INITIAL_CONDITION);
        let table = ProbabilityTable::new(&math);
        math.ops.check().map_err(|m| Failure(3, m.into()))?;
        Ok(Self {
            math,
            initialLog10,
            table,
        })
    }

    /// PairHMM.computeLog10Likelihoods in 4.7.0.0 passes a constant true
    /// recacheReadValues for every allele. Thus column zero starts every
    /// comparison, and only the preceding row must survive the update.
    pub(crate) fn scorer(
        &self,
    ) -> impl FnMut(&[u8], &[u8], Qualities<'_>) -> HtsResult<f64> + use<'_, 'vm> {
        let mut row = Vec::new();
        move |hap, read, q| self.subComputeReadLikelihoodGivenHaplotypeLog10(hap, read, q, &mut row)
    }

    fn subComputeReadLikelihoodGivenHaplotypeLog10(
        &self,
        haplotype: &[u8],
        read: &[u8],
        q: Qualities<'_>,
        row: &mut Vec<Cell>,
    ) -> HtsResult<f64> {
        if haplotype.is_empty() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: haplotypeMaxLength must be > 0 but got 0"
                    .into(),
            ));
        }
        if [q.base, q.insertion, q.deletion, q.gap_continuation]
            .iter()
            .any(|s| s.len() != read.len())
        {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: quality array length differs from read length"
                    .into(),
            ));
        }
        row.clear();
        row.resize(
            haplotype.len() + 1,
            Cell {
                deleted: INITIAL_CONDITION / haplotype.len() as f64,
                ..Cell::default()
            },
        );
        for (i, &x) in read.iter().enumerate() {
            let t = self.table.qualToTransProbs(
                q.insertion[i],
                q.deletion[i],
                q.gap_continuation[i],
            )?;
            let error = self.table.qualToErrorProb(q.base[i])?;
            let mut diagonal = row[0];
            row[0] = Cell::default();
            for (j, &y) in haplotype.iter().enumerate() {
                let prior = if x == y || x == b'N' || y == b'N' {
                    1.0 - error
                } else {
                    error / TRISTATE_CORRECTION
                };
                let above = row[j + 1];
                let left = row[j];
                row[j + 1] = Cell {
                    matched: prior
                        * (diagonal.matched * t.stay_matched
                            + diagonal.inserted * t.gap_close
                            + diagonal.deleted * t.gap_close),
                    inserted: above.matched * t.insertion_open + above.inserted * t.gap_extend,
                    deleted: left.matched * t.deletion_open + left.deleted * t.gap_extend,
                };
                diagonal = above;
            }
        }
        let mut sum = 0.0;
        for cell in &row[1..] {
            sum += cell.matched + cell.inserted;
        }
        let value = self.math.ops.log10(sum) - self.initialLog10;
        self.math.ops.check().map_err(|m| Failure(3, m.into()))?;
        if value <= 0.0 {
            Ok(value)
        } else {
            Err(Failure(3,format!("java.lang.IllegalStateException: PairHMM Log Probability cannot be greater than 0: haplotype: {}, read: {}, result: {:.6}, PairHMM: LoglessPairHMM",String::from_utf8_lossy(haplotype),String::from_utf8_lossy(read),value)))
        }
    }
}
