//! An ordered state axis is shared across every interval of one shard.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio::{doubleHash, equalDouble},
    copy_ratio_segment::doubleStreamSum,
    failure::{Failure, HtsResult},
    integer_copy_number_state::IntegerCopyNumberState as State,
};
use std::{fmt, sync::Arc};

#[derive(Clone, Debug)]
pub struct CopyNumberPosteriorDistribution {
    states: Arc<[State]>,
    values: Box<[f64]>,
}
impl CopyNumberPosteriorDistribution {
    const ERROR_TOLERANCE: f64 = 1e-4;
    pub fn new(posterior: std::collections::BTreeMap<State, f64>) -> HtsResult<Self> {
        let (k, v): (Vec<_>, Vec<_>) = posterior.into_iter().unzip();
        Self::fromSorted(k.into(), v.into_boxed_slice())
    }
    pub(crate) fn fromSorted(states: Arc<[State]>, values: Box<[f64]>) -> HtsResult<Self> {
        // Match HashMap encounter order for DoubleStream.sum. In a gcnvkernel
        // table the state numbers are column indices and occupy distinct buckets.
        let exp = commons_math::special::fast_exp_35;
        let sum = if states
            .iter()
            .enumerate()
            .all(|(i, v)| i == v.getCopyNumber() as usize)
        {
            doubleStreamSum(values.iter().copied().map(exp))
        } else {
            let capacity = 16usize.max((states.len() * 4).div_ceil(3).next_power_of_two());
            let mut indices: Vec<_> = (0..states.len()).collect();
            indices.sort_by_key(|&i| {
                let k = states[i].hashCode() as u32;
                ((k ^ (k >> 16)) as usize) & (capacity - 1)
            });
            doubleStreamSum(indices.into_iter().map(|i| exp(values[i])))
        };
        if !((sum - 1.0).abs() < Self::ERROR_TOLERANCE) {
            return Err(illegalArgument("Posterior probabilities for at at least one posterior record do not sum up to one."));
        }
        Ok(Self { states, values })
    }
    pub fn getCopyNumberPosterior(&self, state: State) -> HtsResult<f64> {
        let i = state.getCopyNumber() as usize;
        if self.states.get(i) == Some(&state) {
            return Ok(self.values[i]);
        }
        self.states
            .binary_search(&state)
            .map(|j| self.values[j])
            .map_err(|_| Failure(3, "java.lang.NullPointerException".into()))
    }
    pub fn getIntegerCopyNumberStateList(&self) -> &[State] {
        &self.states
    }
    pub fn hashCode(&self) -> i32 {
        self.states
            .iter()
            .zip(self.values.iter())
            .fold(0_i32, |a, (k, &v)| {
                a.wrapping_add(k.hashCode() ^ doubleHash(v))
            })
    }
    pub fn toString(&self) -> String {
        self.to_string()
    }
}
impl PartialEq for CopyNumberPosteriorDistribution {
    fn eq(&self, x: &Self) -> bool {
        self.states == x.states
            && self
                .values
                .iter()
                .zip(x.values.iter())
                .all(|(&l, &r)| equalDouble(l, r))
    }
}
impl Eq for CopyNumberPosteriorDistribution {}
impl fmt::Display for CopyNumberPosteriorDistribution {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("CopyNumberPosteriorDistribution{copyNumberPosteriorDistribution={")?;
        for (i, (s, &v)) in self.states.iter().zip(self.values.iter()).enumerate() {
            if i != 0 {
                f.write_str(", ")?;
            }
            write!(f, "{s}={}", rupicard_jdk::java::lang::double::toString(v))?;
        }
        f.write_str("}}")
    }
}
