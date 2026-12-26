//! A conditional draw from one parameter of a parameterized model.
use crate::{data_collection::DataCollection, failure::HtsResult, parameter_enum::ParameterEnum};
use rupicard_jdk::java::util::random::Random;

pub trait ParameterSampler<U, V: ParameterEnum, S, T: DataCollection> {
    fn sample(&self, rng: &mut Random, state: &S, data: &T) -> HtsResult<U>;
}
