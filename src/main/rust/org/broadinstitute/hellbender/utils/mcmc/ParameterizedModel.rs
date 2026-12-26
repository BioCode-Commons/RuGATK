//! The builder checks each sampler type against the initial parameter map.
//! Updates occur in the state's insertion order.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    data_collection::DataCollection,
    failure::{Failure, HtsResult},
    parameter_enum::ParameterEnum,
    parameter_sampler::ParameterSampler,
    parameterized_state::ParameterizedState,
};
use rupicard_jdk::java::util::random::Random;
use std::ops::DerefMut;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum UpdateMethod {
    GIBBS,
}

type Update<S, T> = Box<dyn Fn(&mut Random, &mut S, &T) -> HtsResult<()>>;

pub struct GibbsBuilder<V, S, T> {
    state: S,
    dataCollection: T,
    samplerMap: Vec<(V, Update<S, T>)>,
}

fn unsupported(message: &str) -> Failure {
    Failure(
        3,
        format!("java.lang.UnsupportedOperationException: {message}"),
    )
}

impl<V: ParameterEnum, S: DerefMut<Target = ParameterizedState<V>>, T: DataCollection>
    GibbsBuilder<V, S, T>
{
    pub fn new(state: S, dataCollection: T) -> Self {
        Self {
            state,
            dataCollection,
            samplerMap: Vec::new(),
        }
    }

    pub fn addParameterSampler<U: 'static>(
        mut self,
        parameterName: V,
        parameterSampler: impl ParameterSampler<U, V, S, T> + 'static,
    ) -> HtsResult<Self> {
        if self.samplerMap.iter().any(|(key, _)| *key == parameterName) {
            return Err(unsupported(
                "Cannot add more than one sampler per parameter.",
            ));
        }
        self.state.get::<U>(parameterName).map_err(|_| illegalArgument(
            "Cannot add sampler for parameter that returns type different than that specified for parameter in initial state."
        ))?;
        self.samplerMap.push((
            parameterName,
            Box::new(move |rng, state, data| {
                let next = parameterSampler.sample(rng, state, data)?;
                state.update(parameterName, next)
            }),
        ));
        Ok(self)
    }

    pub fn build(mut self) -> HtsResult<ParameterizedModel<V, S, T>> {
        if self.samplerMap.len() != self.state.keySet().count() {
            return Err(unsupported(
                "Each parameter must have a corresponding sampler specified.",
            ));
        }
        // Resolve the sampler for each ordered parameter once at construction.
        self.samplerMap
            .sort_by_key(|(name, _)| self.state.keySet().position(|key| key == *name));
        Ok(ParameterizedModel {
            state: self.state,
            dataCollection: self.dataCollection,
            samplerMap: self.samplerMap,
            updateMethod: UpdateMethod::GIBBS,
        })
    }
}

pub struct ParameterizedModel<V, S, T> {
    state: S,
    dataCollection: T,
    samplerMap: Vec<(V, Update<S, T>)>,
    updateMethod: UpdateMethod,
}

impl<V: ParameterEnum, S: DerefMut<Target = ParameterizedState<V>>, T: DataCollection>
    ParameterizedModel<V, S, T>
{
    pub fn state(&self) -> ParameterizedState<V> {
        self.state.copy()
    }
    pub fn getUpdateMethod(&self) -> UpdateMethod {
        self.updateMethod
    }

    pub fn update(&mut self, rng: &mut Random) -> HtsResult<()> {
        match self.updateMethod {
            UpdateMethod::GIBBS => self.doGibbsUpdate(rng),
        }
    }

    fn doGibbsUpdate(&mut self, rng: &mut Random) -> HtsResult<()> {
        for (_, update) in &self.samplerMap {
            update(rng, &mut self.state, &self.dataCollection)?;
        }
        Ok(())
    }
}
