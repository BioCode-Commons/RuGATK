//! Small ordered parameter maps. Copying shares the immutable parameter
//! values while replacing a parameter is local to the modified state.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult,
    parameter::Parameter, parameter_enum::ParameterEnum,
};

#[derive(Clone)]
pub struct ParameterizedState<T: ParameterEnum> {
    parameterMap: Vec<Parameter<T>>,
}

impl<T: ParameterEnum> ParameterizedState<T> {
    pub fn new(parameters: Vec<Parameter<T>>) -> HtsResult<Self> {
        if parameters.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: List of parameters cannot be empty.",
            ));
        }
        for (i, entry) in parameters.iter().enumerate() {
            if parameters[..i]
                .iter()
                .any(|other| other.getName() == entry.getName())
            {
                return Err(illegalArgument(
                    "List of parameters may not contain duplicates.",
                ));
            }
        }
        if parameters.len() != T::values().len()
            || parameters
                .iter()
                .any(|p| !T::values().contains(&p.getName()))
        {
            return Err(illegalArgument(
                "List of parameters does not contain all parameters specified by ParameterEnum.",
            ));
        }
        Ok(Self {
            parameterMap: parameters,
        })
    }

    pub fn keySet(&self) -> impl Iterator<Item = T> + '_ {
        self.parameterMap.iter().map(Parameter::getName)
    }
    pub fn values(&self) -> &[Parameter<T>] {
        &self.parameterMap
    }

    pub fn get<U: 'static>(&self, key: T) -> HtsResult<&U> {
        self.parameterMap
            .iter()
            .find(|p| p.getName() == key)
            .and_then(|p| p.getValue().downcast_ref::<U>())
            .ok_or_else(|| {
                illegalArgument(
                    "Type of parameter specified in getter does not match pre-existing type.",
                )
            })
    }

    pub fn update<U: 'static>(&mut self, name: T, value: U) -> HtsResult<()> {
        let old = self
            .parameterMap
            .iter_mut()
            .find(|p| p.getName() == name && p.getValue().is::<U>())
            .ok_or_else(|| {
                illegalArgument(
                    "Cannot update parameter value with type different from that of current value.",
                )
            })?;
        *old = Parameter::new(name, value);
        Ok(())
    }

    pub fn copy(&self) -> Self {
        self.clone()
    }
}
