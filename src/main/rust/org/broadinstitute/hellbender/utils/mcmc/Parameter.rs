//! A named parameter. A state may hold values of several concrete types.
#![allow(non_snake_case)]
use crate::parameter_enum::ParameterEnum;
use std::{any::Any, rc::Rc};

#[derive(Clone)]
pub struct Parameter<T: ParameterEnum> {
    name: T,
    value: Rc<dyn Any>,
}

impl<T: ParameterEnum> Parameter<T> {
    pub fn new<U: 'static>(name: T, value: U) -> Self {
        Self {
            name,
            value: Rc::new(value),
        }
    }
    pub fn getName(&self) -> T {
        self.name
    }
    pub fn getValue(&self) -> &dyn Any {
        self.value.as_ref()
    }
}
