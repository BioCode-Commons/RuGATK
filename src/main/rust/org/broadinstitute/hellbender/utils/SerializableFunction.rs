//! Local invocation of GATK's Function. Serialization of a particular
//! function's captured state belongs to its transport.
#![allow(non_snake_case)]

pub trait SerializableFunction<T, R> {
    fn apply(&mut self, input: T) -> R;

    fn compose<V>(mut self, mut before: impl FnMut(V) -> T) -> impl FnMut(V) -> R
    where
        Self: Sized,
    {
        move |input| self.apply(before(input))
    }

    fn andThen<V>(mut self, mut after: impl FnMut(R) -> V) -> impl FnMut(T) -> V
    where
        Self: Sized,
    {
        move |input| after(self.apply(input))
    }
}

impl<T, R, F: FnMut(T) -> R> SerializableFunction<T, R> for F {
    #[inline]
    fn apply(&mut self, input: T) -> R {
        self(input)
    }
}

#[cfg(feature = "jvm-free")]
mod windows {
    use super::SerializableFunction;
    use crate::{
        failure::Failure,
        reference_window_functions::{FixedWindowFunction, IdentityFunction},
        simple_interval::SimpleInterval,
    };
    use ruhtsjdk::htsjdk::samtools::SAMRecord;

    impl SerializableFunction<&SAMRecord, Result<SimpleInterval, Failure>> for IdentityFunction {
        fn apply(&mut self, input: &SAMRecord) -> Result<SimpleInterval, Failure> {
            IdentityFunction::apply(self, input)
        }
    }

    impl SerializableFunction<&SAMRecord, Result<SimpleInterval, Failure>> for FixedWindowFunction {
        fn apply(&mut self, input: &SAMRecord) -> Result<SimpleInterval, Failure> {
            FixedWindowFunction::apply(self, input)
        }
    }
}
