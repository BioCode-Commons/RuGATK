//! Predicate calls in local execution. Boolean combinations preserve the
//! short-circuit order of java.util.function.Predicate.
pub trait SerializablePredicate<T> {
    fn test(&mut self, value: T) -> bool;

    fn and(mut self, mut other: impl FnMut(T) -> bool) -> impl FnMut(T) -> bool
    where
        Self: Sized,
        T: Copy,
    {
        move |value| self.test(value) && other(value)
    }

    fn or(mut self, mut other: impl FnMut(T) -> bool) -> impl FnMut(T) -> bool
    where
        Self: Sized,
        T: Copy,
    {
        move |value| self.test(value) || other(value)
    }

    fn negate(mut self) -> impl FnMut(T) -> bool
    where
        Self: Sized,
    {
        move |value| !self.test(value)
    }
}

impl<T, P: FnMut(T) -> bool> SerializablePredicate<T> for P {
    #[inline]
    fn test(&mut self, value: T) -> bool {
        self(value)
    }
}
