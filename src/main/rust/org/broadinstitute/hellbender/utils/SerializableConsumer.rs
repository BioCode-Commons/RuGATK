//! Local invocation of GATK's Consumer. Java object-stream serialization of
//! captured state is outside this interface.
#![allow(non_snake_case)]

pub trait SerializableConsumer<T> {
    fn accept(&mut self, value: T);

    // Use borrowed inputs for Java objects so both calls see the same object.
    fn andThen(mut self, mut after: impl FnMut(T)) -> impl FnMut(T)
    where
        Self: Sized,
        T: Copy,
    {
        move |value| {
            self.accept(value);
            after(value);
        }
    }
}

impl<T, F: FnMut(T)> SerializableConsumer<T> for F {
    #[inline]
    fn accept(&mut self, value: T) {
        self(value)
    }
}
