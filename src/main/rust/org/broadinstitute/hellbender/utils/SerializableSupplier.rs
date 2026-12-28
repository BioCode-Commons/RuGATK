//! Local Supplier calls are evaluated each time, including stateful factories.
pub trait SerializableSupplier<T> {
    fn get(&mut self) -> T;
}

impl<T, F: FnMut() -> T> SerializableSupplier<T> for F {
    #[inline]
    fn get(&mut self) -> T {
        self()
    }
}
