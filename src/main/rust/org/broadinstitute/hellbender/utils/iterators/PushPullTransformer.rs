//! Push / pull contract. Samplers borrow the caller's RNG, deterministic transforms use ().
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::util::random::Random;

pub(crate) fn submittedItems<I>(items: Option<I>) -> HtsResult<I> {
    items.ok_or_else(|| {
        Failure(
            3,
            "java.lang.IllegalArgumentException: submitted items must not be null".into(),
        )
    })
}

/// By default a transformer yields the same type that it consumes. A
/// transformer borrowing its inputs may still produce owned output items.
pub trait PushPullTransformer<T, Context = Random, Input = T> {
    fn submit(&mut self, item: Input, context: &mut Context) -> HtsResult<()>;
    fn hasFinalizedItems(&self) -> bool;
    fn signalEndOfInput(&mut self) -> HtsResult<()>;
    fn consumeFinalizedItems(&mut self) -> Vec<T>;

    /// The collection overload preserves the effects of every successful submission
    /// preceding an error, including the caller's random stream position.
    fn submitAll(
        &mut self,
        items: Option<impl IntoIterator<Item = Input>>,
        context: &mut Context,
    ) -> HtsResult<()>
    where
        Self: Sized,
    {
        for item in submittedItems(items)? {
            self.submit(item, context)?;
        }
        Ok(())
    }
}
