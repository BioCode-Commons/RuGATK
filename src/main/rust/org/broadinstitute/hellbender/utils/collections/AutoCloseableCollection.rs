//! Close a collection in encounter order and retain every close exception.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub(crate) struct AutoCloseableCollection<T> {
    autoCloseables: Vec<T>,
}

impl<T> AutoCloseableCollection<T> {
    pub(crate) fn new(autoCloseables: Vec<T>) -> Self {
        Self { autoCloseables }
    }

    pub(crate) fn size(&self) -> usize {
        self.autoCloseables.len()
    }

    /// Source handles are owned and non-null. Consuming the collection makes
    /// every handle available to close even after one of its predecessors fails.
    pub(crate) fn close(self, mut closeable: impl FnMut(T) -> HtsResult<()>) -> HtsResult<()> {
        if self.size() == 0 {
            return Ok(());
        }
        let mut exception = None;
        for resource in self.autoCloseables {
            if let Err(error) = closeable(resource) {
                let text = exception.get_or_insert_with(|| {
                    String::from("java.lang.RuntimeException: Problem closing AutoCloseable object(s)")
                });
                text.push_str("\n\tSuppressed: ");
                text.push_str(&error.1.replace('\n', "\n\t"));
            }
        }
        match exception {
            Some(message) => Err(Failure(3, message)),
            None => Ok(()),
        }
    }
}
