#![allow(non_snake_case)]
use std::borrow::Cow;
pub trait StreamOutput {
    fn getBufferBytes(&self) -> &[u8];
    fn isBufferTruncated(&self) -> bool;
    fn getBufferString(&self) -> Cow<'_, str> {
        String::from_utf8_lossy(self.getBufferBytes())
    }
}
