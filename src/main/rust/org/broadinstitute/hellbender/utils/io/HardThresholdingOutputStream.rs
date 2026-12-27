//! Write the bytes up to the threshold, including a partial final block.
#![allow(non_snake_case)]
pub struct HardThresholdingOutputStream {
    limit: usize,
    buffer: Vec<u8>,
    exceeded: bool,
}
impl HardThresholdingOutputStream {
    pub fn new(limit: usize) -> Self {
        Self {
            limit,
            buffer: Vec::with_capacity(limit),
            exceeded: false,
        }
    }
    pub fn write(&mut self, bytes: &[u8]) {
        let remaining = self.limit - self.buffer.len();
        self.buffer
            .extend_from_slice(&bytes[..remaining.min(bytes.len())]);
        self.exceeded |= bytes.len() > remaining;
    }
    pub fn isThresholdExceeded(&self) -> bool {
        self.exceeded
    }
    pub fn intoBytes(self) -> Vec<u8> {
        self.buffer
    }
}
