//! Binary records with physical byte offsets measured before each record.
#![allow(non_snake_case)]
use std::io::{self, Write};

pub(crate) trait BinaryRecordWriter {
    fn writeRecord(&self, output: &mut impl Write) -> io::Result<()>;
}

struct ByteCounterOutputStream<W> {
    out: W,
    count: u64,
}
impl<W: Write> Write for ByteCounterOutputStream<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let n = self.out.write(bytes)?;
        self.count += n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

pub(crate) struct BinaryTableWriter<W> {
    dataOut: ByteCounterOutputStream<W>,
    counter: u64,
}
impl<W: Write> BinaryTableWriter<W> {
    pub(crate) fn new(out: W) -> Self {
        Self { dataOut: ByteCounterOutputStream { out, count: 0 }, counter: 0 }
    }

    pub(crate) fn offset(&self) -> u64 {
        self.dataOut.count
    }

    pub(crate) fn write(&mut self, record: &impl BinaryRecordWriter) -> io::Result<()> {
        record.writeRecord(&mut self.dataOut)?;
        self.counter += 1;
        Ok(())
    }

    pub(crate) fn numberOfRecords(&self) -> u64 {
        self.counter
    }

    pub(crate) fn flush(&mut self) -> io::Result<()> {
        self.dataOut.flush()
    }
}
