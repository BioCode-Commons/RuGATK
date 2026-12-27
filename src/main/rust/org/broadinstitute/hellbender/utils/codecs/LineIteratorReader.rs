//! UTF-16 Reader over a line iterator, including the newline after its
//! final line. Closing the adapter never closes its borrowed source.
#![allow(non_snake_case)]
use std::io;

pub struct LineIteratorReader<'a, I> {
    lineIterator: &'a mut I,
    buffer: Vec<u16>,
    nextChar: usize,
}
impl<'a, I: Iterator<Item = io::Result<String>>> LineIteratorReader<'a, I> {
    pub fn new(source: &'a mut I) -> Self {
        Self {
            lineIterator: source,
            buffer: Vec::new(),
            nextChar: 0,
        }
    }
    pub fn read(&mut self, cbuf: &mut [u16], off: usize, len: usize) -> io::Result<isize> {
        if len == 0 {
            return Ok(0);
        }
        let mut readSoFar = 0;
        while readSoFar < len {
            if self.nextChar == self.buffer.len() {
                let Some(line) = self.lineIterator.next() else {
                    break;
                };
                let line = line?;
                self.buffer.clear();
                self.nextChar = 0;
                self.buffer.extend(line.encode_utf16());
                self.buffer.push(u16::from(b'\n'));
            }
            let n = (len - readSoFar).min(self.buffer.len() - self.nextChar);
            if off > cbuf.len() || readSoFar + n > cbuf.len() - off {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Requested character range exceeds buffer",
                ));
            }
            cbuf[off + readSoFar..off + readSoFar + n]
                .copy_from_slice(&self.buffer[self.nextChar..self.nextChar + n]);
            self.nextChar += n;
            readSoFar += n;
        }
        Ok(if readSoFar == 0 {
            -1
        } else {
            readSoFar as isize
        })
    }
    pub fn close(&mut self) {}
}
