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
    /// Accept both Java int parameters and the existing Rust slice indices.
    pub fn read(
        &mut self,
        cbuf: &mut [u16],
        off: impl TryInto<i32>,
        len: impl TryInto<i32>,
    ) -> io::Result<isize> {
        self.readChecked(Some(cbuf), off, len)
    }

    /// The Java implementation checks the destination only when storing a
    /// character. EOF and failures obtaining the next line take precedence.
    pub fn readChecked(
        &mut self,
        mut cbuf: Option<&mut [u16]>,
        off: impl TryInto<i32>,
        len: impl TryInto<i32>,
    ) -> io::Result<isize> {
        let too_large = || {
            io::Error::new(io::ErrorKind::InvalidInput, "argument outside Java int range")
        };
        let len = len.try_into().map_err(|_| too_large())?;
        if len <= 0 {
            return Ok(if len == 0 { 0 } else { -1 });
        }
        let off = off.try_into().map_err(|_| too_large())?;
        let len = len as usize;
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
            let Some(dest) = cbuf.as_deref_mut() else {
                self.nextChar += 1;
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "java.lang.NullPointerException: Cannot store to char array because \"cbuf\" is null",
                ));
            };
            let index = off.wrapping_add(readSoFar as i32);
            let start = index as usize;
            let copied = n.min(dest.len().saturating_sub(start));
            if copied != 0 {
                dest[start..start + copied]
                    .copy_from_slice(&self.buffer[self.nextChar..self.nextChar + copied]);
                self.nextChar += copied;
                readSoFar += copied;
            }
            if copied != n {
                // Java evaluates buffer.charAt(nextChar++) before castore
                // checks the destination index. Consume the failed char too.
                self.nextChar += 1;
                let index = off.wrapping_add(readSoFar as i32);
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                        dest.len()
                    ),
                ));
            }
        }
        Ok(if readSoFar == 0 {
            -1
        } else {
            readSoFar as isize
        })
    }
    pub fn close(&mut self) {}
}
