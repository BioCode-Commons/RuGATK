//! SAM text records retain Hadoop TextInputFormat's physical split boundaries.
//! Disq 0.3.8 uses this reader for SAM even when --use-nio is requested.
//! Parsing the returned text belongs to RuHTSJDK's SAMLineParser.
use std::io::{self, BufRead};

pub(super) struct SamTextPartitions<R> {
    input: R,
    position: u64,
    split: u64,
    count: usize,
}

impl<R: BufRead> SamTextPartitions<R> {
    pub(super) fn new(input: R, split: u64, count: usize) -> Self {
        assert!(split > 0 && count > 0);
        Self { input, position: 0, split, count }
    }

    /// Hadoop's preceding split reads the record starting exactly at its end;
    /// the following split discards that first line. CRLF is one delimiter.
    pub(super) fn next_line(&mut self) -> io::Result<Option<(usize, String)>> {
        let start = self.position;
        let mut line = Vec::new();
        let mut found = false;
        loop {
            let bytes = self.input.fill_buf()?;
            if bytes.is_empty() {
                break;
            }
            if let Some(end) = bytes.iter().position(|byte| matches!(byte, b'\n' | b'\r')) {
                line.extend_from_slice(&bytes[..end]);
                let carriage_return = bytes[end] == b'\r';
                self.input.consume(end + 1);
                self.position += (end + 1) as u64;
                if carriage_return && self.input.fill_buf()?.first() == Some(&b'\n') {
                    self.input.consume(1);
                    self.position += 1;
                }
                found = true;
                break;
            }
            line.extend_from_slice(bytes);
            let length = bytes.len();
            self.input.consume(length);
            self.position += length as u64;
            found = true;
        }
        if !found {
            return Ok(None);
        }
        let partition = ((start.saturating_sub(1) / self.split) as usize).min(self.count - 1);
        let line = String::from_utf8(line).map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        Ok(Some((partition, line)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, Cursor};

    fn read(input: &[u8], split: u64, count: usize, buffer: usize) -> Vec<(usize, String)> {
        let mut lines = SamTextPartitions::new(BufReader::with_capacity(buffer, Cursor::new(input)), split, count);
        let mut result = Vec::new();
        while let Some(line) = lines.next_line().unwrap() {
            result.push(line);
        }
        result
    }

    #[test]
    fn line_at_exact_split_end_belongs_to_preceding_partition() {
        let lines = read(b"abc\ndef\nghi\njkl\n", 4, 4, 2);
        assert_eq!(lines, vec![(0, "abc".into()), (0, "def".into()), (1, "ghi".into()), (2, "jkl".into())]);
    }

    #[test]
    fn crossing_lines_are_not_split_or_duplicated() {
        let lines = read(b"@CO\tlong-header\nread-a\nread-b", 5, 6, 3);
        assert_eq!(lines, vec![(0, "@CO\tlong-header".into()), (3, "read-a".into()), (4, "read-b".into())]);
    }

    #[test]
    fn crlf_and_cr_preserve_physical_byte_offsets() {
        let expected = vec![(0, "a".into()), (0, "b".into()), (1, "c".into()), (2, "d".into())];
        for buffer in 1..8 {
            assert_eq!(read(b"a\r\nb\rc\nd", 3, 3, buffer), expected);
        }
    }

    #[test]
    fn final_partial_split_is_folded_into_last_partition() {
        assert_eq!(read(b"aaa\nbbb\nccc\nd", 4, 2, 1),
            vec![(0, "aaa".into()), (0, "bbb".into()), (1, "ccc".into()), (1, "d".into())]);
    }

    #[test]
    fn empty_lines_are_left_for_the_sam_parser_to_validate() {
        assert_eq!(read(b"\n\r\n", 10, 1, 1), vec![(0, String::new()), (0, String::new())]);
        assert!(read(b"", 10, 1, 1).is_empty());
    }
}
