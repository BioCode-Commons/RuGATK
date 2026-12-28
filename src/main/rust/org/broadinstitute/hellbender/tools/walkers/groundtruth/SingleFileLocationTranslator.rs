//! Piecewise constant reference-coordinate offsets from one ancestral CSV.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    cmp::Ordering,
    io::{BufRead, BufReader},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};

pub struct SingleFileLocationTranslator {
    pos: Vec<i32>,
    offset: Vec<i32>,
    // This hint never affects the result. Shared readers may race to update
    // it because every use checks both endpoints against immutable data.
    last: AtomicUsize,
}

fn badIndex(index: i32, len: usize) -> Failure {
    Failure(3, format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"
    ))
}

impl SingleFileLocationTranslator {
    pub fn new(path: &HtsPath) -> HtsResult<Self> {
        let input = path.getInputStream()
            .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?;
        let mut reader = BufReader::new(input);
        let mut table = Self {
            pos: Vec::new(),
            offset: Vec::new(),
            last: AtomicUsize::new(0),
        };
        let mut bytes = Vec::new();
        let mut header = true;
        loop {
            bytes.clear();
            if reader.read_until(b'\n', &mut bytes)
                .map_err(|e| Failure(3, format!("java.io.IOException: {e}")))? == 0 {
                break;
            }
            // BufferedReader.readLine accepts LF, CRLF and bare CR.
            let text = String::from_utf8_lossy(&bytes);
            let text = text.strip_suffix('\n').unwrap_or(&text);
            let text = text.strip_suffix('\r').unwrap_or(text);
            for line in text.split('\r') {
                if header {
                    header = false;
                    continue;
                }
                // String.split(",") drops trailing empty columns except on an empty line.
                let body = line.trim_end_matches(',');
                if body.is_empty() && !line.is_empty() {
                    return Err(badIndex(0, 0));
                }
                let mut toks = body.split(',');
                let number = |value: &str| parseInt(&JStr::from(value))
                    .map_err(|e| Failure(3, e.to_string()));
                let pos = number(toks.next().unwrap())?;
                let offset = number(toks.next().ok_or_else(|| badIndex(1, 1))?)?;
                table.pos.push(pos);
                table.offset.push(offset);
            }
        }
        // Keep Java's binary-search behavior even on unsorted files.
        if !table.pos.is_sorted() {
            *table.last.get_mut() = usize::MAX;
        }
        Ok(table)
    }

    #[inline]
    pub fn translate(&self, from: i32) -> HtsResult<i32> {
        let last = self.last.load(Relaxed);
        // Adjacent coordinates usually share an offset. Always search exact
        // breakpoints so duplicate positions select the original midpoint.
        if last < self.pos.len() && self.pos[last] < from
            && (last + 1 == self.pos.len() || from < self.pos[last + 1])
        {
            return Ok(from.wrapping_add(self.offset[last]));
        }
        let index = self.indexOf(from)?;
        if last != usize::MAX && last != index {
            self.last.store(index, Relaxed);
        }
        Ok(from.wrapping_add(self.offset[index]))
    }

    fn indexOf(&self, from: i32) -> HtsResult<usize> {
        // Match Arrays.binarySearch's lower midpoint and immediate equality
        // return, including which entry is selected for duplicate positions.
        let (mut low, mut high) = (0, self.pos.len());
        while low < high {
            let mid = low + (high - low - 1) / 2;
            match self.pos[mid].cmp(&from) {
                Ordering::Less => low = mid + 1,
                Ordering::Greater => high = mid,
                Ordering::Equal => return Ok(mid),
            }
        }
        low.checked_sub(1).ok_or_else(|| badIndex(-1, self.offset.len()))
    }
}
