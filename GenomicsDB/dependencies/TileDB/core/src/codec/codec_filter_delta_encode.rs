/*
 * The MIT License
 *
 * Copyright (c) 2020 Omics Data Automation, Inc.
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

//! Delta filter for TileDB 86e7245. GenomicsDB uses two interleaved i64
//! coordinates and single u64 variable-field offsets. Each tile starts at 0.
use std::io;

#[derive(Clone, Copy, Debug)]
pub enum CodecDeltaEncode {
    Coordinates,
    Offsets,
}

impl CodecDeltaEncode {
    pub fn code(self, tile: &mut [u8]) -> io::Result<()> {
        self.apply::<false>(tile)
    }

    pub fn decode(self, tile: &mut [u8]) -> io::Result<()> {
        self.apply::<true>(tile)
    }

    fn apply<const DECODE: bool>(self, tile: &mut [u8]) -> io::Result<()> {
        match self {
            Self::Coordinates => transform::<2, DECODE>(tile),
            Self::Offsets => transform::<1, DECODE>(tile),
        }
    }
}

fn transform<const N: usize, const DECODE: bool>(tile: &mut [u8]) -> io::Result<()> {
    if tile.len() % (8 * N) != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Incomplete TileDB delta tuple",
        ));
    }
    let mut last = [0u64; N];
    for tuple in tile.chunks_exact_mut(8 * N) {
        for (word, previous) in tuple.chunks_exact_mut(8).zip(last.iter_mut()) {
            // Coordinates can decrease from one sample row to the next.
            // Two's-complement differences are identical for both word types.
            let current = u64::from_le_bytes(word.try_into().unwrap());
            let value = if DECODE {
                current.wrapping_add(*previous)
            } else {
                current.wrapping_sub(*previous)
            };
            *previous = if DECODE { value } else { current };
            word.copy_from_slice(&value.to_le_bytes());
        }
    }
    Ok(())
}
