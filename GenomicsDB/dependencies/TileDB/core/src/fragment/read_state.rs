//! Local sparse fragment reader. Each open field is an independent cursor.
//! The original fragment and schema paths are supplied by the caller.
use crate::array::array_schema::ArraySchema;
use crate::codec::codec_filter_delta_encode::CodecDeltaEncode;
use crate::codec::codec_gzip::{CodecGzip, Wrapper};
#[cfg(feature = "fast-inflate")]
use crate::codec::codec_inflate::Inflater;
use crate::codec::codec_zstd::{Decoder, Transform};
use crate::fragment::book_keeping::BookKeeping;
use std::fs::File;
#[cfg(feature = "fast-inflate")]
use std::io::BufRead;
use std::io::{self, BufReader, ErrorKind, Read, Seek, SeekFrom};
use std::ops::Range;
use std::path::Path;

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn resize(bytes: &mut Vec<u8>, size: usize) -> io::Result<()> {
    if bytes.len() < size {
        bytes
            .try_reserve(size - bytes.len())
            .map_err(io::Error::other)?;
    }
    bytes.resize(size, 0);
    Ok(())
}

/// Each member is gzip wrapped. The maximum is supplied by the caller as a
/// guard on total metadata, not on the compressed tile payloads.
pub fn load_book_keeping(
    schema: &ArraySchema,
    input: &[u8],
    max_bytes: usize,
) -> io::Result<BookKeeping> {
    let mut gzip = CodecGzip::new(Wrapper::BookKeeping, -1)?;
    let mut plain = Vec::new();
    let mut used = 0;
    let mut rest = input;
    while !rest.is_empty() {
        let capacity = max_bytes.saturating_sub(used);
        if capacity == 0 {
            return Err(invalid("Fragment metadata too large"));
        }
        // In a single-member index ISIZE gives the exact allocation. For
        // concatenated members it describes the last one only. Keep it a
        // bounded hint and let inflate validate each header, CRC and length.
        let hint = rest
            .last_chunk::<4>()
            .map(|v| u32::from_le_bytes(*v) as usize)
            .unwrap_or(0);
        let mut size = capacity.min(hint.clamp(1 << 15, 8 << 20));
        loop {
            resize(&mut plain, used + size)?;
            match gzip.do_decompress_tile(rest, &mut plain[used..]) {
                Ok((n, len)) => {
                    used += len;
                    rest = &rest[n..];
                    break;
                }
                Err(e) if e.kind() == ErrorKind::WriteZero && size < capacity => {
                    size = size.saturating_mul(2).min(capacity);
                }
                Err(e) => return Err(e),
            }
        }
    }
    let bk = BookKeeping::load(&plain[..used], schema.attributes().len(), schema.capacity())?;
    for (id, offsets) in bk.tile_offsets.iter().enumerate() {
        if offsets.len() != bk.tile_num() {
            return Err(invalid("Missing offsets for compressed field"));
        }
        if id < schema.attributes().len() {
            let count = if schema.var_size(id) {
                bk.tile_num()
            } else {
                0
            };
            if bk.tile_var_offsets[id].len() != count {
                return Err(invalid("Variable field does not match schema"));
            }
        }
    }
    Ok(bk)
}

/// Each column creates only the decoder it actually needs. The member
/// header selects the format, including when seeking between tiles.
struct TileDecoder {
    kind: Transform,
    compact: Option<Decoder>,
    #[cfg(feature = "fast-inflate")]
    legacy: Option<Inflater>,
    #[cfg(not(feature = "fast-inflate"))]
    legacy: Option<CodecGzip>,
    #[cfg(not(feature = "fast-inflate"))]
    level: i32,
}

impl TileDecoder {
    fn do_decompress_tile(&mut self, input: &[u8], out: &mut [u8]) -> io::Result<(usize, usize)> {
        if matches!(input.first(), Some(0x90..=0x9f)) {
            if self.compact.is_none() {
                self.compact = Some(Decoder::new()?);
            }
            return self.compact.as_mut().unwrap().decode(self.kind, input, out);
        }
        if self.legacy.is_none() {
            #[cfg(feature = "fast-inflate")]
            let codec = Inflater::new()?;
            #[cfg(not(feature = "fast-inflate"))]
            let codec = CodecGzip::new(Wrapper::Tile, self.level)?;
            self.legacy = Some(codec);
        }
        self.legacy.as_mut().unwrap().do_decompress_tile(input, out)
    }
}

pub struct ReadState<'a> {
    book: &'a BookKeeping,
    attribute_id: usize,
    cell_size: usize,
    file: BufReader<File>,
    file_size: usize,
    next: usize,
    var: bool,
    filter: Option<CodecDeltaEncode>,
    codec: TileDecoder,
    compressed: Vec<u8>,
    max_tile_bytes: usize,
}

impl<'a> ReadState<'a> {
    /// True once this cursor has decoded a RuGATK compact member.
    pub fn has_read_compact(&self) -> bool {
        self.codec.compact.is_some()
    }

    /// Open a single file under the selected fragment. For a variable
    /// field, var=false addresses its offsets and var=true its payload.
    pub fn open(
        dir: &Path,
        schema: &ArraySchema,
        book: &'a BookKeeping,
        attribute_id: usize,
        var: bool,
        max_tile_bytes: usize,
    ) -> io::Result<Self> {
        let id = attribute_id;
        let cell_size = schema.cell_size(id)?;
        let coordinates = id == schema.attributes().len();
        if var && !schema.var_size(id) {
            return Err(invalid("Unexpected variable payload"));
        }
        let name = if coordinates {
            "__coords"
        } else {
            &schema.attributes()[id]
        };
        let file = File::open(dir.join(format!("{}{}.tdb", name, if var { "_var" } else { "" })))?;
        let file_size =
            usize::try_from(file.metadata()?.len()).map_err(|_| invalid("File too large"))?;
        let filter = if coordinates {
            Some(CodecDeltaEncode::Coordinates)
        } else if schema.var_size(id) && !var {
            Some(CodecDeltaEncode::Offsets)
        } else {
            None
        };
        let codec = TileDecoder {
            kind: Transform::select(name, filter, var),
            compact: None,
            legacy: None,
            #[cfg(not(feature = "fast-inflate"))]
            level: schema.compression_level(id, schema.var_size(id) && !var)?,
        };
        Ok(Self {
            book,
            attribute_id,
            cell_size,
            file: BufReader::with_capacity(64 << 10, file),
            file_size,
            next: 0,
            var,
            filter,
            codec,
            compressed: Vec::new(),
            max_tile_bytes,
        })
    }

    fn tile_extent(&self, pos: usize) -> io::Result<(Range<usize>, usize)> {
        let id = self.attribute_id;
        let cells = self.book.cell_num(pos)?;
        if self.var {
            let range = self.book.tile_var_range(id, pos, self.file_size)?;
            Ok((range, self.book.tile_var_sizes[id][pos]))
        } else {
            let size = self
                .cell_size
                .checked_mul(cells)
                .ok_or_else(|| invalid("Tile overflow"))?;
            Ok((self.book.tile_range(id, pos, self.file_size)?, size))
        }
    }

    /// Borrow the entire member from the reader when it fits. Only a tile
    /// crossing a buffer boundary or larger than the buffer needs scratch.
    #[cfg(feature = "fast-inflate")]
    fn inflate_member(&mut self, len: usize, output: &mut [u8]) -> io::Result<(usize, usize)> {
        if len <= self.file.capacity() {
            match self.file.fill_buf() {
                Ok(buf) if buf.len() >= len => {
                    let counts = self.codec.do_decompress_tile(&buf[..len], output)?;
                    self.file.consume(len);
                    return Ok(counts);
                }
                Ok(_) => {}
                // read_exact below retries an interrupted read.
                Err(e) if e.kind() == ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        if self.compressed.len() < len {
            resize(&mut self.compressed, len)?;
        }
        let input = &mut self.compressed[..len];
        self.file.read_exact(input)?;
        self.codec.do_decompress_tile(input, output)
    }

    /// Decode a tile in physical cell order. Offsets are absolute byte
    /// offsets into the uncompressed variable payload, as in TileDB.
    pub fn read_tile(&mut self, pos: usize, output: &mut Vec<u8>) -> io::Result<()> {
        let (range, size) = self.tile_extent(pos)?;
        if size > self.max_tile_bytes || range.len() > self.max_tile_bytes {
            return Err(invalid("Tile exceeds read limit"));
        }
        if size == 0 {
            output.clear();
            return Ok(());
        }
        #[cfg(not(feature = "fast-inflate"))]
        resize(&mut self.compressed, range.len())?;
        if self.next != range.start {
            self.file.seek(SeekFrom::Start(range.start as u64))?;
        }
        // A failed read can leave the cursor anywhere within the tile.
        self.next = usize::MAX;
        #[cfg(not(feature = "fast-inflate"))]
        let counts = {
            self.file.read_exact(&mut self.compressed)?;
            self.next = range.end;
            resize(output, size)?;
            self.codec.do_decompress_tile(&self.compressed, output)?
        };
        #[cfg(feature = "fast-inflate")]
        let counts = {
            // Match the maximum member size of the original zlib cursor.
            if range.len() > u32::MAX as usize || size > u32::MAX as usize {
                return Err(invalid("Oversized tile"));
            }
            resize(output, size)?;
            self.inflate_member(range.len(), output)?
        };
        if counts != (range.len(), size) {
            return Err(invalid("Unexpected compressed or decoded tile extent"));
        }
        #[cfg(feature = "fast-inflate")]
        {
            self.next = range.end;
        }
        if let Some(f) = self.filter {
            f.decode(output)?;
        }
        Ok(())
    }
}
