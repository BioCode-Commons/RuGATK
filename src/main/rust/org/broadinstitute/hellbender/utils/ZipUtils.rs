//! Streaming ZIP output for staged GATK tables. The JDK writer uses method 8,
//! UTF-8 file names and signed data descriptors. Preserve directory order.
#![allow(non_snake_case)]
use rupicard_zlib::gzip::GzipWriter;
use rupicard_zlib::gzip_input::GzipReader;
use std::io::{Read, Seek, SeekFrom};

fn u16at(data: &[u8], at: usize) -> u16 {
    u16::from_le_bytes(data[at..at + 2].try_into().unwrap())
}
fn u32at(data: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(data[at..at + 4].try_into().unwrap())
}
fn bad() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "Invalid or unsupported ZIP entry",
    )
}

/// A ZIP32 central directory entry. Its internal name is never treated as
/// a filesystem path by the random-access reader.
struct ZipEntry {
    header: [u8; 46],
    central: u64,
}

fn visitEntries(
    input: &mut File,
    mut visit: impl FnMut(&mut File, Vec<u8>, ZipEntry) -> io::Result<()>,
) -> io::Result<()> {
    let length = input.metadata()?.len();
    let mut tail = vec![0; length.min(65535 + 22) as usize];
    input.seek(SeekFrom::End(-(tail.len() as i64)))?;
    input.read_exact(&mut tail)?;
    let end = tail
        .windows(22)
        .enumerate()
        .rev()
        .find_map(|(i, h)| {
            (h.starts_with(b"PK\x05\x06") && i + 22 + usize::from(u16at(h, 20)) == tail.len())
                .then_some(h)
        })
        .ok_or_else(bad)?;
    let count = u16at(end, 10);
    let central = u64::from(u32at(end, 16));
    if u32at(end, 4) != 0 || u16at(end, 8) != count || central + u64::from(u32at(end, 12)) > length
    {
        return Err(bad());
    }
    input.seek(SeekFrom::Start(central))?;
    for _ in 0..count {
        let mut header = [0; 46];
        input.read_exact(&mut header)?;
        if !header.starts_with(b"PK\x01\x02") {
            return Err(bad());
        }
        let mut name = vec![0; usize::from(u16at(&header, 28))];
        input.read_exact(&mut name)?;
        let next = input.seek(SeekFrom::Current(
            i64::from(u16at(&header, 30)) + i64::from(u16at(&header, 32)),
        ))?;

        visit(input, name, ZipEntry { header, central })?;
        input.seek(SeekFrom::Start(next))?;
    }
    Ok(())
}

impl ZipEntry {
    fn copyTo<W: Write>(
        &self,
        input: &mut File,
        name: &[u8],
        dest: impl FnOnce() -> io::Result<W>,
    ) -> io::Result<()> {
        let Self { header, central } = *self;
        let packed = u64::from(u32at(&header, 20));
        let raw = u64::from(u32at(&header, 24));
        let method = u16at(&header, 10);
        if method != 8 || u16at(&header, 8) & 1 != 0 || raw >= u64::from(u32::MAX) {
            return Err(bad());
        }
        input.seek(SeekFrom::Start(u64::from(u32at(&header, 42))))?;
        let mut local = [0; 30];
        input.read_exact(&mut local)?;
        if !local.starts_with(b"PK\x03\x04")
            || u16at(&local, 8) != method
            || usize::from(u16at(&local, 26)) != name.len()
            || u16at(&local, 6) != u16at(&header, 8)
        {
            return Err(bad());
        }
        let mut check = vec![0; name.len()];
        input.read_exact(&mut check)?;
        let at = input.seek(SeekFrom::Current(i64::from(u16at(&local, 28))))?;
        if check != name || at + packed > central {
            return Err(bad());
        }

        let mut writer = dest()?;
        // The original DEFLATE payload is unchanged. Present the central
        // directory's CRC and size as the trailer to the pinned stream reader.
        let prefix = [31u8, 139, 8, 0, 0, 0, 0, 0, 0, 255];
        let mut trailer = [0u8; 8];
        trailer[..4].copy_from_slice(&header[16..20]);
        trailer[4..].copy_from_slice(&header[24..28]);
        let stream = prefix
            .as_slice()
            .chain((&mut *input).take(packed))
            .chain(trailer.as_slice());
        let mut decoder = GzipReader::new(stream, 65536)?.take(raw + 1);
        if io::copy(&mut decoder, &mut writer)? != raw {
            return Err(bad());
        }

        writer.flush()
    }
}

/// Extract the fixed set of table components needed by STRTableFile.open.
/// Destinations always come from the caller's flat allowlist. In particular
/// an archive member cannot select a destination path or replace another file.
pub(crate) fn unzip(source: &Path, dir: &Path, files: &[&str]) -> io::Result<()> {
    visitEntries(&mut File::open(source)?, |input, name, entry| {
        let Some(&file) = files.iter().find(|f| f.as_bytes() == name) else {
            return Ok(());
        };
        if Path::new(file).file_name() != Some(std::ffi::OsStr::new(file)) {
            return Err(bad());
        }
        entry.copyTo(input, &name, || {
            File::create_new(dir.join(file)).map(BufWriter::new)
        })
    })
}

/// RampedHaplotypeCaller reads by member name, with the first occurrence
/// winning as in ZipFile.entries(). Only opened members are decompressed.
pub(crate) struct ZipFile {
    input: File,
    entries: std::collections::HashMap<Vec<u8>, ZipEntry>,
}
impl ZipFile {
    pub(crate) fn open(path: &Path) -> io::Result<Self> {
        let mut input = File::open(path)?;
        let mut entries = std::collections::HashMap::new();
        visitEntries(&mut input, |_, name, entry| {
            entries.entry(name).or_insert(entry);
            Ok(())
        })?;
        Ok(Self { input, entries })
    }
    pub(crate) fn copyTo(&mut self, name: &str, out: impl Write) -> io::Result<()> {
        let entry = self
            .entries
            .get(name.as_bytes())
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("no such: {name}")))?;
        entry.copyTo(&mut self.input, name.as_bytes(), || Ok(out))
    }
}
use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
    time::{SystemTime, UNIX_EPOCH},
};

// Reuse the pinned zlib streaming implementation. A ZIP entry needs its raw
// DEFLATE stream and CRC separately, so discard the fixed 10-byte gzip header
// and retain the last 8 bytes until finish has emitted the CRC and input size.
struct DeflateEntry<'a, W: Write> {
    writer: &'a mut W,
    skip: usize,
    trailer: [u8; 8],
    used: usize,
    compressed: u64,
}
impl<W: Write> Write for DeflateEntry<'_, W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let n = data.len();
        let skipped = self.skip.min(n);
        self.skip -= skipped;
        let data = &data[skipped..];
        let emit = (data.len() + self.used).saturating_sub(8);
        let saved = self.used.min(emit);
        self.writer.write_all(&self.trailer[..saved])?;
        self.trailer.copy_within(saved..self.used, 0);
        self.used -= saved;
        self.writer.write_all(&data[..emit - saved])?;
        self.compressed += emit as u64;
        let pending = &data[emit - saved..];
        self.trailer[self.used..self.used + pending.len()].copy_from_slice(pending);
        self.used += pending.len();
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}

// ZIP DOS date/time carries no time zone. Sphere's reference runs use UTC.
fn dosTime() -> u32 {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();
    let mut days = seconds / 86400;
    let mut year = 1970u32;
    let leap = |y: u32| y % 4 == 0 && (y % 100 != 0 || y % 400 == 0);
    loop {
        let n = if leap(year) { 366 } else { 365 };
        if days < n {
            break;
        }
        days -= n;
        year += 1;
        if year > 2107 {
            return 0xff9fbf7d;
        }
    }
    if year < 1980 {
        return 0x210000;
    }
    let mut month = 1u32;
    for n in [
        31,
        if leap(year) { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ] {
        if days < n {
            break;
        }
        days -= n;
        month += 1;
    }
    ((year - 1980) << 25)
        | (month << 21)
        | ((days as u32 + 1) << 16)
        | (((seconds / 3600 % 24) as u32) << 11)
        | (((seconds / 60 % 60) as u32) << 5)
        | (seconds % 60 / 2) as u32
}
fn size32(n: u64) -> io::Result<u32> {
    if n >= u64::from(u32::MAX) {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "ZIP64 table archives are unsupported",
        ));
    }
    Ok(n as u32)
}
pub(crate) fn zip(source: &Path, destination: File) -> io::Result<()> {
    let mut zip = ZipOutputStream::new(destination);
    for item in fs::read_dir(source)? {
        let entry = item?;
        if !entry.file_type()?.is_file() {
            continue;
        }
        let name = entry
            .file_name()
            .into_string()
            .map_err(|_| io::ErrorKind::InvalidData)?;
        let input = File::open(entry.path())?;
        size32(input.metadata()?.len())?;
        zip.addEntry(&name, input)?;
    }
    zip.close()
}

/// Sequential ZIP32 output, also used for RampedHaplotypeCaller. The caller
/// controls entry order. Data and descriptors are emitted before the next entry.
pub(crate) struct ZipOutputStream {
    out: BufWriter<File>,
    central: Vec<u8>,
    count: u16,
    offset: u64,
}
impl ZipOutputStream {
    pub(crate) fn new(destination: File) -> Self {
        Self {
            out: BufWriter::new(destination),
            central: Vec::new(),
            count: 0,
            offset: 0,
        }
    }
    pub(crate) fn addEntry(&mut self, name: &str, mut input: impl Read) -> io::Result<()> {
        let Self {
            out,
            central,
            count,
            offset,
        } = self;
        let length = u16::try_from(name.len()).map_err(|_| io::ErrorKind::InvalidData)?;
        let time = dosTime().to_le_bytes();
        let common = [20, 0, 8, 8, 8, 0];
        out.write_all(b"PK\x03\x04")?;
        out.write_all(&common)?;
        out.write_all(&time)?;
        out.write_all(&[0; 12])?;
        out.write_all(&length.to_le_bytes())?;
        out.write_all(&[0; 2])?;
        out.write_all(name.as_bytes())?;
        let mut encoder = GzipWriter::new(
            DeflateEntry {
                writer: out,
                skip: 10,
                trailer: [0; 8],
                used: 0,
                compressed: 0,
            },
            -1,
        )?;
        let raw = size32(io::copy(&mut input, &mut encoder)?)?;
        encoder.finish()?;
        let entry = encoder.get_ref();
        if entry.used != 8 || entry.trailer[4..] != raw.to_le_bytes() {
            return Err(io::ErrorKind::InvalidData.into());
        }
        let packed = size32(entry.compressed)?;
        let mut sizes = entry.trailer[..4].to_vec();
        sizes.extend_from_slice(&packed.to_le_bytes());
        sizes.extend_from_slice(&raw.to_le_bytes());
        out.write_all(b"PK\x07\x08")?;
        out.write_all(&sizes)?;
        central.extend_from_slice(b"PK\x01\x02\x14\x00");
        central.extend_from_slice(&common);
        central.extend_from_slice(&time);
        central.extend_from_slice(&sizes);
        central.extend_from_slice(&length.to_le_bytes());
        central.extend_from_slice(&[0; 12]);
        central.extend_from_slice(&size32(*offset)?.to_le_bytes());
        central.extend_from_slice(name.as_bytes());
        *offset += 30 + u64::from(length) + u64::from(packed) + 16;
        *count = count.checked_add(1).ok_or(io::ErrorKind::Unsupported)?;
        Ok(())
    }
    pub(crate) fn close(self) -> io::Result<()> {
        let Self {
            mut out,
            central,
            count,
            offset,
        } = self;
        let start = size32(offset)?;
        out.write_all(&central)?;
        out.write_all(b"PK\x05\x06")?;
        out.write_all(&[0; 4])?;
        out.write_all(&count.to_le_bytes())?;
        out.write_all(&count.to_le_bytes())?;
        out.write_all(&size32(central.len() as u64)?.to_le_bytes())?;
        out.write_all(&start.to_le_bytes())?;
        out.write_all(&[0; 2])?;
        out.flush()
    }
}
