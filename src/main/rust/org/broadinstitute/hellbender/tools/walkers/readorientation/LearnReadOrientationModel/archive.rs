//! IOUtils.extractTarGz/writeTarGz for the regular files produced by
//! CollectF1R2Counts. Member names never become file-system destinations.
#![allow(non_snake_case)]
use crate::{failure::{Failure,HtsResult}, variant_walker::native::user};
use ruhtsjdk::htsjdk::{
    io::{HtsPath,IOPath},
    samtools::util::{CustomGzipOutputStream,IOUtil},
};
use std::{
    collections::HashSet,
    fs::File,
    io::{self, BufReader, Read, Write},
    path::{Component,Path},
    time::{SystemTime,UNIX_EPOCH},
};

const BLOCK:usize=512;

fn text(bytes:&[u8])->io::Result<&str>{
    let end = bytes.iter().position(|&b|b==0).unwrap_or(bytes.len());
    std::str::from_utf8(&bytes[..end]).map_err(io::Error::other)
}
fn length(bytes:&[u8])->io::Result<u64> {
    if bytes.first() == Some(&0x80) {
        return bytes[1..].iter().try_fold(0u64,|v,&b|v.checked_mul(256)
            .and_then(|n|n.checked_add(b.into())).ok_or_else(||io::Error::other("TAR size overflow")));
    }
    u64::from_str_radix(text(bytes)?.trim(),8).map_err(io::Error::other)
}

fn members(input:&mut impl Read)->io::Result<Vec<(String,Vec<u8>)>> {
    let mut names = HashSet::new();
    let mut result = Vec::new();
    let mut longName = None;
    loop {
        let mut h = [0u8;BLOCK];
        input.read_exact(&mut h)?;
        if h == [0;BLOCK] {
            // Consume the trailing records so the gzip CRC is checked.
            io::copy(input,&mut io::sink())?;
            return Ok(result);
        }
        let size = length(&h[124..136])?;
        let kind = h[156];
        let mut data = vec![];
        (&mut *input).take(size).read_to_end(&mut data)?;
        if data.len() as u64 != size {
            return Err(io::Error::other("Truncated TAR member"));
        }
        let mut pad = [0u8;BLOCK];
        input.read_exact(&mut pad[..(BLOCK-data.len()%BLOCK)%BLOCK])?;
        if kind==b'L' {
            longName = Some(text(&data)?.to_owned());
            continue;
        }
        let raw = longName.take().unwrap_or(text(&h[..100])?.to_owned());
        let name = raw.strip_prefix("./").unwrap_or(&raw);
        if !matches!(kind,0|b'0') || !matches!(Path::new(name).components().next(),Some(Component::Normal(_)))
            || name.contains('/') || !names.insert(name.to_owned()) {
            return Err(io::Error::other("Expected distinct top-level regular files from CollectF1R2Counts"));
        }
        result.push((name.to_owned(),data));
    }
}

pub(super) fn extractTarGz(path:&str)->HtsResult<Vec<(String,Vec<u8>)>> {
    let failure = || {
        let uri = HtsPath::new(path).map(|p|p.getURI().to_owned()).unwrap_or_else(|_|path.to_owned());
        user(format!("Could not extract data from: {uri}"))
    };
    let file = IOUtil::openGzipFileForReading(path).map_err(|_|failure())?;
    members(&mut BufReader::new(file)).map_err(|_|failure())
}

fn writeMember(out:&mut impl Write, name:&str, kind:u8, data:&[u8], time:u64)->io::Result<()> {
    if data.len() as u64 > 0o77777777777 || time > 0o77777777777 {
        return Err(io::Error::other("TAR entry out of supported range"));
    }
    let mut h = [0u8;BLOCK];
    let n = name.len().min(100);
    h[..n].copy_from_slice(&name.as_bytes()[..n]);
    h[100..124].copy_from_slice(b"0100644 0000000 0000000 ");
    h[124..136].copy_from_slice(format!("{:011o} ",data.len()).as_bytes());
    h[136..148].copy_from_slice(format!("{time:011o} ").as_bytes());
    h[148..156].fill(b' ');
    h[156] = kind;
    h[257..265].copy_from_slice(b"ustar\x0000");
    h[329..345].copy_from_slice(b"0000000 0000000 ");
    let checksum:u32=h.iter().copied().map(u32::from).sum();
    h[148..156].copy_from_slice(format!("{checksum:06o}\0 ").as_bytes());
    out.write_all(&h)?;
    out.write_all(data)?;
    out.write_all(&[0u8;BLOCK][..(BLOCK-data.len()%BLOCK)%BLOCK])
}

fn writeTables(mut out:impl Write,tables:&[(String,String)])->io::Result<()> {
    let now = SystemTime::now().duration_since(UNIX_EPOCH).map_err(io::Error::other)?.as_secs();
    for (member,table) in tables {
        let name = format!("./{member}");
        if name.len() >= 100 {
            let mut extended = name.as_bytes().to_vec();
            extended.push(0);
            writeMember(&mut out,"././@LongLink",b'L',&extended,now)?;
        }
        writeMember(&mut out,&name,b'0',table.as_bytes(),now)?;
    }
    out.write_all(&[0u8;2*BLOCK])?;
    Ok(())
}

pub(crate) fn writeTarGz(path:&Path, tables:&[(String,String)])->HtsResult<()> {
    let write = || ->io::Result<()> {
        let mut out = CustomGzipOutputStream::new(File::create(path)?,6)?;
        writeTables(&mut out,tables)?;
        out.close()
    };
    write().map_err(|_|Failure(2,"Could not create output .tar.gz file.".into()))
}

/// Commons Compress uses the default java.util.zip level, independently
/// of the global BGZF level. Finish explicitly so write errors propagate.
pub(crate) fn writeCountsTarGz(path:&Path,tables:&[(String,String)])->io::Result<()> {
    let mut out=rupicard_zlib::gzip::GzipWriter::new(File::create(path)?,6)?;
    writeTables(&mut out,tables)?;
    out.finish()
}
