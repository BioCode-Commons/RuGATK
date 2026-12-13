//! Header and alignment records received from the HTSJDK reader.
use std::{
    collections::BTreeMap,
    io::{self, Read},
};

pub(crate) type Dictionary = BTreeMap<Vec<u8>, i32>;
pub(crate) type Tags = BTreeMap<[u8; 2], Vec<u8>>;
#[derive(Default, PartialEq, Eq)]
pub(crate) struct Header {
    pub seqs: Vec<(Vec<u8>, i32, Tags)>,
    pub groups: Vec<(Vec<u8>, Tags)>,
}

#[derive(PartialEq, Eq)]
pub(crate) struct ReadData {
    pub name: Vec<u8>,
    pub flags: u16,
    pub ref_id: i32,
    pub reference: Vec<u8>,
    pub start: i32,
    pub mapq: u8,
    pub mate_id: i32,
    pub mate_reference: Vec<u8>,
    pub mate_start: i32,
    pub tlen: i32,
    pub cigar: Vec<(i32, u8)>,
    pub bases: Vec<u8>,
    pub qualities: Vec<u8>,
    pub tags: Tags,
}

pub(crate) fn invalid(s: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}

impl ReadData {
    pub fn mapped(&self) -> bool {
        self.flags & 0x4 == 0 && self.reference != b"*" && self.start != 0
    }
    pub fn mate_mapped(&self) -> bool {
        self.flags & 0x8 == 0 && self.mate_reference != b"*" && self.mate_start != 0
    }
}

struct Packet<'a>(&'a [u8]);
impl<'a> Packet<'a> {
    fn take(&mut self, n: usize) -> io::Result<&'a [u8]> {
        let (field, tail) = self
            .0
            .split_at_checked(n)
            .ok_or_else(|| invalid("truncated HTSJDK field"))?;
        self.0 = tail;
        Ok(field)
    }
    fn int(&mut self) -> io::Result<i32> {
        Ok(i32::from_be_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn count(&mut self) -> io::Result<usize> {
        usize::try_from(self.int()?).map_err(|_| invalid("negative HTSJDK length"))
    }
    fn bytes(&mut self) -> io::Result<Vec<u8>> {
        let n = self.count()?;
        Ok(self.take(n)?.to_vec())
    }
    fn byte(&mut self) -> io::Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn tags(&mut self, auxiliary: bool) -> io::Result<Tags> {
        let mut tags = Tags::new();
        for _ in 0..self.count()? {
            let tag = self.take(2)?.try_into().unwrap();
            let value = self.bytes()?;
            if auxiliary {
                validate_aux(&value)?;
            }
            if tags.insert(tag, value).is_some() {
                return Err(invalid("duplicate HTSJDK tag"));
            }
        }
        Ok(tags)
    }
    fn end(self) -> io::Result<()> {
        if self.0.is_empty() {
            Ok(())
        } else {
            Err(invalid("trailing HTSJDK frame bytes"))
        }
    }
}

fn validate_aux(v: &[u8]) -> io::Result<()> {
    let valid = match v {
        [b'i', rest @ ..] => rest.len() == 8,
        [b'f', rest @ ..] => rest.len() == 4,
        [b'A', _] | [b'Z', ..] => true,
        [b'B', b'c' | b'C', ..] => true,
        [b'B', b's' | b'S', rest @ ..] => rest.len() % 2 == 0,
        [b'B', b'i' | b'I' | b'f', rest @ ..] => rest.len() % 4 == 0,
        _ => false,
    };
    if valid {
        Ok(())
    } else {
        Err(invalid("invalid HTSJDK auxiliary type or width"))
    }
}

pub(crate) fn packet(r: &mut dyn Read) -> io::Result<Option<Vec<u8>>> {
    let mut len = [0; 4];
    r.read_exact(&mut len)?;
    let size = usize::try_from(i32::from_be_bytes(len))
        .map_err(|_| invalid("negative HTSJDK frame length"))?;
    if size == 0 {
        return Ok(None);
    }
    let mut bytes = Vec::new();
    r.take(size as u64).read_to_end(&mut bytes)?;
    if bytes.len() != size {
        return Err(invalid("truncated HTSJDK frame"));
    }
    Ok(Some(bytes))
}
pub(crate) fn wire_header(r: &mut dyn Read) -> io::Result<(Header, Dictionary)> {
    let mut prefix = [0; 4];
    r.read_exact(&mut prefix)?;
    if prefix != *b"RGR2" {
        return Err(invalid("invalid HTSJDK read stream version"));
    }
    let bytes = packet(r)?.ok_or_else(|| invalid("missing HTSJDK header"))?;
    let mut p = Packet(&bytes);
    let mut header = Header::default();
    for _ in 0..p.count()? {
        header.seqs.push((p.bytes()?, p.int()?, p.tags(false)?));
    }
    for _ in 0..p.count()? {
        header.groups.push((p.bytes()?, p.tags(false)?));
    }
    let mut dictionary = Dictionary::new();
    for _ in 0..p.count()? {
        let name = p.bytes()?;
        let length = p.int()?;
        if length < 0 || dictionary.insert(name, length).is_some() {
            return Err(invalid("invalid HTSJDK reference dictionary entry"));
        }
    }
    p.end()?;
    Ok((header, dictionary))
}
pub(crate) fn wire_record(bytes: &[u8]) -> io::Result<ReadData> {
    let mut p = Packet(bytes);
    let name = p.bytes()?;
    let flags = u16::from_be_bytes(p.take(2)?.try_into().unwrap());
    let ref_id = p.int()?;
    let reference = p.bytes()?;
    let start = p.int()?;
    let mapq = p.byte()?;
    let mate_id = p.int()?;
    let mate_reference = p.bytes()?;
    let mate_start = p.int()?;
    let tlen = p.int()?;
    let mut cigar = Vec::new();
    for _ in 0..p.count()? {
        let len = p.int()?;
        let op = p.byte()?;
        if len < 0 || !b"MIDNSHP=X".contains(&op) {
            return Err(invalid("invalid HTSJDK CIGAR element"));
        }
        cigar.push((len, op));
    }
    let bases = p.bytes()?;
    let qualities = p.bytes()?;
    let tags = p.tags(true)?;
    p.end()?;
    Ok(ReadData {
        name,
        flags,
        ref_id,
        reference,
        start,
        mapq,
        mate_id,
        mate_reference,
        mate_start,
        tlen,
        cigar,
        bases,
        qualities,
        tags,
    })
}
