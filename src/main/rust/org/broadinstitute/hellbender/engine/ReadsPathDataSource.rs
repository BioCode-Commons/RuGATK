//! Records exposed to the Rust walkers by HTSJDK and the optional noodles reader.
use noodles_sam::{
    self as sam,
    alignment::{
        record::cigar::op::Kind,
        record_buf::data::field::{value::Array, Value},
        Record,
    },
};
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

impl Header {
    pub fn from_noodles(h: &sam::Header) -> Self {
        let seqs = h
            .reference_sequences()
            .iter()
            .map(|(name, seq)| {
                let tags = seq
                    .other_fields()
                    .iter()
                    .map(|(k, v)| (*k.as_ref(), v.to_vec()))
                    .collect();
                (name.to_vec(), seq.length().get() as i32, tags)
            })
            .collect();
        let groups = h
            .read_groups()
            .iter()
            .map(|(name, g)| {
                let tags = g
                    .other_fields()
                    .iter()
                    .map(|(k, v)| (*k.as_ref(), v.to_vec()))
                    .collect();
                (name.to_vec(), tags)
            })
            .collect();
        Self { seqs, groups }
    }
}

fn encoded_aux(value: Value) -> Vec<u8> {
    if let Some(i) = value.as_int() {
        let mut v = vec![b'i'];
        v.extend(i.to_be_bytes());
        return v;
    }
    let mut v = Vec::new();
    match value {
        Value::Character(b) => v.extend([b'A', b]),
        Value::String(s) => {
            v.push(b'Z');
            v.extend(s.as_slice());
        }
        Value::Hex(s) => {
            v.push(b'H');
            v.extend(s.as_slice());
        }
        Value::Float(x) => {
            v.push(b'f');
            v.extend(x.to_bits().to_be_bytes());
        }
        Value::Array(a) => {
            v.push(b'B');
            macro_rules! array {
                ($t:expr, $a:expr) => {{
                    v.push($t);
                    for n in $a {
                        v.extend(n.to_be_bytes());
                    }
                }};
            }
            match a {
                Array::Int8(a) => array!(b'c', a),
                Array::UInt8(a) => array!(b'C', a),
                Array::Int16(a) => array!(b's', a),
                Array::UInt16(a) => array!(b'S', a),
                Array::Int32(a) => array!(b'i', a),
                Array::UInt32(a) => array!(b'I', a),
                Array::Float(a) => array!(b'f', a),
            }
        }
        _ => unreachable!("integer values handled above"),
    }
    v
}

impl ReadData {
    pub fn mapped(&self) -> bool {
        self.flags & 0x4 == 0 && self.reference != b"*" && self.start != 0
    }
    pub fn mate_mapped(&self) -> bool {
        self.flags & 0x8 == 0 && self.mate_reference != b"*" && self.mate_start != 0
    }

    pub fn from_noodles(r: &dyn Record, h: &sam::Header) -> io::Result<Self> {
        let ref_id = r.reference_sequence_id(h).transpose()?;
        let mate_id = r.mate_reference_sequence_id(h).transpose()?;
        let contig = |id: Option<usize>| -> io::Result<Vec<u8>> {
            match id {
                None => Ok(b"*".to_vec()),
                Some(i) => h
                    .reference_sequences()
                    .get_index(i)
                    .map(|(n, _)| n.to_vec())
                    .ok_or_else(|| invalid("unknown reference ID")),
            }
        };
        let mut tags = Tags::new();
        for field in r.data().iter() {
            let (tag, val) = field?;
            if tags
                .insert(*tag.as_ref(), encoded_aux(val.try_into()?))
                .is_some()
            {
                return Err(invalid("duplicate auxiliary tag"));
            }
        }
        let mut cigar = Vec::new();
        for op in r.cigar().iter() {
            let op = op?;
            let kind = match op.kind() {
                Kind::Match => b'M',
                Kind::Insertion => b'I',
                Kind::Deletion => b'D',
                Kind::Skip => b'N',
                Kind::SoftClip => b'S',
                Kind::HardClip => b'H',
                Kind::Pad => b'P',
                Kind::SequenceMatch => b'=',
                Kind::SequenceMismatch => b'X',
            };
            cigar.push((op.len() as i32, kind));
        }
        Ok(Self {
            name: r
                .name()
                .map(|n| n.to_vec())
                .unwrap_or_else(|| b"*".to_vec()),
            flags: r.flags()?.bits(),
            reference: contig(ref_id)?,
            ref_id: ref_id.map_or(-1, |i| i as i32),
            start: r
                .alignment_start()
                .transpose()?
                .map_or(0, |p| usize::from(p) as i32),
            mapq: r.mapping_quality().transpose()?.map_or(255, u8::from),
            mate_reference: contig(mate_id)?,
            mate_id: mate_id.map_or(-1, |i| i as i32),
            mate_start: r
                .mate_alignment_start()
                .transpose()?
                .map_or(0, |p| usize::from(p) as i32),
            tlen: r.template_length()?,
            cigar,
            bases: r.sequence().iter().collect(),
            qualities: r.quality_scores().iter().collect::<io::Result<_>>()?,
            tags,
        })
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
