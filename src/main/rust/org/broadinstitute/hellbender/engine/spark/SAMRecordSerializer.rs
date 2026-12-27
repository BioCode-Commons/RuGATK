//! Kryo reference names followed by GATK's headerless BAM frame.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure,HtsResult},
    sam_record_spark_codec::{failure,SAMRecordSparkCodec},
    sv_read_metadata::KryoOutput,
};
use ruhtsjdk::htsjdk::samtools::{BAMRecord,SAMRecord};
use std::io::{Read,Write};

fn byte(input: &mut impl Read) -> HtsResult<u8> {
    let mut b=[0];
    input.read_exact(&mut b).map_err(|err| {
        if err.kind() == std::io::ErrorKind::UnexpectedEof {
            failure("com.esotericsoftware.kryo.KryoException: Buffer underflow.")
        } else {
            failure(err)
        }
    })?;
    Ok(b[0])
}

pub(crate) fn readString(input: &mut impl Read) -> HtsResult<Option<String>> {
    let first = byte(input)?;
    if first & 0x80 == 0 {
        // An ASCII name terminates at the byte with the upper bit set.
        let mut name = String::with_capacity(16);
        name.push(char::from(first));
        loop {
            let b = byte(input)?;
            name.push(char::from(b & 0x7f));
            if b & 0x80 != 0 { break; }
        }
        return Ok(Some(name));
    }
    let invalid = || Failure(3,"Invalid Kryo reference name.".into());
    let mut length = u64::from(first & 0x3f);
    if first & 0x40 != 0 {
        for shift in [6,13,20,27] {
            let b = byte(input)?;
            length |= u64::from(b & 0x7f) << shift;
            if b & 0x80 == 0 { break; }
            if shift == 27 { return Err(invalid()); }
        }
    }
    if length == 0 { return Ok(None); }
    if length > i32::MAX as u64 { return Err(invalid()); }
    // Kryo lengths count UTF-16 units plus one, including surrogate
    // halves encoded as separate three-byte sequences.
    let mut chars = Vec::with_capacity((length as usize - 1).min(128));
    for _ in 1..length {
        let c = byte(input)?;
        let mut continuation = || -> HtsResult<u16> {
            let b = byte(input)?;
            if b & 0xc0 != 0x80 { return Err(invalid()); }
            Ok(u16::from(b & 0x3f))
        };
        chars.push(match c {
            0..=0x7f => u16::from(c),
            0xc0..=0xdf => u16::from(c & 31) << 6 | continuation()?,
            0xe0..=0xef => u16::from(c & 15) << 12 | continuation()? << 6 | continuation()?,
            _ => return Err(invalid()),
        });
    }
    String::from_utf16(&chars).map(Some).map_err(|_|invalid())
}

pub struct SAMRecordSerializer {
    lazyCodec: SAMRecordSparkCodec,
    names: KryoOutput<Vec<u8>>,
}

impl Default for SAMRecordSerializer {
    fn default() -> Self {
        Self { lazyCodec: SAMRecordSparkCodec::new(),names: KryoOutput::new(Vec::new()) }
    }
}

impl SAMRecordSerializer {
    pub fn new() -> Self { Self::default() }

    pub fn write(&mut self,output: &mut impl Write,record: &mut SAMRecord) -> HtsResult<()> {
        record.setHeaderStrict(None).map_err(failure)?;
        self.names.writeReferenceNames(
            output,record.getReferenceName(),record.getMateReferenceName(),
        ).map_err(failure)?;
        self.lazyCodec.encode(output,record)?;
        record.setFlags(record.getFlags());
        Ok(())
    }

    pub fn read(&self,input: &mut impl Read) -> HtsResult<BAMRecord> {
        let referenceName = readString(input)?;
        let mateReferenceName = readString(input)?;
        let mut record = self.lazyCodec.decode(input)?.ok_or_else(|| {
            failure("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMRecord.getFlags()\" because \"record\" is null")
        })?;
        record.setFlags(record.getFlags());
        record.setReferenceName(referenceName.as_deref()).map_err(failure)?;
        record.setMateReferenceName(mateReferenceName.as_deref()).map_err(failure)?;
        // For a null header both setHeader and setHeaderStrict clear the
        // two indices, even when an unmapped name was "*".
        record.setHeader(None).map_err(failure)?;
        Ok(record)
    }
}
