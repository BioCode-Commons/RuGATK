//! The assembly payload written by AlignedAssembly.Serializer. Kryo's
//! class and reference markers, if enabled, belong to the enclosing stream.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    sam_record_serializer::readString,
    sv_aligned_contig::AlignedContig,
    sv_read_metadata::KryoOutput,
};
use std::io::{self, Read, Write};

#[derive(Debug, PartialEq, Eq)]
pub struct AlignedAssembly {
    pub assemblyId: i32,
    pub alignedContigs: Vec<AlignedContig>,
}

impl AlignedAssembly {
    pub fn new(assemblyId: i32, alignedContigs: Vec<AlignedContig>) -> Self {
        Self { assemblyId, alignedContigs }
    }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }

    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }

    /// HTSJDK CigarElement uses process-local CigarOperator enum identities.
    /// A cross-runtime reader can supply those identities in BAM opcode order.
    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        let list = self.alignedContigs.iter().fold(1i32, |h, contig| {
            h.wrapping_mul(31).wrapping_add(contig.hashCodeWithOperatorHashes(hashes))
        });
        self.assemblyId.wrapping_mul(31).wrapping_add(list)
    }

    pub fn serialize(&self, writer: &mut impl Write) -> io::Result<()> {
        let mut output = KryoOutput::new(writer);
        output.writeInt(self.assemblyId)?;
        output.writeInt(javaLength(self.alignedContigs.len())?)?;
        for contig in &self.alignedContigs {
            contig.serialize(&mut output)?;
        }
        output.flush()
    }

    pub fn deserialize(input: &mut impl Read) -> HtsResult<Self> {
        let assemblyId = readInt(input)?;
        let count = readCount(input)?;
        // Do not reserve an unchecked length from a truncated stream.
        let mut alignedContigs = Vec::with_capacity(count.min(128));
        for _ in 0..count {
            alignedContigs.push(AlignedContig::deserialize(input)?);
        }
        Ok(Self::new(assemblyId, alignedContigs))
    }
}

pub struct Serializer;

impl Serializer {
    pub fn write(output: &mut impl Write, assembly: &AlignedAssembly) -> io::Result<()> {
        assembly.serialize(output)
    }

    pub fn read(input: &mut impl Read) -> HtsResult<AlignedAssembly> {
        AlignedAssembly::deserialize(input)
    }
}

pub(crate) fn javaLength(size: usize) -> io::Result<i32> {
    i32::try_from(size).map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "Length exceeds Java int range"))
}

pub(crate) fn underflow() -> Failure {
    Failure(3, "com.esotericsoftware.kryo.KryoException: Buffer underflow.".into())
}

pub(crate) fn fixed<const N: usize>(input: &mut impl Read) -> HtsResult<[u8; N]> {
    let mut bytes = [0; N];
    input.read_exact(&mut bytes).map_err(|e| {
        if e.kind() == io::ErrorKind::UnexpectedEof {
            underflow()
        } else {
            Failure(3, e.to_string())
        }
    })?;
    Ok(bytes)
}

pub(crate) fn readInt(input: &mut impl Read) -> HtsResult<i32> {
    Ok(i32::from_be_bytes(fixed(input)?))
}

pub(crate) fn readCount(input: &mut impl Read) -> HtsResult<usize> {
    let length = readInt(input)?;
    usize::try_from(length).map_err(|_| {
        Failure(3, format!("java.lang.IllegalArgumentException: Illegal Capacity: {length}"))
    })
}

pub(crate) fn requiredString(input: &mut impl Read) -> HtsResult<String> {
    readString(input)?.ok_or_else(|| Failure(69, "Null string in an aligned assembly".into()))
}
