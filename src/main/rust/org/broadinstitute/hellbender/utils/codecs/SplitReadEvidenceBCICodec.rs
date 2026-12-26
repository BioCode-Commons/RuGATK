//! SplitReadEvidenceBCICodec.java. DataInputStream and DataOutputStream use big-endian fields.
#![allow(non_snake_case)]
use crate::{
    abstract_evidence_sort_merger::{contig, sample, validateVersion},
    block_compressed_interval_stream::{readInt, Reader, Writer},
    failure::HtsResult, split_read_evidence::SplitReadEvidence, variant_walker::native::user,
};
use std::io::{Read, Write};

pub(crate) fn decode(r: &mut Reader) -> HtsResult<SplitReadEvidence> {
    validateVersion(r, "baf.bci")?;
    let sample=sample(r)?;
    let contig=contig(r)?;
    let position=readInt(&mut r.stream).map_err(user)?;
    let count=readInt(&mut r.stream).map_err(user)?;
    let mut flag=[0]; r.stream.read_exact(&mut flag).map_err(user)?;
    Ok(SplitReadEvidence {sample,contig,position,count,strand:flag[0]!=0})
}

pub(crate) fn encode(f: &SplitReadEvidence, w: &mut Writer) -> HtsResult<()> {
    let s=w.getSampleIndex(&f.sample)?;
    let c=w.getContigIndex(&f.contig)?;
    w.write(c,f.position,f.position,|out| {
        for value in [s,c,f.position,f.count] { out.write_all(&value.to_be_bytes())?; }
        out.write_all(&[u8::from(f.strand)])
    })
}
