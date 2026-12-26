//! DiscordantPairEvidenceBCICodec.java. DataInputStream and DataOutputStream use big-endian fields.
#![allow(non_snake_case)]
use crate::{
    abstract_evidence_sort_merger::{contig, sample, validateVersion},
    block_compressed_interval_stream::{readInt, Reader, Writer},
    failure::HtsResult, discordant_pair_evidence::DiscordantPairEvidence, variant_walker::native::user,
};
use std::io::{Read, Write};

pub(crate) fn decode(r: &mut Reader) -> HtsResult<DiscordantPairEvidence> {
    validateVersion(r, "baf.bci")?;
    let sample=sample(r)?;
    let name=contig(r)?;
    let position=readInt(&mut r.stream).map_err(user)?;
    let mut flags=[0]; r.stream.read_exact(&mut flags).map_err(user)?;
    let startStrand=flags[0]!=0;
    let endContig=contig(r)?;
    let endPosition=readInt(&mut r.stream).map_err(user)?;
    r.stream.read_exact(&mut flags).map_err(user)?;
    Ok(DiscordantPairEvidence {sample,contig:name,position,startStrand,endContig,endPosition,endStrand:flags[0]!=0})
}

pub(crate) fn encode(f: &DiscordantPairEvidence, w: &mut Writer) -> HtsResult<()> {
    let s=w.getSampleIndex(&f.sample)?;
    let c=w.getContigIndex(&f.contig)?;
    let end=w.getContigIndex(&f.endContig)?;
    w.write(c,f.position,f.position,|out| {
        for value in [s,c,f.position] { out.write_all(&value.to_be_bytes())?; }
        out.write_all(&[u8::from(f.startStrand)])?;
        out.write_all(&end.to_be_bytes())?;
        out.write_all(&f.endPosition.to_be_bytes())?;
        out.write_all(&[u8::from(f.endStrand)])
    })
}
