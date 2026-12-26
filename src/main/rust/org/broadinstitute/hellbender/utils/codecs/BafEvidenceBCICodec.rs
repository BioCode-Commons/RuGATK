//! BafEvidenceBCICodec.java. DataInputStream and DataOutputStream use big-endian fields.
#![allow(non_snake_case)]
use crate::{
    abstract_evidence_sort_merger::{contig, sample, validateVersion},
    block_compressed_interval_stream::{readInt, Reader, Writer},
    failure::HtsResult, baf_evidence::BafEvidence, variant_walker::native::user,
};
use std::io::{Read, Write};

pub(crate) fn decode(r: &mut Reader) -> HtsResult<BafEvidence> {
    validateVersion(r, "baf.bci")?;
    let sample=sample(r)?;
    let contig=contig(r)?;
    let position=readInt(&mut r.stream).map_err(user)?;
    let mut raw=[0;8]; r.stream.read_exact(&mut raw).map_err(user)?;
    if position<=0 { return Err(crate::feature_codec::illegal("starting position must be positive")); }
    Ok(BafEvidence {sample,contig,position,value:f64::from_be_bytes(raw)})
}

pub(crate) fn encode(f: &BafEvidence, w: &mut Writer) -> HtsResult<()> {
    let s=w.getSampleIndex(&f.sample)?;
    let c=w.getContigIndex(&f.contig)?;
    w.write(c,f.position,f.position,|out| {
        for value in [s,c,f.position] { out.write_all(&value.to_be_bytes())?; }
        let value=if f.value.is_nan() {f64::NAN}else{f.value};
        out.write_all(&value.to_be_bytes())
    })
}
