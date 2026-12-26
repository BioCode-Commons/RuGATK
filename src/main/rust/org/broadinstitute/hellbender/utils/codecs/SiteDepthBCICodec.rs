//! SiteDepthBCICodec.java. DataInputStream and DataOutputStream use big-endian fields.
#![allow(non_snake_case)]
use crate::{
    abstract_evidence_sort_merger::{contig, sample, validateVersion},
    block_compressed_interval_stream::{readInt, Reader, Writer},
    failure::HtsResult, site_depth::SiteDepth, variant_walker::native::user,
};
use std::io::{Write};

pub(crate) fn decode(r: &mut Reader) -> HtsResult<SiteDepth> {
    validateVersion(r, "bci")?;
    let contig=contig(r)?;
    let position=readInt(&mut r.stream).map_err(user)?;
    let sample=sample(r)?;
    let mut depths=[0;4];
    for slot in &mut depths { *slot=readInt(&mut r.stream).map_err(user)?; }
    if position<=0 { return Err(crate::feature_codec::illegal("starting position must be positive")); }
    if depths.iter().any(|&d| d < 0) { return Err(crate::feature_codec::illegal("depth must be non-negative")); }
    Ok(SiteDepth { sample,contig,position,depths })
}

pub(crate) fn encode(f: &SiteDepth, w: &mut Writer) -> HtsResult<()> {
    let s=w.getSampleIndex(&f.sample)?;
    let c=w.getContigIndex(&f.contig)?;
    w.write(c,f.position,f.position,|out| {
        for value in [c,f.position,s].into_iter().chain(f.depths) { out.write_all(&value.to_be_bytes())?; }
        Ok(())
    })
}
