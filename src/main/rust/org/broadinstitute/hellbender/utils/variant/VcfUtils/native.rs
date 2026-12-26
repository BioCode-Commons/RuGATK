//! Reference-dependent header construction for native VariantWalkers.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::{ASSEMBLY_NAME_KEY, CONTIG_ID_KEY, CONTIG_LENGTH_KEY},
    variant_walker::native::user, variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::vcf::{VCFContigHeaderLine, VCFHeaderFields, VCFHeaderLine, VCFMetadataLine},
};

pub fn updateHeaderContigLines(mut lines:Vec<VCFMetadataLine>, reference:&HtsPath,
    dictionary:&SAMSequenceDictionary, referenceNameOnly:bool) -> HtsResult<Vec<VCFMetadataLine>> {
    lines.retain(|line| !matches!(line,VCFMetadataLine::Contig(_)) && line.getKey() != "reference");
    let file = reference.toPath().map_err(user)?.file_name().and_then(|s| s.to_str())
        .ok_or_else(||internal("Missing reference file name"))?;
    for record in dictionary.getSequences() {
        let mut fields = VCFHeaderFields::new();
        fields.insert(CONTIG_ID_KEY,record.getSequenceName().ok_or_else(||internal("Unnamed contig"))?);
        fields.insert(CONTIG_LENGTH_KEY,record.getSequenceLength().to_string());
        fields.insert(ASSEMBLY_NAME_KEY,file);
        lines.push(VCFContigHeaderLine::fromFields(fields,record.getSequenceIndex()).map_err(internal)?.into());
    }
    let value = if referenceNameOnly {
        file.rsplit_once('.').map_or(file,|(stem,_)|stem)
    } else {
        reference.getURI()
    };
    lines.push(VCFHeaderLine::new("reference",value).map_err(internal)?.into());
    Ok(lines)
}
