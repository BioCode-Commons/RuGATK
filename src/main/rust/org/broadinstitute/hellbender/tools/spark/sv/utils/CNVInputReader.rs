//! Load one sample of copy-number calls using the read header's sequence indices.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_annotation_utils::getSampleId,
    sv_interval::SVInterval,
    sv_vcf_reader::{withVariantSource, LabeledSVIntervalTree},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMFileHeader,
    variant::{
        variantcontext::{GenotypesContext, VariantContext, VariantContextBuilder},
        vcf::{VCFHeader, VCFReader},
    },
};
use std::collections::BTreeMap;

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3,format!("java.lang.IllegalStateException: {message}"))
}

fn validateCNVcallDataSource(
    headerForReads: &SAMFileHeader, sampleId: Option<&str>, cnvCallHeader: &VCFHeader,
) -> HtsResult<()> {
    let samples = cnvCallHeader.getSampleNamesInOrder().unwrap_or_default();
    if samples.len() != 1 {
        return Err(invalid("CNV call VCF should be single sample"));
    }
    if Some(samples[0].as_str()) != sampleId {
        return Err(invalid(format!(
            "CNV call VCF does not contain calls for sample {}",sampleId.unwrap_or("null")
        )));
    }
    let dict = cnvCallHeader.getSequenceDictionary().map_err(user)?
        .ok_or_else(|| invalid("CNV calls file does not have a valid sequence dictionary"))?;
    if !dict.isSameDictionary(Some(headerForReads.getSequenceDictionary())).map_err(user)? {
        return Err(invalid("CNV calls file does not have the same sequence dictionary as the read evidence"));
    }
    Ok(())
}

pub fn loadCNVCalls(
    cnvCallsFile: Option<&str>, headerForReads: &SAMFileHeader,
) -> HtsResult<LabeledSVIntervalTree<VariantContext>> {
    let path = cnvCallsFile.ok_or_else(|| invalid("Can't load null CNV calls file"))?;
    withVariantSource(path, |dataSource| {
        let sampleId = getSampleId(headerForReads)?;
        validateCNVcallDataSource(headerForReads, sampleId, dataSource.getFileHeader())?;
        let mut cnvCallTree = BTreeMap::new();
        for record in dataSource.iterator().map_err(user)? {
            let vc = record.map_err(user)?;
            // Force lazy genotype decoding before storing the context.
            let gt = vc.getGenotype(sampleId).map_err(user)?.cloned()
                .ok_or_else(|| invalid("Missing genotype in single-sample CNV call"))?;
            let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
            builder.genotypes(GenotypesContext::fromGenotypes(vec![gt]));
            let vc = builder.makeOwned().map_err(user)?;
            let interval = SVInterval::new(
                headerForReads.getSequenceIndex(vc.getContig()), vc.getStart(), vc.getEnd(),
            )?;
            cnvCallTree.insert(interval,vc);
        }
        Ok(LabeledSVIntervalTree::new(cnvCallTree))
    })
}
