//! Per-contig dbSNP membership over inclusive, 1-based VCF spans.
#![allow(non_snake_case)]

use crate::db_snp_variant_type::DbSnpVariantType;
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::vcf::{VCFFileReader, VCFReader},
};
use std::{collections::HashMap, io, path::Path};

pub struct DbSnpBitSetUtil {
    sequenceToBitSet: HashMap<String, Vec<u64>>,
}

#[derive(Default)]
pub struct DbSnpBitSets {
    pub snps: Option<DbSnpBitSetUtil>,
    pub indels: Option<DbSnpBitSetUtil>,
}

impl DbSnpBitSetUtil {
    pub fn new(
        dbSnpFile: &Path,
        sequenceDictionary: Option<&SAMSequenceDictionary>,
    ) -> io::Result<Self> {
        Self::withVariantTypes(dbSnpFile, sequenceDictionary, &[])
    }

    pub fn withVariantTypes(
        dbSnpFile: &Path,
        sequenceDictionary: Option<&SAMSequenceDictionary>,
        variantsToMatch: &[DbSnpVariantType],
    ) -> io::Result<Self> {
        let mut sites = Self {
            sequenceToBitSet: HashMap::new(),
        };
        sites.loadVcf(dbSnpFile, sequenceDictionary, variantsToMatch)?;
        Ok(sites)
    }

    fn loadVcf(
        &mut self,
        dbSnpFile: &Path,
        sequenceDictionary: Option<&SAMSequenceDictionary>,
        variantsToMatch: &[DbSnpVariantType],
    ) -> io::Result<()> {
        let all = variantsToMatch.is_empty();
        let snps = variantsToMatch.contains(&DbSnpVariantType::SNP);
        // Both upstream indel selectors use isIndel(), regardless of direction.
        let indels = variantsToMatch.contains(&DbSnpVariantType::insertion)
            || variantsToMatch.contains(&DbSnpVariantType::deletion);
        let mut variantReader = VCFFileReader::new(dbSnpFile)?;
        let mut variantIterator = variantReader.iterator()?;
        for kv in variantIterator.by_ref() {
            let kv = kv?;
            let contig = kv.getContig();
            let bits = if let Some(bits) = self.sequenceToBitSet.get_mut(contig) {
                bits
            } else {
                let length = match sequenceDictionary {
                    None => kv.getEnd(),
                    Some(dict) => dict
                        .getSequence(contig)
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("Missing sequence dictionary entry for {contig}"),
                            )
                        })?
                        .getSequenceLength(),
                };
                let nBits = length.checked_add(1).filter(|&n| n >= 0).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "Invalid sequence length")
                })?;
                self.sequenceToBitSet
                    .entry(contig.to_owned())
                    .or_insert_with(|| Vec::with_capacity((nBits as usize).div_ceil(64)))
            };
            if all || (snps && kv.isSNP()) || (indels && kv.isIndel()) {
                Self::setRange(bits, kv.getStart(), kv.getEnd())?;
            }
        }
        drop(variantIterator);
        variantReader.close()
    }

    fn setRange(bits: &mut Vec<u64>, start: i32, end: i32) -> io::Result<()> {
        if end < start {
            return Ok(());
        }
        if start < 0 {
            return Err(Self::negative(start));
        }
        let (start, end) = (start as usize, end as usize);
        let (first, last) = (start / 64, end / 64);
        if last >= bits.len() {
            bits.resize(last + 1, 0);
        }
        let lower = u64::MAX << (start % 64);
        let upper = u64::MAX >> (63 - end % 64);
        if first == last {
            bits[first] |= lower & upper;
        } else {
            bits[first] |= lower;
            bits[first + 1..last].fill(u64::MAX);
            bits[last] |= upper;
        }
        Ok(())
    }

    fn negative(pos: i32) -> io::Error {
        io::Error::new(io::ErrorKind::InvalidInput, format!("bitIndex < 0: {pos}"))
    }

    pub fn isDbSnpSite(&self, sequenceName: &str, pos: i32) -> io::Result<bool> {
        let Some(bits) = self.sequenceToBitSet.get(sequenceName) else {
            return Ok(false);
        };
        let p = usize::try_from(pos).map_err(|_| Self::negative(pos))?;
        Ok(bits
            .get(p / 64)
            .is_some_and(|word| word & (1u64 << (p % 64)) != 0))
    }
}
