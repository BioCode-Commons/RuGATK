//! SAM-backed IUPACReadTransformer. GATKRead.getBases() returns a copy,
//! so an invalid byte must not leave a partially converted input read.
#![allow(non_snake_case)]
use crate::{
    base_utils::{convertIUPACtoN, isNBase, isNucleotide},
    failure::{Failure, HtsResult},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[derive(Default)]
pub struct IUPACReadTransformer {
    strictMode: bool,
    warned: bool,
}
impl IUPACReadTransformer {
    pub fn new(strictMode: bool) -> Self {
        Self {
            strictMode,
            warned: false,
        }
    }
    pub fn apply(&mut self, read: &mut SAMRecord, warn: &mut impl FnMut(&str)) -> HtsResult<()> {
        let bases = read.getReadBases().unwrap_or_default();
        let Some(first) = bases.iter().position(|&base| {
            !matches!(
                base,
                b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't'
            )
        }) else {
            return Ok(());
        };
        let mut converted = bases.to_vec();
        convertIUPACtoN(&mut converted[first..], self.strictMode, false)
            .map_err(|s| Failure(2, s))?;
        if converted[first..] != bases[first..] {
            if !self.warned {
                let name = read.getReadName().unwrap_or("null");
                let invalid = bases[first..]
                    .iter()
                    .copied()
                    .filter(|&base| !isNucleotide(base) && !isNBase(base))
                    // Java's (char)(int)(byte) first widens the signed byte.
                    .map(|base| {
                        char::from_u32((base as i8 as u16) as u32)
                            .unwrap()
                            .to_string()
                    })
                    .collect::<Vec<_>>()
                    .join(", ");
                warn(&format!("At least one read contains IUPAC bases that have been transformed.  Read {name} contains: [{invalid}]"));
                self.warned = true;
            }
            read.setReadBases(converted);
        }
        Ok(())
    }
}
