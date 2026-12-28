//! SAM-backed IUPACReadTransformer. GATKRead.getBases() returns a copy,
//! so an invalid byte must not leave a partially converted input read.
#![allow(non_snake_case)]
use crate::{
    base_utils::{convertIUPACtoN, isNBase, isNucleotide},
    failure::{Failure, HtsResult},
    queryname_sam::sam_error,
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
        self.applyWithWarnings(read, true, warn)
    }

    pub(crate) fn applyWithWarnings(
        &mut self, read: &mut SAMRecord, enabled: bool, warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        // Decode before any read filter. A truncated BAM frame is an error
        // even when the original mapping quality would reject the read.
        let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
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
            // OneShotLogger evaluates its message supplier only once and
            // only when warnings are enabled. Defer read-name decoding too.
            if !self.warned && enabled {
                let name = read.tryGetReadName().map_err(sam_error)?.unwrap_or("null");
                let mut message = format!("At least one read contains IUPAC bases that have been transformed.  Read {name} contains: [");
                let mut separator = "";
                for &base in &bases[first..] {
                    if !isNucleotide(base) && !isNBase(base) {
                        message.push_str(separator);
                        // Java's (char)(int)(byte) first widens the signed byte.
                        message.push(char::from_u32((base as i8 as u16) as u32).unwrap());
                        separator = ", ";
                    }
                }
                message.push(']');
                warn(&message);
            }
            self.warned = true;
            read.setReadBases(converted);
        }
        Ok(())
    }
}
