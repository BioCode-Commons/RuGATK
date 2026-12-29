//! Native assembly options used by AssemblyBasedCallerUtils.assembleReads.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    haplotype_caller_read_threading_assembler_argument_collection::HaplotypeCallerReadThreadingAssemblerArgumentCollection,
    read_threading_assembler_native::ReadThreadingAssembler,
    smith_waterman::{Parameters, NEW_SW_PARAMETERS, STANDARD_NGS},
};

pub struct AssemblyBasedCallerArgumentCollection {
    pub assemblerArgs: HaplotypeCallerReadThreadingAssemblerArgumentCollection,
    pub dontUseSoftClippedBases: bool,
    pub overrideSoftclipFragmentCheck: bool,
    pub minBaseQualityScore: i8,
    pub softClipLowQualityEnds: bool,
    pub danglingEndSWParameters: Parameters,
    pub haplotypeToReferenceSWParameters: Parameters,
    pub readToHaplotypeSWParameters: Parameters,
}
impl Default for AssemblyBasedCallerArgumentCollection {
    fn default() -> Self {
        Self {
            assemblerArgs: Default::default(),
            dontUseSoftClippedBases: false,
            overrideSoftclipFragmentCheck: false,
            minBaseQualityScore: 10,
            softClipLowQualityEnds: false,
            danglingEndSWParameters: STANDARD_NGS,
            haplotypeToReferenceSWParameters: NEW_SW_PARAMETERS,
            readToHaplotypeSWParameters: crate::smith_waterman::ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS,
        }
    }
}
impl AssemblyBasedCallerArgumentCollection {
    pub fn createReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let mut engine = self.assemblerArgs.makeReadThreadingAssembler()?;
        engine.minBaseQualityToUseInAssembly = self.minBaseQualityScore;
        Ok(engine)
    }
    pub fn getDanglingEndSWParameters(&self) -> Parameters {
        self.danglingEndSWParameters
    }
    pub fn getHaplotypeToReferenceSWParameters(&self) -> Parameters {
        self.haplotypeToReferenceSWParameters
    }
    /// SWParameters validates in its constructor, before the first read.
    pub fn getReadToHaplotypeSWParameters(&self) -> HtsResult<Parameters> {
        let p = self.readToHaplotypeSWParameters;
        let bad = if p.match_value < 0 {
            Some(("matchValue", ">=", p.match_value))
        } else if p.mismatch_penalty > 0 {
            Some(("mismatchPenalty", "<=", p.mismatch_penalty))
        } else if p.gap_open_penalty > 0 {
            Some(("gapOpenPenalty", "<=", p.gap_open_penalty))
        } else if p.gap_extend_penalty > 0 {
            Some(("gapExtendPenalty", "<=", p.gap_extend_penalty))
        } else {
            None
        };
        if let Some((name, op, value)) = bad {
            return Err(crate::queryname_sam::exception(
                "java.lang.IllegalArgumentException",
                format!("{name} must be {op} 0 but was passed as {value}"),
            ));
        }
        Ok(p)
    }
}
