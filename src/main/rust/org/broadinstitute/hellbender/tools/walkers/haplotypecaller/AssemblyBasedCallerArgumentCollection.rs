//! Native assembly options used by AssemblyBasedCallerUtils.assembleReads.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    haplotype_caller_read_threading_assembler_argument_collection::HaplotypeCallerReadThreadingAssemblerArgumentCollection,
    read_threading_assembler_native::ReadThreadingAssembler,
    smith_waterman::{Parameters, NEW_SW_PARAMETERS, STANDARD_NGS},
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub struct AssemblyBasedCallerArgumentCollection {
    pub assemblerArgs: HaplotypeCallerReadThreadingAssemblerArgumentCollection,
    pub dontUseSoftClippedBases: bool,
    pub overrideSoftclipFragmentCheck: bool,
    pub minBaseQualityScore: i8,
    pub softClipLowQualityEnds: bool,
    pub smithWatermanImplementation: crate::smith_waterman::Implementation,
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
            smithWatermanImplementation: Default::default(),
            danglingEndSWParameters: STANDARD_NGS,
            haplotypeToReferenceSWParameters: NEW_SW_PARAMETERS,
            readToHaplotypeSWParameters:
                crate::smith_waterman::ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS,
        }
    }
}
impl AssemblyBasedCallerArgumentCollection {
    const SW_ARGUMENTS: [[&'static str; 4]; 3] = [
        [
            "smith-waterman-dangling-end-match-value",
            "smith-waterman-dangling-end-mismatch-penalty",
            "smith-waterman-dangling-end-gap-open-penalty",
            "smith-waterman-dangling-end-gap-extend-penalty",
        ],
        [
            "smith-waterman-haplotype-to-reference-match-value",
            "smith-waterman-haplotype-to-reference-mismatch-penalty",
            "smith-waterman-haplotype-to-reference-gap-open-penalty",
            "smith-waterman-haplotype-to-reference-gap-extend-penalty",
        ],
        [
            "smith-waterman-read-to-haplotype-match-value",
            "smith-waterman-read-to-haplotype-mismatch-penalty",
            "smith-waterman-read-to-haplotype-gap-open-penalty",
            "smith-waterman-read-to-haplotype-gap-extend-penalty",
        ],
    ];
    pub(crate) fn smithWatermanArguments() -> impl Iterator<Item = ArgumentSpec<'static>> {
        Self::SW_ARGUMENTS
            .into_iter()
            .flatten()
            .map(|name| ArgumentSpec::new(name, "", false, false))
    }
    /// Validate all three sets before traversal, even for regions without active sites.
    pub(crate) fn bindSmithWatermanArguments(
        &mut self,
        args: &ParsedArguments<'_>,
    ) -> HtsResult<()> {
        let sets = [
            &mut self.danglingEndSWParameters,
            &mut self.haplotypeToReferenceSWParameters,
            &mut self.readToHaplotypeSWParameters,
        ];
        for (keys, scores) in Self::SW_ARGUMENTS.into_iter().zip(sets) {
            let fields = [
                &mut scores.match_value,
                &mut scores.mismatch_penalty,
                &mut scores.gap_open_penalty,
                &mut scores.gap_extend_penalty,
            ];
            for (index, (key, field)) in keys.into_iter().zip(fields).enumerate() {
                let value = crate::assembly_region_argument_collection::integer(args, key, *field)?;
                if (index == 0 && value < 0) || (index != 0 && value > 0) {
                    let bound = if index == 0 { "minimum" } else { "maximum" };
                    return Err(crate::failure::Failure(
                        1,
                        format!("Argument {key} has a bad value: {value}. {bound} allowed value 0"),
                    ));
                }
                *field = value;
            }
        }
        Ok(())
    }
    pub fn createReadThreadingAssembler(&self) -> HtsResult<ReadThreadingAssembler> {
        let mut engine = self.assemblerArgs.makeReadThreadingAssembler()?;
        engine.minBaseQualityToUseInAssembly = self.minBaseQualityScore;
        engine.smithWatermanImplementation = self.smithWatermanImplementation.checked()?;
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
