//! GATKSVVCFHeaderLines, using the 4.7.0.0 constants, types and descriptions.
//! The upstream LinkedHashMap registers LINK twice. The final value occupies
//! the first insertion's slot. HTSJDK sorts the lines when emitting a VCF.
#![allow(non_snake_case)]
use crate::gatksv_vcf_constants as C;
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeaderLineCount as Count,
    VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFSimpleHeaderLine,
};
use std::sync::LazyLock;

pub fn getSymbAltAlleleLine(id: &str) -> Option<&'static VCFSimpleHeaderLine> {
    getSymbAltAlleleLines().iter().find(|line| line.getID() == id)
}
pub fn getSymbAltAlleleLines() -> &'static [VCFSimpleHeaderLine] {
    static LINES: LazyLock<Vec<VCFSimpleHeaderLine>> = LazyLock::new(|| {
        vec![
            VCFSimpleHeaderLine::new("ALT", C::SYMB_ALT_STRING_INV,
                "Inversion of reference sequence").expect("GATK SV header definition"),
            VCFSimpleHeaderLine::new("ALT", C::SYMB_ALT_STRING_DEL,
                "Deletion relative to the reference").expect("GATK SV header definition"),
            VCFSimpleHeaderLine::new("ALT", C::SYMB_ALT_STRING_INS,
                "Insertion of novel sequence relative to the reference").expect("GATK SV header definition"),
            VCFSimpleHeaderLine::new("ALT", C::SYMB_ALT_STRING_DUP,
                "Region of elevated copy number relative to the reference").expect("GATK SV header definition"),
            VCFSimpleHeaderLine::new("ALT", C::SYMB_ALT_STRING_INVDUP,
                "Region of elevated copy number relative to the reference, with some copies inverted").expect("GATK SV header definition"),
            VCFSimpleHeaderLine::new("ALT", C::CPX_SV_SYB_ALT_ALLELE_STR,
                "Complex rearrangement of reference sequence").expect("GATK SV header definition"),
        ]
    });
    &LINES
}

pub fn getInfoLine(id: &str) -> Option<&'static VCFInfoHeaderLine> {
    getInfoLines().iter().find(|line| line.getID() == id)
}
pub fn getInfoLines() -> &'static [VCFInfoHeaderLine] {
    static LINES: LazyLock<Vec<VCFInfoHeaderLine>> = LazyLock::new(|| {
        vec![
            VCFInfoHeaderLine::new(C::SVTYPE, 1, Type::String,
                "Type of structural variant").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::SVLEN, Count::UNBOUNDED, Type::Integer,
                "Difference in length between REF and ALT alleles").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::SEQ_ALT_HAPLOTYPE, Count::A, Type::Character,
                "Alt haplotype sequence, one per alt allele").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::INSERTED_SEQUENCE, Count::UNBOUNDED, Type::String,
                "Inserted sequence at the breakpoint").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::INSERTED_SEQUENCE_LENGTH, Count::A, Type::Integer,
                "Length of inserted sequence (note for duplication records, this does not count the extra copies of the duplicated sequence)").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::INSERTED_SEQUENCE_MAPPINGS, Count::UNBOUNDED, Type::String,
                "Alignments of inserted sequence").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::HOMOLOGY, Count::UNBOUNDED, Type::String,
                "Sequence of base pair identical micro-homology at event breakpoints").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::HOMOLOGY_LENGTH, 1, Type::Integer,
                "Length of base pair identical micro-homology at event breakpoints").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::READ_PAIR_SUPPORT, 1, Type::Integer,
                "Number of discordant read pairs supporting the variant").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::SPLIT_READ_SUPPORT, 1, Type::Integer,
                "Number of split read supplementary mappings supporting the variant").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::EXTERNAL_CNV_CALLS, 1, Type::String,
                "Comma-delimited list of external copy number calls that overlap with this variant in format ID:CN:CNQ").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::LINK, Count::UNBOUNDED, Type::String,
                "ID(s) of other variants that are linked to this record, i.e. they constitute a larger more complex variant").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CONTIG_NAMES, Count::UNBOUNDED, Type::String,
                "Name of local assembly contigs supporting this variant, formatted as \"asm%06d:tig%05d\"").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::TOTAL_MAPPINGS, 1, Type::Integer,
                "Number of local assembly contigs supporting the variant, i.e. number of entries in CTG_NAMES").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::MAPPING_QUALITIES, Count::UNBOUNDED, Type::Integer,
                "Mapping qualities of the contig alignments that support the variant").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::HQ_MAPPINGS, 1, Type::Integer,
                "Number of high-quality contig alignments that support the variant").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::ALIGN_LENGTHS, Count::UNBOUNDED, Type::Integer,
                "Minimum lengths of the flanking aligned region from each contig alignment").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::MAX_ALIGN_LENGTH, 1, Type::Integer,
                "Maximum of the values listed in ALIGN_LENGTHS").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CTG_GOOD_NONCANONICAL_MAPPING, Count::UNBOUNDED, Type::String,
                "Good mapping of evidence contigs as listed in CTG_NAMES to non-canonical reference chromosomes that could potentially offer better explanation of the assembly contig without the SV record. One for each evidence assembly contig, if available; otherwise a \".\". If no evidence contig has such mapping, this annotation is omitted for the record.").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::BND_MATEID_STR, Count::UNBOUNDED, Type::String,
                "ID(s) for mate(s) of a BND record").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::IMPRECISE, 0, Type::Flag,
                "Imprecise structural variation").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CIPOS, 2, Type::Integer,
                "Confidence interval around POS for imprecise variants").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CIEND, 2, Type::Integer,
                "Confidence interval around END for imprecise variants").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::INV33, 0, Type::Flag,
                "Whether the event represents a 3' to 5' breakpoint").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::INV55, 0, Type::Flag,
                "Whether the event represents a 5' to 3' breakpoint").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_REPEAT_UNIT_REF_SPAN, 1, Type::String,
                "Reference span of the suspected repeated unit in a tandem duplication").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_SEQ_CIGARS, Count::UNBOUNDED, Type::String,
                "CIGARs of the repeated sequence on the locally-assembled contigs when aligned to DUP_REPEAT_UNIT_REF_SPAN (currently only available for repeats when DUP_ANNOTATIONS_IMPRECISE is false)").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUPLICATION_NUMBERS, Count::R, Type::Integer,
                "Number of times the sequence is duplicated on reference and on the alternate alleles").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_ANNOTATIONS_IMPRECISE, 0, Type::Flag,
                "Whether the duplication annotations are from an experimental optimization procedure").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_IMPRECISE_AFFECTED_RANGE, Count::UNBOUNDED, Type::String,
                "Affected reference range for duplications annotated with the flag DUP_ANNOTATIONS_IMPRECISE").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_ORIENTATIONS, Count::A, Type::String,
                "Orientations of the duplicated sequence on alt allele relative to the copy on ref; one group for each alt allele (currently only available for inverted duplication variants)").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_TAN_CONTRACTION_STRING, 0, Type::Flag,
                "Tandem repeats contraction compared to reference").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::DUP_TAN_EXPANSION_STRING, 0, Type::Flag,
                "Tandem repeats expansion compared to reference").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CPX_EVENT_ALT_ARRANGEMENTS, Count::UNBOUNDED, Type::String,
                "For CPX variants only; specifies how reference segments given in SEGMENTS are re-arranged").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CPX_SV_REF_SEGMENTS, Count::UNBOUNDED, Type::String,
                "For CPX variants only; segments of reference that are rearranged").expect("GATK SV header definition"),
            VCFInfoHeaderLine::new(C::CPX_EVENT_KEY, Count::UNBOUNDED, Type::String,
                "ID(s) of CPX(s) events from which current simple variant record is extracted").expect("GATK SV header definition"),
        ]
    });
    &LINES
}

pub fn getFormatLine(id: &str) -> Option<&'static VCFFormatHeaderLine> {
    getFormatLines().iter().find(|line| line.getID() == id)
}
pub fn getFormatLines() -> &'static [VCFFormatHeaderLine] {
    static LINES: LazyLock<Vec<VCFFormatHeaderLine>> = LazyLock::new(|| {
        vec![
            VCFFormatHeaderLine::new(C::COPY_NUMBER_FORMAT, 1, Type::Integer,
                "Copy number genotype for imprecise events").expect("GATK SV header definition"),
            VCFFormatHeaderLine::new(C::COPY_NUMBER_QUALITY_FORMAT, 1, Type::Float,
                "Copy number genotype quality for imprecise events").expect("GATK SV header definition"),
        ]
    });
    &LINES
}

pub fn getFilterLine(id: &str) -> Option<&'static VCFFilterHeaderLine> {
    getFilterLines().iter().find(|line| line.getID() == id)
}
pub fn getFilterLines() -> &'static [VCFFilterHeaderLine] {
    static LINES: LazyLock<Vec<VCFFilterHeaderLine>> = LazyLock::new(|| {
        vec![
            VCFFilterHeaderLine::new(C::ASSEMBLY_BASED_VARIANT_MQ_FILTER_KEY,
                "Assembly evidence based record that whose maximum value specified in MAPPING_QUALITIES is lower than user specified threshold").expect("GATK SV header definition"),
            VCFFilterHeaderLine::new(C::ASSEMBLY_BASED_VARIANT_ALN_LENGTH_FILTER_KEY,
                "Assembly evidence based record that whose MAPPING_QUALITIES value is lower than user specified threshold").expect("GATK SV header definition"),
            VCFFilterHeaderLine::new(C::LOW_QS_SCORE_FILTER_KEY,
                "Depth-only copy number record whose QS value is lower than user specified threshold").expect("GATK SV header definition"),
            VCFFilterHeaderLine::new(C::FREQUENCY_FILTER_KEY,
                "Depth-only copy number record whose AF value is higher than user specified threshold").expect("GATK SV header definition"),
        ]
    });
    &LINES
}
