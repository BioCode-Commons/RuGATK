//! SnpEff effect names and the parent relation used by VariantEval.
#![allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub(super) enum EffectType {
    SPLICE_SITE_ACCEPTOR,
    SPLICE_SITE_DONOR,
    START_LOST,
    EXON_DELETED,
    FRAME_SHIFT,
    STOP_GAINED,
    STOP_LOST,
    NON_SYNONYMOUS_CODING,
    CODON_CHANGE,
    CODON_INSERTION,
    CODON_CHANGE_PLUS_CODON_INSERTION,
    CODON_DELETION,
    CODON_CHANGE_PLUS_CODON_DELETION,
    UTR_5_DELETED,
    UTR_3_DELETED,
    SYNONYMOUS_START,
    NON_SYNONYMOUS_START,
    START_GAINED,
    SYNONYMOUS_CODING,
    SYNONYMOUS_STOP,
    NON_SYNONYMOUS_STOP,
    NONE,
    CHROMOSOME,
    CUSTOM,
    CDS,
    GENE,
    TRANSCRIPT,
    EXON,
    INTRON_CONSERVED,
    UTR_5_PRIME,
    UTR_3_PRIME,
    DOWNSTREAM,
    INTRAGENIC,
    INTERGENIC,
    INTERGENIC_CONSERVED,
    UPSTREAM,
    REGULATION,
    INTRON,
}

impl EffectType {
    pub(super) fn valueOf(name: &str) -> Option<Self> {
        Some(match name {
            "SPLICE_SITE_ACCEPTOR" => Self::SPLICE_SITE_ACCEPTOR,
            "SPLICE_SITE_DONOR" => Self::SPLICE_SITE_DONOR,
            "START_LOST" => Self::START_LOST,
            "EXON_DELETED" => Self::EXON_DELETED,
            "FRAME_SHIFT" => Self::FRAME_SHIFT,
            "STOP_GAINED" => Self::STOP_GAINED,
            "STOP_LOST" => Self::STOP_LOST,
            "NON_SYNONYMOUS_CODING" => Self::NON_SYNONYMOUS_CODING,
            "CODON_CHANGE" => Self::CODON_CHANGE,
            "CODON_INSERTION" => Self::CODON_INSERTION,
            "CODON_CHANGE_PLUS_CODON_INSERTION" => Self::CODON_CHANGE_PLUS_CODON_INSERTION,
            "CODON_DELETION" => Self::CODON_DELETION,
            "CODON_CHANGE_PLUS_CODON_DELETION" => Self::CODON_CHANGE_PLUS_CODON_DELETION,
            "UTR_5_DELETED" => Self::UTR_5_DELETED,
            "UTR_3_DELETED" => Self::UTR_3_DELETED,
            "SYNONYMOUS_START" => Self::SYNONYMOUS_START,
            "NON_SYNONYMOUS_START" => Self::NON_SYNONYMOUS_START,
            "START_GAINED" => Self::START_GAINED,
            "SYNONYMOUS_CODING" => Self::SYNONYMOUS_CODING,
            "SYNONYMOUS_STOP" => Self::SYNONYMOUS_STOP,
            "NON_SYNONYMOUS_STOP" => Self::NON_SYNONYMOUS_STOP,
            "NONE" => Self::NONE,
            "CHROMOSOME" => Self::CHROMOSOME,
            "CUSTOM" => Self::CUSTOM,
            "CDS" => Self::CDS,
            "GENE" => Self::GENE,
            "TRANSCRIPT" => Self::TRANSCRIPT,
            "EXON" => Self::EXON,
            "INTRON_CONSERVED" => Self::INTRON_CONSERVED,
            "UTR_5_PRIME" => Self::UTR_5_PRIME,
            "UTR_3_PRIME" => Self::UTR_3_PRIME,
            "DOWNSTREAM" => Self::DOWNSTREAM,
            "INTRAGENIC" => Self::INTRAGENIC,
            "INTERGENIC" => Self::INTERGENIC,
            "INTERGENIC_CONSERVED" => Self::INTERGENIC_CONSERVED,
            "UPSTREAM" => Self::UPSTREAM,
            "REGULATION" => Self::REGULATION,
            "INTRON" => Self::INTRON,
            _ => return None,
        })
    }

    // Each child in the GATK hierarchy has at most one parent.
    const fn parent(self) -> Option<Self> {
        match self {
            Self::UPSTREAM => Some(Self::INTERGENIC),
            Self::DOWNSTREAM => Some(Self::INTERGENIC),
            Self::INTERGENIC_CONSERVED => Some(Self::INTERGENIC),
            Self::INTRON_CONSERVED => Some(Self::INTRON),
            Self::SPLICE_SITE_ACCEPTOR => Some(Self::INTRON),
            Self::SPLICE_SITE_DONOR => Some(Self::INTRON),
            Self::EXON_DELETED => Some(Self::CDS),
            Self::SYNONYMOUS_CODING => Some(Self::CDS),
            Self::NON_SYNONYMOUS_CODING => Some(Self::CDS),
            Self::SYNONYMOUS_STOP => Some(Self::SYNONYMOUS_CODING),
            Self::SYNONYMOUS_START => Some(Self::SYNONYMOUS_CODING),
            Self::START_LOST => Some(Self::NON_SYNONYMOUS_CODING),
            Self::STOP_GAINED => Some(Self::NON_SYNONYMOUS_CODING),
            Self::STOP_LOST => Some(Self::NON_SYNONYMOUS_CODING),
            Self::CODON_CHANGE => Some(Self::NON_SYNONYMOUS_CODING),
            Self::CODON_INSERTION => Some(Self::NON_SYNONYMOUS_CODING),
            Self::CODON_DELETION => Some(Self::NON_SYNONYMOUS_CODING),
            Self::CODON_CHANGE_PLUS_CODON_DELETION => Some(Self::NON_SYNONYMOUS_CODING),
            Self::CODON_CHANGE_PLUS_CODON_INSERTION => Some(Self::NON_SYNONYMOUS_CODING),
            Self::FRAME_SHIFT => Some(Self::NON_SYNONYMOUS_CODING),
            Self::UTR_5_DELETED => Some(Self::UTR_5_PRIME),
            Self::UTR_3_DELETED => Some(Self::UTR_3_PRIME),
            Self::START_GAINED => Some(Self::UTR_5_PRIME),
            Self::UTR_5_PRIME => Some(Self::EXON),
            Self::UTR_3_PRIME => Some(Self::EXON),
            Self::CDS => Some(Self::EXON),
            Self::INTRON => Some(Self::TRANSCRIPT),
            Self::EXON => Some(Self::TRANSCRIPT),
            Self::TRANSCRIPT => Some(Self::GENE),
            Self::REGULATION => Some(Self::GENE),
            Self::GENE => Some(Self::CHROMOSOME),
            Self::INTERGENIC => Some(Self::CHROMOSOME),
            _ => None,
        }
    }
    const fn getAncestorSet(self) -> u64 {
        let mut next = Some(self);
        let mut result = 0;
        while let Some(t) = next {
            result |= 1u64 << (t as u8);
            next = t.parent();
        }
        result
    }
}

// The table is constant, including the self edge for each effect.
pub(super) fn isSubTypeOf(childEffect: EffectType, parentEffect: EffectType) -> bool {
    const ANCESTORS: [u64; 38] = [
        EffectType::SPLICE_SITE_ACCEPTOR.getAncestorSet(),
        EffectType::SPLICE_SITE_DONOR.getAncestorSet(),
        EffectType::START_LOST.getAncestorSet(),
        EffectType::EXON_DELETED.getAncestorSet(),
        EffectType::FRAME_SHIFT.getAncestorSet(),
        EffectType::STOP_GAINED.getAncestorSet(),
        EffectType::STOP_LOST.getAncestorSet(),
        EffectType::NON_SYNONYMOUS_CODING.getAncestorSet(),
        EffectType::CODON_CHANGE.getAncestorSet(),
        EffectType::CODON_INSERTION.getAncestorSet(),
        EffectType::CODON_CHANGE_PLUS_CODON_INSERTION.getAncestorSet(),
        EffectType::CODON_DELETION.getAncestorSet(),
        EffectType::CODON_CHANGE_PLUS_CODON_DELETION.getAncestorSet(),
        EffectType::UTR_5_DELETED.getAncestorSet(),
        EffectType::UTR_3_DELETED.getAncestorSet(),
        EffectType::SYNONYMOUS_START.getAncestorSet(),
        EffectType::NON_SYNONYMOUS_START.getAncestorSet(),
        EffectType::START_GAINED.getAncestorSet(),
        EffectType::SYNONYMOUS_CODING.getAncestorSet(),
        EffectType::SYNONYMOUS_STOP.getAncestorSet(),
        EffectType::NON_SYNONYMOUS_STOP.getAncestorSet(),
        EffectType::NONE.getAncestorSet(),
        EffectType::CHROMOSOME.getAncestorSet(),
        EffectType::CUSTOM.getAncestorSet(),
        EffectType::CDS.getAncestorSet(),
        EffectType::GENE.getAncestorSet(),
        EffectType::TRANSCRIPT.getAncestorSet(),
        EffectType::EXON.getAncestorSet(),
        EffectType::INTRON_CONSERVED.getAncestorSet(),
        EffectType::UTR_5_PRIME.getAncestorSet(),
        EffectType::UTR_3_PRIME.getAncestorSet(),
        EffectType::DOWNSTREAM.getAncestorSet(),
        EffectType::INTRAGENIC.getAncestorSet(),
        EffectType::INTERGENIC.getAncestorSet(),
        EffectType::INTERGENIC_CONSERVED.getAncestorSet(),
        EffectType::UPSTREAM.getAncestorSet(),
        EffectType::REGULATION.getAncestorSet(),
        EffectType::INTRON.getAncestorSet(),
    ];
    ANCESTORS[childEffect as usize] & (1u64 << (parentEffect as u8)) != 0
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum EffectFunctionalClass {
    NONE,
    SILENT,
    MISSENSE,
    NONSENSE,
}
impl EffectFunctionalClass {
    pub(super) fn valueOf(name: &str) -> Option<Self> {
        Some(match name {
            "NONE" => Self::NONE,
            "SILENT" => Self::SILENT,
            "MISSENSE" => Self::MISSENSE,
            "NONSENSE" => Self::NONSENSE,
            _ => return None,
        })
    }
    pub(super) fn isHigherPriorityThan(self, other: Self) -> bool {
        self > other
    }
}
