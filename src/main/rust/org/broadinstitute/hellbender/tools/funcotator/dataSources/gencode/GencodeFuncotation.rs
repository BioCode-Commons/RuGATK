use super::Tx;
/// Transcript-specific fields. The reference sequence, GC and alleles are shared.
#[derive(Default)]
pub(in crate::funcotate_segments) struct GencodeFuncotation<'a> {
    pub tx: Option<&'a Tx>,
    pub classification: &'static str,
    pub secondary: &'static str,
    pub exon: String,
    pub position: String,
    pub cdna: String,
    pub codon: String,
    /// Java distinguishes a missing protein change from an empty one
    /// when condensing the annotation of a second transcript.
    pub protein: Option<String>,
}
impl<'a> GencodeFuncotation<'a> {
    pub fn id(&self) -> &'a str {
        self.tx.map_or("no_transcript", |tx| &tx.id)
    }
    pub fn gene(&self) -> &'a str {
        self.tx.map_or("Unknown", |tx| &tx.name)
    }
    pub fn strand(&self) -> &'static str {
        self.tx.map_or("", |t| if t.reverse { "-" } else { "+" })
    }
    pub fn is_flank(&self) -> bool {
        matches!(
            self.classification,
            "FIVE_PRIME_FLANK" | "THREE_PRIME_FLANK"
        )
    }
    pub fn condense(&self) -> String {
        if self.tx.is_none() {
            return "IGR_ANNOTATON".to_owned();
        }
        let mut result = format!("{}_{}_{}", self.gene(), self.id(), self.classification);
        if let Some(protein) = &self.protein {
            if self.classification != "INTRON" && self.secondary != "INTRON" {
                result.push('_');
                result.push_str(protein);
            }
        }
        result
    }
    pub fn severity(&self) -> i32 {
        match self.classification {
            "INTRON" => 10,
            "FIVE_PRIME_UTR" | "THREE_PRIME_UTR" => 6,
            "IGR" => 20,
            "FIVE_PRIME_FLANK" => 15,
            "THREE_PRIME_FLANK" => 16,
            "SILENT" => 5,
            "SPLICE_SITE" | "RNA" | "LINCRNA" => 4,
            "START_CODON_SNP" | "START_CODON_INS" | "START_CODON_DEL" => 3,
            "FRAME_SHIFT_INS" | "FRAME_SHIFT_DEL" => 2,
            "MISSENSE" | "IN_FRAME_INS" | "IN_FRAME_DEL" | "DE_NOVO_START_IN_FRAME" => 1,
            "DE_NOVO_START_OUT_FRAME" => 0,
            "NONSENSE" | "NONSTOP" => 0,
            _ => 99,
        }
    }
}
