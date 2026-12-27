//! Group state during AbstractGtfCodec.decode. Transcript order is insertion
//! order; the first transcript has ordinal one in the leaf projection.
use super::GencodeGtfFeature;

#[derive(Default)]
pub(super) struct GencodeGtfGeneFeature {
    pub(super) gene: Option<GencodeGtfFeature>,
    transcripts: Vec<GencodeGtfFeature>,
}

impl GencodeGtfGeneFeature {
    pub(super) fn addTranscript(&mut self, transcript: GencodeGtfFeature) {
        self.transcripts.push(transcript);
    }

    pub(super) fn getTranscripts(&self) -> &[GencodeGtfFeature] {
        &self.transcripts
    }

    pub(super) fn into_parts(self) -> (Option<GencodeGtfFeature>, Vec<GencodeGtfFeature>) {
        (self.gene, self.transcripts)
    }
}
