//! AbstractGtfCodec.decode(LineIterator). HTSJDK AbstractFeatureCodec.decodeLoc
//! delegates to this multi-line gene decoder. Physical positions refer to the
//! first line in each group, even when a record spans hundreds of source lines.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::index_lines::Lines;
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
#[cfg(feature = "jvm-free")]
#[path = "AbstractGtfCodec/native.rs"]
pub(crate) mod native;

trait GtfSource {
    fn peek(&mut self) -> HtsResult<Option<&str>>;
    fn takeLine(&mut self) -> HtsResult<String>;
}
#[cfg(feature = "htsjdk-jni")]
struct JavaLines<'a, 'j, 'e>(&'a mut JNIEnv<'e>, &'a mut Lines<'j>);
#[cfg(feature = "htsjdk-jni")]
impl GtfSource for JavaLines<'_, '_, '_> {
    fn peek(&mut self) -> HtsResult<Option<&str>> { Ok(self.1.peek()) }
    fn takeLine(&mut self) -> HtsResult<String> {
        self.1.take(self.0)?.ok_or_else(||malformed("Unexpected end of GTF input"))
    }
}
#[path = "EnsemblGtfCodec.rs"]
pub mod ensembl;
#[path = "GencodeGtfFeature.rs"]
mod feature;
#[path = "GencodeGtfCodec.rs"]
mod gencode;
use feature::malformed;
pub(crate) use feature::GencodeGtfFeature;
#[path = "GencodeGtfGeneFeature.rs"]
mod gene;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfCDSFeature.rs"]
pub(crate) mod cds;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfStartCodonFeature.rs"]
pub(crate) mod start;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfStopCodonFeature.rs"]
pub(crate) mod stop;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfUTRFeature.rs"]
pub(crate) mod utr;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfSelenocysteineFeature.rs"]
pub(crate) mod selenocysteine;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfExonFeature.rs"]
pub(crate) mod exon;
#[cfg(feature = "jvm-free")]
#[path = "GencodeGtfTranscriptFeature.rs"]
pub(crate) mod transcript;
use gene::GencodeGtfGeneFeature;
#[cfg(feature = "htsjdk-jni")]
pub(crate) use gencode::canDecode as canDecodeGencode;
pub(crate) enum AbstractGtfCodec {
    Gencode {
        version: Option<i32>,
        line_number: usize,
    },
    Ensembl(ensembl::EnsemblGtfCodec),
}
impl AbstractGtfCodec {
    #[cfg(feature = "htsjdk-jni")]
    pub fn readHeader(env: &mut JNIEnv, lines: &mut Lines, is_gencode: bool) -> HtsResult<Self> {
        Self::readHeaderFrom(&mut JavaLines(env, lines), is_gencode)
    }
    fn readHeaderFrom(lines: &mut impl GtfSource, is_gencode: bool) -> HtsResult<Self> {
        if !is_gencode {
            let mut codec = ensembl::EnsemblGtfCodec::default();
            codec.readActualHeader(lines)?;
            return Ok(Self::Ensembl(codec));
        }
        let mut header = Vec::new();
        while lines.peek()?.is_some_and(|s| s.starts_with("##")) {
            header.push(lines.takeLine()?);
        }
        let version = gencode::validateHeader(&header);
        if let Some(v) = version {
            if v < 19 {
                return Err(malformed(format!(
                    "GENCODE GTF Header line 1 has an out-of-date (< v19 version number ({v}): {}",
                    header[0]
                )));
            }
        } else {
            while lines
                .peek()?
                .is_some_and(|s| s.starts_with("##") || s.starts_with("#!"))
            {
                header.push(lines.takeLine()?);
            }
        }
        Ok(Self::Gencode {
            version,
            line_number: header.len() + 1,
        })
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn decode(
        &mut self,
        env: &mut JNIEnv,
        lines: &mut Lines,
    ) -> HtsResult<Option<SimpleInterval>> {
        self.decodeFrom(&mut JavaLines(env, lines))
    }
    fn decodeFrom(&mut self, lines: &mut impl GtfSource) -> HtsResult<Option<SimpleInterval>> {
        Ok(self.decodeGroup::<false>(lines)?.map(|(gene, _)| gene.baseData.pos))
    }

    // GtfToBed also needs the transcript records. Index construction keeps
    // the original coordinate-only path, without retaining transcript data.
    fn decodeGroup<const KEEP_TRANSCRIPTS: bool>(&mut self, lines: &mut impl GtfSource)
        -> HtsResult<Option<(GencodeGtfFeature, Vec<GencodeGtfFeature>)>>
    {
        self.decodeGroupWith::<KEEP_TRANSCRIPTS>(lines, |_, _| {})
    }

    // The annotation walker needs only CDS and UTR features assigned to
    // exons. Earlier callers keep the same coordinate-only projection.
    fn decodeGroupWith<const KEEP_TRANSCRIPTS: bool>(
        &mut self,
        lines: &mut impl GtfSource,
        mut attached: impl FnMut(usize, &GencodeGtfFeature),
    ) -> HtsResult<Option<(GencodeGtfFeature, Vec<GencodeGtfFeature>)>> {
        let mut group=GencodeGtfGeneFeature::default();
        let mut diagnostic = None;
        let mut transcript = false;
        let mut exons = Vec::new();
        let mut leaves = Vec::new();
        let mut flush = false;
        let mut finished = false;
        while let Some(line) = lines.peek()? {
            let (is_comment, order, version) = match self {
                Self::Ensembl(codec) => (
                    codec.isLineCommented(line),
                    codec.getCurrentLineNumber() as usize,
                    None,
                ),
                Self::Gencode {
                    version,
                    line_number,
                } => (line.starts_with("##"), *line_number, *version),
            };
            if is_comment {
                lines.takeLine()?;
                return Ok(None);
            }
            // Once the parent gene is valid, indexing needs only positions
            // and feature kinds. Still parse and validate every child field,
            // retaining full records for malformed-group diagnostics.
            let record = if diagnostic.is_none() && group.gene.is_some() {
                GencodeGtfFeature::createForGroup(line, order, KEEP_TRANSCRIPTS)?
            } else {
                GencodeGtfFeature::create(line, order)?
            };
            match record.kind.as_str() {
                "gene" if group.gene.is_some() => {
                    aggregateRecordsIntoGeneFeature(
                        true,
                        transcript,
                        &mut exons,
                        &mut leaves,
                        &mut diagnostic,
                        &mut |leaf| attached(group.getTranscripts().len(), leaf),
                    )?;
                    finished = true;
                    break;
                }
                "transcript" if transcript => {
                    remember(&mut diagnostic, &record);
                    aggregateRecordsIntoGeneFeature(
                        group.gene.is_some(),
                        true,
                        &mut exons,
                        &mut leaves,
                        &mut diagnostic,
                        &mut |leaf| attached(group.getTranscripts().len(), leaf),
                    )?;
                    if KEEP_TRANSCRIPTS { group.addTranscript(record); }
                    flush = true;
                }
                kind => {
                    match kind {
                        "gene" => {
                            if !record.valid_gene(version)
                                || matches!(self, Self::Ensembl(codec) if !codec.validateFeatureSubtype(&record))
                            {
                                diagnostic = Some(Vec::new());
                                remember(&mut diagnostic, &record);
                            }
                            group.gene = Some(record)
                        }
                        "transcript" => {
                            remember(&mut diagnostic, &record);
                            if KEEP_TRANSCRIPTS { group.addTranscript(record); }
                            transcript = true
                        }
                        "exon" => exons.push(record),
                        _ => leaves.push(record),
                    }
                    flush = false;
                }
            }
            match self {
                Self::Ensembl(codec) => codec.incrementLineNumber(),
                Self::Gencode { line_number, .. } => *line_number += 1,
            }
            lines.takeLine()?;
        }
        if group.gene.is_some() && (flush || !exons.is_empty() || !leaves.is_empty()) {
            aggregateRecordsIntoGeneFeature(
                true,
                transcript,
                &mut exons,
                &mut leaves,
                &mut diagnostic,
                &mut |leaf| attached(group.getTranscripts().len(), leaf),
            )?;
            finished = true;
        }
        if !exons.is_empty() || !leaves.is_empty() {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Aggregated data left over after parsing complete: Exons: {} ; LeafFeatures: {}",exons.len(),leaves.len())));
        }
        let (gene,transcripts) = group.into_parts();
        let gene = gene
            .filter(|_| finished)
            .ok_or_else(|| malformed("Decoded feature is not valid: null"))?;
        if let Some(mut lines) = diagnostic {
            lines.sort_by_key(|(n, _)| *n);
            let records = lines
                .into_iter()
                .map(|(_, s)| s)
                .collect::<Vec<_>>()
                .join("\n");
            return Err(malformed(format!(
                "Decoded feature is not valid: {records}"
            )));
        }
        Ok(Some((gene, transcripts)))
    }
}
fn remember(log: &mut Option<Vec<(usize, String)>>, record: &GencodeGtfFeature) {
    if let Some(rows) = log {
        rows.push((record.order, record.serializeToStringHelper()))
    }
}
fn aggregateRecordsIntoGeneFeature(
    gene: bool,
    transcript: bool,
    exons: &mut Vec<GencodeGtfFeature>,
    leaves: &mut Vec<GencodeGtfFeature>,
    diagnostic: &mut Option<Vec<(usize, String)>>,
    visit: &mut impl FnMut(&GencodeGtfFeature),
) -> HtsResult<()> {
    for exon in exons.drain(..) {
        remember(diagnostic, &exon);
        let mut attached = 0u8;
        let mut error = None;
        leaves.retain(|leaf|{
            if !exon.pos.contains(Some(&leaf.pos)){return true}
            let part = match leaf.kind.as_str() {
                "cds" => 1,
                "start_codon" => 2,
                "stop_codon" => 4,
                _ => 0,
            };
            if attached & part != 0 {
                error=Some("java.lang.IllegalArgumentException: Attempting to set cds, but it already contains a value!".to_owned());
            }
            attached |= part;
            if !transcript && matches!(leaf.kind.as_str(),"utr"|"selenocysteine") && error.is_none(){
                let (method,ty)=if leaf.kind=="utr"{("addUtr","GencodeGtfUTRFeature")}else{("addSelenocysteine","GencodeGtfSelenocysteineFeature")};
                error=Some(format!("java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfTranscriptFeature.{method}(org.broadinstitute.hellbender.utils.codecs.gtf.{ty})\" because \"transcript\" is null"));
            }
            visit(leaf);
            remember(diagnostic,leaf);
            false
        });
        if let Some(e) = error {
            return Err(Failure(3, e));
        }
        if !transcript {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfTranscriptFeature.addExon(org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfExonFeature)\" because \"transcript\" is null".into()));
        }
    }
    if !gene {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfGeneFeature.addTranscript(org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfTranscriptFeature)\" because \"gene\" is null".into()));
    }
    leaves.clear();
    Ok(())
}
