//! Native FeatureManager.getCodecForFile for local Tribble inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    tribble::{
        bed::BEDCodec,
        gff::Gff3Codec,
        index::tabix::TabixFormat,
        readers::{AsciiLineReaderIterator, LineIterator, LineIteratorImpl, SynchronousLineReader},
        AsciiFeatureCodec, FeatureCodec,
        IntervalList::IntervalListCodec,
        TribbleException,
    },
    variant::{
        bcf2::BCF2Codec,
        vcf::{VCF3Codec, VCFCodec},
    },
};

use std::io::{self, Read};

pub(crate) enum Codec {
    Text(GatkTextCodec),
    Gtf(crate::gtf_codec::native::GtfIndexCodec),
    Vcf(VCFCodec),
    Vcf3(VCF3Codec),
    Bcf(BCF2Codec),
    Bed(BEDCodec),
    IntervalList(IntervalListCodec),
    Gff(Gff3Codec),
}

pub(crate) fn getCodecForFile(uri: &str) -> HtsResult<Codec> {
    let mut choices = Vec::new();
    macro_rules! consider {
        ($kind:ident,$codec:ident,$package:literal) => {
            let candidate = $codec::new();
            if candidate.canDecode(uri) {
                choices.push((
                    concat!($package, ".", stringify!($codec)),
                    Codec::$kind(candidate),
                ));
            }
        };
    }
    consider!(Bcf, BCF2Codec, "htsjdk.variant.bcf2");
    consider!(Vcf3, VCF3Codec, "htsjdk.variant.vcf");
    consider!(Vcf, VCFCodec, "htsjdk.variant.vcf");
    consider!(
        IntervalList,
        IntervalListCodec,
        "htsjdk.tribble.IntervalList"
    );
    consider!(Bed, BEDCodec, "htsjdk.tribble.bed");
    consider!(Gff, Gff3Codec, "htsjdk.tribble.gff");
    if let Some(codec) = crate::gtf_codec::native::GtfIndexCodec::forFile(uri) {
        choices.push((codec.name(), Codec::Gtf(codec)));
    }
    if let Some(codec) = GatkTextCodec::forFile(uri) {
        choices.push((codec.name(), Codec::Text(codec)));
    }
    if choices.len() > 1 {
        let names = choices
            .iter()
            .map(|(name, _)| *name)
            .collect::<Vec<_>>()
            .join(" ");
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Multiple codecs found able to decode file {uri}. This indicates a misconfiguration on the part of the codec authors. Matching codecs are: {names} ")));
    }
    choices.pop().map(|(_, codec)| codec).ok_or_else(|| {
        user(format!(
            "Cannot read {uri} because no suitable codecs found"
        ))
    })
}

// GATK location decoders used by IndexFactory. Keep the validation of
// non-coordinate fields that the Java codecs perform in decodeLoc.
pub(crate) enum GatkTextCodec {
    RefSeq(String),
    Baf,
    Count,
    SplitRead,
    PairedEnd,
    SiteDepth,
    ReadDepth,
    Pileup,
    Table,
}

impl GatkTextCodec {
    fn forFile(uri: &str) -> Option<Self> {
        if uri.ends_with(".refseq") {
            let path = IOUtil::getPath(uri).ok()?;
            return Some(Self::RefSeq(path.display().to_string()));
        }
        if uri.ends_with(".counts.tsv") || uri.ends_with(".counts.tsv.gz") {
            return Some(Self::Count);
        }
        let lower = uri.to_ascii_lowercase();
        if lower.ends_with(".table") {
            return Some(Self::Table);
        }
        let stem = if IOUtil::hasBlockCompressedExtension(&lower) {
            lower.rsplit_once('.')?.0
        } else {
            &lower
        };
        if stem.ends_with(".baf.txt") {
            Some(Self::Baf)
        } else if stem.ends_with(".sr.txt") {
            Some(Self::SplitRead)
        } else if stem.ends_with(".pe.txt") {
            Some(Self::PairedEnd)
        } else if stem.ends_with(".sd.txt") {
            Some(Self::SiteDepth)
        } else if stem.ends_with(".rd.txt") {
            Some(Self::ReadDepth)
        } else if stem.ends_with(".pileup") || stem.ends_with(".mpileup") {
            Some(Self::Pileup)
        } else {
            None
        }
    }
    fn name(&self) -> &'static str {
        match self {
            Self::Baf => "org.broadinstitute.hellbender.utils.codecs.BafEvidenceCodec",
            Self::Count => "org.broadinstitute.hellbender.utils.codecs.copynumber.SimpleCountCodec",
            Self::RefSeq(_) => "org.broadinstitute.hellbender.utils.codecs.refseq.RefSeqCodec",
            Self::SplitRead => "org.broadinstitute.hellbender.utils.codecs.SplitReadEvidenceCodec",
            Self::PairedEnd => {
                "org.broadinstitute.hellbender.utils.codecs.DiscordantPairEvidenceCodec"
            }
            Self::SiteDepth => "org.broadinstitute.hellbender.utils.codecs.SiteDepthCodec",
            Self::ReadDepth => "org.broadinstitute.hellbender.utils.codecs.DepthEvidenceCodec",
            Self::Pileup => "org.broadinstitute.hellbender.utils.codecs.sampileup.SAMPileupCodec",
            Self::Table => "org.broadinstitute.hellbender.utils.codecs.table.TableCodec",
        }
    }
}

impl FeatureCodec for GatkTextCodec {
    type Record = crate::feature_codec::Feature;
    type Header = ();
    type Source<R: Read> = LineIteratorImpl<SynchronousLineReader<R>>;
    type IndexableSource<R: Read> = AsciiLineReaderIterator<R>;
    fn getFeatureType(&self) -> &'static str {
        match self {
            Self::Baf => "org.broadinstitute.hellbender.tools.sv.BafEvidence",
            Self::Count => {
                "org.broadinstitute.hellbender.tools.copynumber.formats.records.SimpleCount"
            }
            Self::RefSeq(_) => "org.broadinstitute.hellbender.utils.codecs.refseq.RefSeqFeature",
            Self::SplitRead => "org.broadinstitute.hellbender.tools.sv.SplitReadEvidence",
            Self::PairedEnd => "org.broadinstitute.hellbender.tools.sv.DiscordantPairEvidence",
            Self::SiteDepth => "org.broadinstitute.hellbender.tools.sv.SiteDepth",
            Self::ReadDepth => "org.broadinstitute.hellbender.tools.sv.DepthEvidence",
            Self::Pileup => "org.broadinstitute.hellbender.utils.codecs.sampileup.SAMPileupFeature",
            Self::Table => "org.broadinstitute.hellbender.utils.codecs.table.TableFeature",
        }
    }
    fn canDecode(&self, uri: &str) -> bool {
        Self::forFile(uri).is_some_and(|c| c.name() == self.name())
    }
    fn getTabixFormat(&self) -> Result<TabixFormat, TribbleException> {
        let comment = b'#' as u16;
        match self {
            Self::ReadDepth => Ok(TabixFormat::withColumns(
                TabixFormat::ZERO_BASED,
                1,
                2,
                3,
                comment,
                1,
            )),
            Self::Pileup => Ok(TabixFormat::withColumns(
                TabixFormat::GENERIC_FLAGS,
                1,
                2,
                0,
                comment,
                0,
            )),
            Self::Count => Ok(TabixFormat::withColumns(
                TabixFormat::GENERIC_FLAGS,
                1,
                2,
                3,
                b'@' as u16,
                0,
            )),
            Self::Baf | Self::SplitRead | Self::PairedEnd | Self::SiteDepth => Ok(
                TabixFormat::withColumns(TabixFormat::ZERO_BASED, 1, 2, 2, comment, 0),
            ),
            Self::RefSeq(_) | Self::Table => Err(TribbleException::new(format!(
                "{}does not have defined tabix format",
                self.name()
            ))),
        }
    }
}
// Preserve unchecked GATK failures across IndexFactory's wrapping of I/O
// errors. IndexFeatureFile recovers the original diagnostic and exit status.
pub(crate) fn codecError(e: Failure) -> io::Error {
    io::Error::other(TribbleException::withMessageAndCause(e.to_string(), e))
}

impl AsciiFeatureCodec for GatkTextCodec {
    fn readActualHeader(&mut self, source: &mut dyn LineIterator) -> io::Result<Option<()>> {
        match self {
            Self::Count => {
                crate::count_codec::readActualHeaderNative(source).map_err(codecError)?
            }
            Self::ReadDepth => {
                let row = if source.hasNext()? {
                    Some(source.nextLine()?)
                } else {
                    None
                };
                crate::rd_codec::validateHeader(row.as_deref()).map_err(codecError)?;
            }
            Self::Table => {
                while source.hasNext()? {
                    let line = source.nextLine()?;
                    if crate::table_codec::isHeader(&line).map_err(codecError)? {
                        break;
                    }
                }
            }
            _ => {}
        }
        Ok(None)
    }
    fn decodeLine(&mut self, line: &str) -> io::Result<Option<Self::Record>> {
        match self {
            Self::RefSeq(path) => {
                crate::refseq_codec::decodeLoc(line, path).map(|x| x.map(Into::into))
            }
            Self::Count => crate::count_codec::decode(line),
            Self::Baf => crate::baf_codec::decode(line),
            Self::SplitRead => crate::sr_codec::decode(line),
            Self::PairedEnd => crate::pe_codec::decode(line),
            Self::SiteDepth => crate::sd_codec::decode(line),
            Self::ReadDepth => crate::rd_codec::decode(line),
            Self::Pileup => crate::pileup_codec::decodeLoc(line),
            Self::Table => crate::table_codec::decode(line),
        }
        .map_err(codecError)
    }
}
