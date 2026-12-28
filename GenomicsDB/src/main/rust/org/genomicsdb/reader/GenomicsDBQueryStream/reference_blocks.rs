//! GenotypeGVCFs ordered by-variant traversal from the Rust operator.
use super::BcfWriter;
use crate::failure::{Failure, HtsResult};
use rugatk_genomicsdb::genomicsdb::query_metadata::QueryMetadataCache;
use rugatk_genomicsdb::genomicsdb::query_variants::{ExportConfiguration, Record as Row};
use ruhtsjdk::htsjdk::{tribble::readers::PositionalBufferedStream, variant::bcf2::BCF2Codec};
use ruhtsjdk::htsjdk::{
    tribble::readers::{LineIteratorImpl, SynchronousLineReader},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFCodec, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType as Type},
    },
};
use std::{io, str};

#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub start: i32,
    pub end: i32,
}

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

fn eligible(header: &VCFHeader) -> bool {
    if !header.samplesWereAlreadySorted() || !header.hasGenotypingData() {
        return false;
    }
    if !header.getInfoHeaderLine("END").is_some_and(|field| {
        field.getType() == Type::Integer && field.isFixedCount() && field.getCount().ok() == Some(1)
    }) {
        return false;
    }
    ["GT", "GQ", "MIN_DP", "PL", "DP"].into_iter().all(|key| {
        header.getFormatHeaderLine(key).is_some_and(|field| {
            let ty = if key == "GT" {
                Type::String
            } else {
                Type::Integer
            };
            field.getType() == ty
                && if key == "PL" {
                    field.getCountType() == VCFHeaderLineCount::G
                } else {
                    field.isFixedCount() && field.getCount().ok() == Some(1)
                }
        })
    })
}

pub(crate) enum Record {
    Reference(Span),
    Variant(Box<VariantContext>),
}

impl Record {
    pub(crate) fn coordinates<'a>(&'a self, contig: &'a str) -> (&'a str, i32, i32) {
        match self {
            Self::Reference(span) => (contig, span.start, span.end),
            Self::Variant(vc) => (vc.getContig(), vc.getStart(), vc.getEnd()),
        }
    }
}

/// Return ownership of the codec header at EOF. An interval iterator may
/// still have one feature pending after its partition has been closed.
pub(crate) fn visit(
    config: &ExportConfiguration,
    contig: &str,
    start: i32,
    end: i32,
    bcf: bool,
    cache: Option<&mut QueryMetadataCache>,
    mut apply: impl FnMut(Record, &VCFHeader) -> HtsResult<()>,
) -> HtsResult<std::sync::Arc<VCFHeader>> {
    let owned;
    let meta = match cache {
        Some(cache) => config.metadata_for_query(contig, cache).map_err(error)?,
        None => {
            owned = config.metadata(contig).map_err(error)?;
            &owned
        }
    };
    let mut codec = VCFCodec::new();
    let encoder = bcf
        .then(|| BcfWriter::new(&meta.header, contig))
        .transpose()
        .map_err(error)?;
    let mut binary = bcf.then(BCF2Codec::new);
    let header = if let (Some(enc), Some(dec)) = (&encoder, &mut binary) {
        dec.readHeader(&mut PositionalBufferedStream::new(enc.header()))
            .map_err(error)?
            .getHeaderValue()
            .cloned()
            .ok_or_else(|| error("Missing BCF header"))?
    } else {
        let mut lines = LineIteratorImpl::new(SynchronousLineReader::new(meta.header.as_bytes()));
        codec.readActualHeader(&mut lines).map_err(error)?
    };
    let mut pending = None;
    let mut failure = None;
    let result = config.visit_encoded(
        meta,
        contig,
        start.into(),
        end.into(),
        eligible(&header) && (!bcf || header.getNGenotypeSamples() <= 0x000f_ffff),
        encoder,
        |row| {
            let next = match row {
                Row::Reference { start, end } => {
                    if let Some(dec) = &mut binary {
                        dec.advanceValidatedReference(start);
                    } else {
                        codec.advanceValidatedReference();
                    }
                    Record::Reference(Span { start, end })
                }
                Row::Bcf(raw) => {
                    let mut input =
                        PositionalBufferedStream::withBufferSize(raw, raw.len().min(8192) as i32)
                            .map_err(|e| io::Error::other(e.to_string()))?;
                    let vc = binary
                        .as_mut()
                        .ok_or_else(|| io::Error::other("Unexpected BCF record"))?
                        .decode(&mut input)
                        .map_err(|e| io::Error::other(e.to_string()))?;
                    if input.getPosition() as usize != raw.len() {
                        return Err(io::Error::other("Invalid BCF record extent"));
                    }
                    Record::Variant(Box::new(vc))
                }
                Row::Vcf(raw) => {
                    let text = raw
                        .strip_suffix(b"\n")
                        .ok_or_else(|| io::Error::other("Incomplete GenomicsDB record"))?;
                    let line = str::from_utf8(text).map_err(io::Error::other)?;
                    let vc = codec
                        .decode(line)
                        .map_err(|e| io::Error::other(e.to_string()))?
                        .ok_or_else(|| io::Error::other("Empty GenomicsDB record"))?;
                    Record::Variant(Box::new(vc))
                }
            };
            // Match VCFIteratorBuilder's single-record lookahead. Keep the
            // original downstream exit status on early traversal failure.
            if let Some(previous) = pending.replace(next) {
                if let Err(e) = apply(previous, &header) {
                    failure = Some(e);
                    return Err(io::Error::from(io::ErrorKind::Interrupted));
                }
            }
            Ok(())
        },
    );
    if let Some(e) = failure {
        return Err(e);
    }
    result.map_err(error)?;
    if let Some(last) = pending {
        apply(last, &header)?
    }
    Ok(header)
}
