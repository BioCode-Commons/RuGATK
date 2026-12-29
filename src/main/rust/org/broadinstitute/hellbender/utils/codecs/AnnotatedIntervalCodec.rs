//! AnnotatedIntervalCodec with the GATK 4.7 default column aliases.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    region_annotated_interval::AnnotatedInterval,
    region_annotated_interval_header::AnnotatedIntervalHeader,
    variant_walker::native::user,
    xsv_codec_native::{columns, XsvLocatableTableCodec},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMTextHeaderCodec};
use rupicard_jdk::java::lang::j_str::JStr;

const CONFIG: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/annotated_region_default.config"
));
pub const CONTIG_COL_COMMENT: &str = "_ContigHeader=";
pub const START_COL_COMMENT: &str = "_StartHeader=";
pub const END_COL_COMMENT: &str = "_EndHeader=";

pub fn canDecode(path: &str) -> bool {
    [".seg", ".maf", ".maf.annotated"]
        .iter()
        .any(|suffix| path.ends_with(suffix))
}

pub fn readActualHeader(
    input: &mut impl Iterator<Item = std::io::Result<String>>,
) -> HtsResult<(XsvLocatableTableCodec, AnnotatedIntervalHeader)> {
    let (codec, sam) = XsvLocatableTableCodec::readActualHeader(input, CONFIG)?;
    let [contig, start, end] = codec.locationColumns();
    let header = AnnotatedIntervalHeader::new(
        contig,
        start,
        end,
        codec.getHeaderWithoutLocationColumns(),
        Some(sam),
    );
    Ok((codec, header))
}

pub fn decode(
    codec: &mut XsvLocatableTableCodec,
    header: &AnnotatedIntervalHeader,
    s: &str,
) -> HtsResult<Option<AnnotatedInterval>> {
    Ok(codec.decode(s)?.map(|(interval, values)| {
        let annotations = header
            .getAnnotations()
            .iter()
            .cloned()
            .zip(values.into_iter().map(String::from))
            .collect();
        AnnotatedInterval::new(interval, annotations)
    }))
}

pub fn createHeaderForWriter(
    annotations: &[JStr],
    header: &SAMFileHeader,
) -> HtsResult<AnnotatedIntervalHeader> {
    let location = columns(CONFIG)?.map(|raw| raw.split(',').next().unwrap_or_default().to_owned());
    let names = location.each_ref().map(|s| JStr::from(s.as_str()));
    let annotations = annotations
        .iter()
        .filter(|v| !names.contains(v))
        .cloned()
        .collect();
    let mut sam = header.tryClone().map_err(user)?;
    let keys = [CONTIG_COL_COMMENT, START_COL_COMMENT, END_COL_COMMENT];
    let mut comments = header
        .getComments()
        .iter()
        .filter(|line| {
            let value = line
                .strip_prefix(SAMTextHeaderCodec::COMMENT_PREFIX)
                .unwrap_or("");
            !keys.iter().any(|k| value.starts_with(k))
        })
        .cloned()
        .collect::<Vec<_>>();
    for (key, name) in keys.into_iter().zip(&location) {
        comments.push(format!("{key}{name}"));
    }
    sam.setComments(comments);
    let [contig, start, end] = location;
    Ok(AnnotatedIntervalHeader::new(
        contig,
        start,
        end,
        annotations,
        Some(sam),
    ))
}
