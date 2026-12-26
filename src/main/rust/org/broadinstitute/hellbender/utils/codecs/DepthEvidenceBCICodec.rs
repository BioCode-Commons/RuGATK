#![allow(non_snake_case)]
use crate::{
    block_compressed_interval_stream::{readInt, Reader, Writer},
    depth_evidence::DepthEvidence,
    failure::{Failure, HtsResult},
    feature_sink::FeatureSink,
    sv_features_header::SVFeaturesHeader,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::{io::Read, path::Path};

pub fn makeSink(
    path: &Path,
    dict: SAMSequenceDictionary,
    samples: &[String],
    level: i32,
) -> HtsResult<Writer> {
    Writer::new(
        path,
        SVFeaturesHeader::new(
            "DepthEvidence",
            DepthEvidence::BCI_VERSION,
            Some(dict),
            samples.to_vec(),
        ),
        level,
    )
}
pub fn decode(r: &mut Reader) -> HtsResult<DepthEvidence> {
    let mut feature = DepthEvidence::new(String::new(), 0, 0, Vec::new());
    decodeInto(r, &mut feature)?;
    Ok(feature)
}

/// Sequential consumers can borrow the same record on each call. Do not
/// prefetch past the current BCI record: hasNext checks virtual offsets.
pub(crate) fn decodeInto(r: &mut Reader, feature: &mut DepthEvidence) -> HtsResult<()> {
    if r.header.getVersion() != DepthEvidence::BCI_VERSION {
        return Err(user(format!(
            "baf.bci file has wrong version: expected {} but found {}",
            DepthEvidence::BCI_VERSION,
            r.header.getVersion()
        )));
    }
    let id = readInt(&mut r.stream).map_err(user)?;
    let contig = r
        .header
        .getDictionary()
        .and_then(|d| d.getSequenceByIndex(id))
        .and_then(|s| s.getSequenceName())
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    let mut fixed = [0; 12];
    r.stream.read_exact(&mut fixed).map_err(user)?;
    let [start, end, n] =
        [0, 4, 8].map(|i| i32::from_be_bytes([fixed[i], fixed[i + 1], fixed[i + 2], fixed[i + 3]]));
    if n < 0 {
        return Err(Failure(
            3,
            format!("java.lang.NegativeArraySizeException: {n}"),
        ));
    }
    feature.setInterval(contig, start, end);
    let counts = feature.clearCounts();
    let mut remaining = n as usize;
    counts.reserve(remaining.min(4096));
    let mut chunk = [0u8; 256];
    while remaining != 0 {
        let batch = remaining.min(chunk.len() / 4);
        let bytes = &mut chunk[..4 * batch];
        r.stream.read_exact(bytes).map_err(user)?;
        for word in bytes.chunks_exact(4) {
            counts.push(i32::from_be_bytes([word[0], word[1], word[2], word[3]]));
        }
        remaining -= batch;
    }
    Ok(())
}
pub fn encode(feature: &DepthEvidence, w: &mut Writer) -> HtsResult<()> {
    let contig = w.getContigIndex(feature.getContig())?;
    let counts = feature.getCounts();
    w.write(contig, feature.getStart(), feature.getEnd(), |out| {
        for n in [
            contig,
            feature.getStart(),
            feature.getEnd(),
            counts.len() as i32,
        ]
        .iter()
        .chain(counts)
        {
            out.write(&n.to_be_bytes())?;
        }
        Ok(())
    })
}
impl FeatureSink<DepthEvidence> for Writer {
    fn write(&mut self, feature: DepthEvidence) -> HtsResult<()> {
        encode(&feature, self)
    }
    fn close(self) -> HtsResult<()> {
        Writer::close(self)
    }
}
