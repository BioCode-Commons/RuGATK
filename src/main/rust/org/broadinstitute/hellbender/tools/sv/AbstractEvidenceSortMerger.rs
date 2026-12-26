//! AbstractEvidenceSortMerger.java. Buffer one locus and apply the
//! evidence-specific ordering and duplicate checks before flushing it.
#![allow(non_snake_case)]
use crate::{
    block_compressed_interval_stream::{readInt, Reader, Writer},
    failure::{Failure,HtsResult}, feature_output_stream::FeatureOutputStream,
    feature_sink::FeatureSink, multi_feature_walker::MultiFeature,
    queryname_sam::exception, sv_features_header::SVFeaturesHeader,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary, tribble::index::tabix::TabixFormat};
use std::{cmp::Ordering,path::Path};

pub(crate) trait PointEvidence: MultiFeature {
    const DIRECT: bool = false;
    fn getSample(&self) -> &str;
    fn encode(&self, output: &mut String);
    fn encodeBinary(&self, writer: &mut Writer) -> HtsResult<()>;
    fn compare(&self, other:&Self) -> Ordering {
        self.getSample().encode_utf16().cmp(other.getSample().encode_utf16())
    }
    fn complain(&self) -> Failure {
        user(format!("Two instances of {} for sample {} at {}:{}", Self::NAME,
            self.getSample(),self.getContig().unwrap_or_default(), self.getStart()))
    }
}

pub(crate) fn validateVersion(reader: &Reader, kind: &str) -> HtsResult<()> {
    let version = reader.header.getVersion();
    if version != "1.0" {
        return Err(user(format!("{kind} file has wrong version: expected 1.0 but found {version}")));
    }
    Ok(())
}

pub(crate) fn sample(reader: &mut Reader) -> HtsResult<String> {
    let index = readInt(&mut reader.stream).map_err(user)?;
    let names = reader.header.getSampleNames();
    names.get(index as usize).cloned().ok_or_else(|| exception("java.lang.IndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {}", names.len())))
}

pub(crate) fn contig(reader: &mut Reader) -> HtsResult<String> {
    let index = readInt(&mut reader.stream).map_err(user)?;
    reader.header.getDictionary().and_then(|d| d.getSequenceByIndex(index))
        .and_then(|rec| rec.getSequenceName()).map(str::to_owned)
        .ok_or_else(|| exception("java.lang.NullPointerException","Unknown sequence index"))
}

pub(crate) enum Sink<F> {
    Text(FeatureOutputStream<F>),
    Binary(Box<Writer>),
}

impl<F: PointEvidence> Sink<F> {
    pub(crate) fn write(&mut self, f: &F) -> HtsResult<()> {
        match self {
            Self::Text(t) => t.writeRef(f),
            Self::Binary(w) => f.encodeBinary(w),
        }
    }
    pub(crate) fn close(self) -> HtsResult<()> {
        match self {
            Self::Text(t) => t.close(),
            Self::Binary(w) => w.close(),
        }
    }
}

pub(crate) struct AbstractEvidenceSortMerger<F> {
    sink: Sink<F>,
    sameLocusQueue: Vec<F>,
}

impl<F: PointEvidence> AbstractEvidenceSortMerger<F> {
    pub(crate) fn makeSortMerger(
        path: &Path, binary: bool, dictionary: SAMSequenceDictionary,
        names: Vec<String>, compressionLevel: i32, useJdk: bool,
    ) -> HtsResult<Self> {
        let sink = Self::makeSink(path,binary,dictionary,names,compressionLevel,useJdk)?;
        Ok(Self { sink, sameLocusQueue:Vec::new() })
    }

    pub(crate) fn makeSink(
        path: &Path, binary: bool, dictionary: SAMSequenceDictionary,
        names: Vec<String>, compressionLevel: i32, useJdk: bool,
    ) -> HtsResult<Sink<F>> {
        let sink = if binary {
            let header = SVFeaturesHeader::new(F::NAME, "1.0", Some(dictionary), names);
            Sink::Binary(Box::new(Writer::new(path,header,compressionLevel)?))
        } else {
            let format = TabixFormat::withColumns(TabixFormat::ZERO_BASED,1,2,2,b'#' as u16,0);
            let mut stream = FeatureOutputStream::new(path,format,F::encode,dictionary,compressionLevel)?;
            stream.setIndexDeflater(useJdk);
            Sink::Text(stream)
        };
        Ok(sink)
    }

    fn resolveSameLocusFeatures(&mut self) -> HtsResult<()> {
        self.sameLocusQueue.sort_unstable_by(|a,b| a.compare(b));
        let mut prev: Option<&F> = None;
        for feature in &self.sameLocusQueue {
            if let Some(last) = prev {
                if last.compare(feature) == Ordering::Equal { return Err(feature.complain()); }
                self.sink.write(last)?;
            }
            prev = Some(feature);
        }
        if let Some(last) = prev { self.sink.write(last)?; }
        self.sameLocusQueue.clear();
        Ok(())
    }
}

impl<F:PointEvidence> FeatureSink<F> for AbstractEvidenceSortMerger<F> {
    fn write(&mut self, feature: F) -> HtsResult<()> {
        if F::DIRECT { return self.sink.write(&feature); }
        // The merging iterator has already checked source ordering before
        // yielding this record. All point types use start for their end.
        if self.sameLocusQueue.first().is_some_and(|old| {
            old.getStart() != feature.getStart() || old.getContig() != feature.getContig()
        }) { self.resolveSameLocusFeatures()?; }
        self.sameLocusQueue.push(feature);
        Ok(())
    }
    fn close(mut self) -> HtsResult<()> {
        self.resolveSameLocusFeatures()?;
        self.sink.close()
    }
}
