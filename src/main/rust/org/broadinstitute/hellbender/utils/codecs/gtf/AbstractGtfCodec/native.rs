//! IndexFactory must observe the byte position of the first physical line of
//! a gene, before the codec consumes its transcripts and exon records.
#![allow(non_snake_case)]
use super::{ensembl::EnsemblGtfCodec, gencode, AbstractGtfCodec, GtfSource};
use crate::{failure::HtsResult, variant_walker::native::user};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    tribble::{
        readers::{AsciiLineReaderIterator, LineIterator, LineIteratorImpl, SynchronousLineReader},
        AsciiFeatureCodec, FeatureCodec, SimpleFeature,
    },
};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
};

struct Source<'a>(&'a mut dyn LineIterator);
impl GtfSource for Source<'_> {
    fn peek(&mut self) -> HtsResult<Option<&str>> {
        // AsciiLineReaderIterator.peek dereferences its lookahead tuple.
        // The upstream decoder checks hasNext before peeking, including EOF.
        if !self.0.hasNext().map_err(user)? {
            return Ok(None);
        }
        self.0.peek().map_err(user)
    }
    fn takeLine(&mut self) -> HtsResult<String> {
        self.0.nextLine().map_err(user)
    }
}

pub(crate) struct GtfIndexCodec {
    gencode: bool,
    decoder: Option<AbstractGtfCodec>,
}

impl GtfIndexCodec {
    pub(crate) fn forFile(uri: &str) -> Option<Self> {
        let path = IOUtil::getPath(uri).ok()?;
        let name = path.file_name()?.to_str()?.to_lowercase();
        if !name.ends_with(".gtf") {
            return None;
        }
        let ensembl = EnsemblGtfCodec::default();
        let mut header = Vec::new();
        for line in BufReader::new(File::open(path).ok()?).lines().take(100) {
            let line = line.ok()?;
            if !ensembl.isLineCommented(&line) {
                break;
            }
            header.push(line);
        }
        let before_other = header
            .iter()
            .take_while(|line| line.starts_with("##"))
            .count();
        let gencode = name.starts_with("gencode")
            && gencode::validateHeader(&header[..before_other]).is_some();
        if !gencode && !ensembl.validateHeader(&header, false).ok()? {
            return None;
        }
        Some(Self {
            gencode,
            decoder: None,
        })
    }
    pub(crate) fn name(&self) -> &'static str {
        if self.gencode {
            "org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfCodec"
        } else {
            "org.broadinstitute.hellbender.utils.codecs.gtf.EnsemblGtfCodec"
        }
    }
}
impl FeatureCodec for GtfIndexCodec {
    type Record = SimpleFeature;
    type Header = ();
    type Source<R: Read> = LineIteratorImpl<SynchronousLineReader<R>>;
    type IndexableSource<R: Read> = AsciiLineReaderIterator<R>;
    fn getFeatureType(&self) -> &'static str {
        "org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfFeature"
    }
    fn canDecode(&self, path: &str) -> bool {
        Self::forFile(path).is_some_and(|c| c.gencode == self.gencode)
    }
}
impl AsciiFeatureCodec for GtfIndexCodec {
    fn readActualHeader(&mut self, lines: &mut dyn LineIterator) -> io::Result<Option<()>> {
        self.decoder = Some(
            AbstractGtfCodec::readHeaderFrom(&mut Source(lines), self.gencode)
                .map_err(crate::feature_manager_native::codecError)?,
        );
        Ok(None)
    }
    fn decodeLine(&mut self, _: &str) -> io::Result<Option<SimpleFeature>> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "GTF decoding needs a line iterator",
        ))
    }
    fn decodeIterator(
        &mut self,
        lines: &mut dyn LineIterator,
    ) -> io::Result<Option<SimpleFeature>> {
        let decoder = self
            .decoder
            .as_mut()
            .ok_or_else(|| io::Error::other("Missing GTF header"))?;
        let interval = decoder
            .decodeFrom(&mut Source(lines))
            .map_err(crate::feature_manager_native::codecError)?;
        Ok(interval.map(|i| SimpleFeature::new(i.getContig(), i.getStart(), i.getEnd())))
    }
}
