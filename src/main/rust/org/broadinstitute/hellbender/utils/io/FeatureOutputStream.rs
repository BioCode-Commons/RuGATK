//! FeatureOutputStream.java. The index sees virtual offsets before each write.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_sink::FeatureSink,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        util::{BlockCompressedOutputStream, IOUtil},
        SAMSequenceDictionary,
    },
    tribble::{
        index::{
            tabix::{TabixFormat, TabixIndexCreator},
            Index, IndexCreator,
        },
        Feature,
    },
};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

enum Stream {
    Plain(BufWriter<File>),
    Compressed(
        Box<BlockCompressedOutputStream<'static>>,
        TabixIndexCreator<'static>,
    ),
}

pub struct FeatureOutputStream<F> {
    encoder: fn(&F, &mut String),
    output: Stream,
    featurePath: PathBuf,
    line: String,
    indexUsesJdkDeflater: bool,
}
fn failure(message: &str) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
    )
}
impl<F: Feature> FeatureOutputStream<F> {
    pub fn new(
        path: &Path,
        format: TabixFormat,
        encoder: fn(&F, &mut String),
        dict: SAMSequenceDictionary,
        compressionLevel: i32,
    ) -> HtsResult<Self> {
        let output = if IOUtil::hasBlockCompressedExtensionPath(path) {
            let stream =
                BlockCompressedOutputStream::createWithCompressionLevel(path, compressionLevel)
                    .map_err(user)?;
            Stream::Compressed(
                Box::new(stream),
                TabixIndexCreator::withOwnedDictionary(Some(dict), format),
            )
        } else {
            Stream::Plain(BufWriter::new(File::create(path).map_err(user)?))
        };
        Ok(Self {
            encoder,
            output,
            featurePath: path.into(),
            line: String::new(),
            indexUsesJdkDeflater: false,
        })
    }
    // The index is a separate BGZF stream at the launcher's default level.
    pub(crate) fn setIndexDeflater(&mut self, useJdk: bool) {
        self.indexUsesJdkDeflater = useJdk;
    }
    fn emit(&mut self) -> io::Result<()> {
        self.line.push('\n');
        match &mut self.output {
            Stream::Plain(w) => w.write_all(self.line.as_bytes()),
            Stream::Compressed(w, _) => w.write_all(self.line.as_bytes()),
        }
    }
    pub fn writeHeader(&mut self, header: &str) -> HtsResult<()> {
        self.line.clear();
        self.line.push_str(header);
        self.emit().map_err(|_| failure("Error writing header"))
    }
    pub(crate) fn writeRef(&mut self, feature: &F) -> HtsResult<()> {
        if let Stream::Compressed(w, index) = &mut self.output {
            index
                .addFeature(feature, w.getPosition())
                .map_err(|e| Failure(3, e.to_string()))?;
        }
        self.line.clear();
        (self.encoder)(feature, &mut self.line);
        self.emit().map_err(|_| failure("Error writing record"))
    }
}
impl<F: Feature> FeatureSink<F> for FeatureOutputStream<F> {
    fn write(&mut self, feature: F) -> HtsResult<()> {
        self.writeRef(&feature)
    }
    fn close(mut self) -> HtsResult<()> {
        let err = |_| failure("Error closing output");
        match &mut self.output {
            Stream::Plain(w) => w.flush().map_err(err),
            Stream::Compressed(w, index) => {
                w.close().map_err(err)?;
                let idx = index.finalizeIndex(w.getPosition()).map_err(err)?;
                let write = || idx.writeBasedOnFeaturePath(&self.featurePath).map_err(err);
                crate::gkl_bgzf::with_compression(
                    crate::gkl_bgzf::Level::Launcher, self.indexUsesJdkDeflater, write,
                )
            }
        }
    }
}
