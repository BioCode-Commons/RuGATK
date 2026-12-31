//! Local Disq single-file sites-only text output.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
    variant_walker_spark::VariantWalkerSpark,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{
        variantcontext::writer::{VariantContextWriter, VariantContextWriterBuilder},
        vcf::VCFHeader,
    },
};
#[cfg(feature = "gkl-bgzf")]
use ruhtsjdk::htsjdk::{
    samtools::util::BlockCompressedOutputStream,
    tribble::index::{
        tabix::{AllRefsTabixIndexCreator, TabixFormat, TabixIndexMerger},
        IndexCreator,
    },
    variant::{variantcontext::writer::VCFWriter, vcf::VCFEncoder},
};
use std::{fs, path::Path};

pub(crate) struct VariantsSparkSink;

fn writer(path: &Path, header: &VCFHeader) -> HtsResult<Box<dyn VariantContextWriter>> {
    let mut builder = VariantContextWriterBuilder::new();
    builder.clearOptions().setOutputPath(path).map_err(user)?;
    let mut writer = builder.build().map_err(user)?;
    writer.writeHeader(header).map_err(user)?;
    Ok(writer)
}

/// A single ordered Disq partition. Flush the header as its own BGZF block
/// and merge the partition index with the actual compressed header offset.
#[cfg(feature = "gkl-bgzf")]
pub(crate) struct PartitionWriter<'a> {
    stream: BlockCompressedOutputStream<'static>,
    index: Option<(std::path::PathBuf, AllRefsTabixIndexCreator<'a>)>,
    header_end: i64,
    name: String,
    line: String,
    encoder: Option<VCFEncoder>,
    closed: bool,
    exclusive: bool,
}

#[cfg(feature = "gkl-bgzf")]
impl<'a> PartitionWriter<'a> {
    pub(crate) fn open(
        path: &Path,
        index: Option<&Path>,
        dictionary: Option<&'a ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>,
        exclusive: bool,
    ) -> std::io::Result<Self> {
        let index = match index {
            Some(path) => {
                let dictionary =
                    dictionary.ok_or_else(|| std::io::Error::other("Missing Tabix dictionary"))?;
                Some((
                    path.to_owned(),
                    AllRefsTabixIndexCreator::new(dictionary, TabixFormat::VCF),
                ))
            }
            None => None,
        };
        let out = if exclusive {
            fs::File::create_new(path)?
        } else {
            fs::File::create(path)?
        };
        Ok(Self {
            stream: BlockCompressedOutputStream::new(out, Some(path))?,
            index,
            header_end: 0,
            name: path.display().to_string(),
            line: String::new(),
            encoder: None,
            closed: false,
            exclusive,
        })
    }

    fn emit(&mut self) -> std::io::Result<()> {
        if self.line.is_ascii() {
            self.stream.write(self.line.as_bytes())
        } else {
            let latin = self
                .line
                .chars()
                .map(|c| u8::try_from(c as u32).unwrap_or(b'?'))
                .collect::<Vec<_>>();
            self.stream.write(&latin)
        }
    }
}

#[cfg(feature = "gkl-bgzf")]
impl VariantContextWriter for PartitionWriter<'_> {
    fn setHeader(&mut self, header: &VCFHeader) -> std::io::Result<()> {
        if self.encoder.is_some() {
            return Err(std::io::Error::other("Header already installed"));
        }
        self.encoder = Some(VCFEncoder::new(header.clone(), false, false));
        Ok(())
    }
    fn writeHeader(&mut self, header: &VCFHeader) -> std::io::Result<()> {
        self.setHeader(header)?;
        VCFWriter::writeHeaderTo(
            header,
            &mut self.line,
            VCFWriter::getVersionLine(),
            &self.name,
        )
        .map_err(|e| std::io::Error::other(e.to_string()))?;
        self.emit()?;
        self.stream.flush()?;
        self.header_end = self.stream.getFilePointer();
        Ok(())
    }
    fn add(
        &mut self,
        variant: ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    ) -> std::io::Result<()> {
        let encoder = self
            .encoder
            .as_ref()
            .ok_or_else(|| std::io::Error::other("Missing VCF header"))?;
        if let Some((_, tbi)) = &mut self.index {
            tbi.addFeature(&variant, self.stream.getFilePointer() - self.header_end)?;
        }
        self.line.clear();
        encoder
            .write(&mut self.line, &variant)
            .map_err(|e| std::io::Error::other(e.to_string()))?;
        self.line.push('\n');
        self.emit()
    }
    fn checkError(&self) -> bool {
        false
    }
    fn close(&mut self) -> std::io::Result<()> {
        if self.closed {
            return Ok(());
        }
        self.closed = true;
        self.stream.flush()?;
        let last = self.stream.getFilePointer();
        self.stream.close()?;
        if let Some((path, mut creator)) = self.index.take() {
            let index = creator.finalizeIndex(last - self.header_end)?;
            let file = if self.exclusive {
                fs::File::create_new(path)?
            } else {
                fs::File::create(path)?
            };
            let mut merger = TabixIndexMerger::new(file, self.header_end >> 16)?;
            merger.processIndex(&index, (last - self.header_end) >> 16)?;
            merger.finish(last >> 16)?;
        }
        Ok(())
    }
}

impl VariantsSparkSink {
    // Disq emits a BGZF header independently of the partition body.
    // The Tabix index covers the full sequence dictionary and its final
    // chunk ends at the start of the empty BGZF terminator.
    #[cfg(feature = "gkl-bgzf")]
    fn writeVariantsSingle(
        part: &Path,
        index: Option<&Path>,
        walker: &mut VariantWalkerSpark,
        header: &VCFHeader,
    ) -> HtsResult<()> {
        let dict = header.getSequenceDictionary().map_err(user)?;
        let mut writer = PartitionWriter::open(part, index, dict.as_ref(), true).map_err(user)?;
        writer.writeHeader(header).map_err(user)?;
        walker.getVariants(|ctx| writer.add(ctx.getVariant()).map_err(user))?;
        if walker.noPartitions() {
            writer.index = None;
        }
        writer.close().map_err(user)
    }

    pub(crate) fn writeVariants(
        output: &str,
        walker: &mut VariantWalkerSpark,
        header: &VCFHeader,
        writeTabixIndex: bool,
    ) -> HtsResult<()> {
        let spec = HtsPath::new(output).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if output.ends_with(".bcf") || output.ends_with(".bcf.gz") {
            return Err(user("It is currently not possible to write a BCF file on spark.  See https://github.com/broadinstitute/gatk/issues/4303 for more details ."));
        }
        let compressed = output.ends_with(".vcf.gz") || output.ends_with(".vcf.bgz");
        if compressed && !cfg!(feature = "gkl-bgzf") {
            let what = if writeTabixIndex {
                "BGZF and Tabix"
            } else {
                "BGZF"
            };
            return Err(Failure(
                69,
                format!("PrintVariantsSpark {what} output is unavailable."),
            ));
        }
        if !compressed && !output.ends_with(".vcf") {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Path does not end in VCF extension, and format not specified.".into()));
        }
        // An uncompressed VCF does not acquire an .idx even when OVI
        // is true. Disq requests a Tabix index only for BGZF output.
        let mut name = path.as_os_str().to_owned();
        name.push(".parts");
        let parts = Path::new(&name);
        if let Some(parent) = parts.parent() {
            fs::create_dir_all(parent).map_err(user)?;
        }
        fs::create_dir(parts).map_err(user)?;
        let part = parts.join(if compressed {
            "part-00000.vcf.gz"
        } else {
            "part-00000.vcf"
        });
        let index = (compressed && writeTabixIndex).then(|| parts.join("part-00000.vcf.gz.tbi"));
        let result = if compressed {
            #[cfg(feature = "gkl-bgzf")]
            {
                crate::gkl_bgzf::with_compression(crate::gkl_bgzf::Level::Launcher, false, || {
                    Self::writeVariantsSingle(&part, index.as_deref(), walker, header)
                })
            }
            #[cfg(not(feature = "gkl-bgzf"))]
            {
                unreachable!()
            }
        } else {
            let mut stream = writer(&part, header)?;
            let result = walker.getVariants(|ctx| stream.add(ctx.getVariant()).map_err(user));
            let closed = stream.close().map_err(user);
            result.and(closed)
        };
        if let Err(e) = result {
            let _ = fs::remove_file(&part);
            if let Some(file) = &index {
                let _ = fs::remove_file(file);
            }
            if !walker.started() {
                let _ = fs::remove_dir(parts);
            }
            return Err(e);
        }
        fs::rename(&part, path).map_err(user)?;
        if let Some(index) = index {
            let mut dest = path.as_os_str().to_owned();
            dest.push(".tbi");
            if walker.noPartitions() {
                // Disq concatenates the header and terminator before
                // trying to merge the empty list of partition indexes.
                // Preserve its incomplete output and failure status.
                use ruhtsjdk::htsjdk::samtools::util::BlockCompressedStreamConstants;
                use std::io::{self, Read};
                let eof = BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK;
                let data = fs::File::open(path).map_err(user)?;
                let end = data
                    .metadata()
                    .map_err(user)?
                    .len()
                    .checked_sub(eof.len() as u64)
                    .ok_or_else(|| user("Truncated BGZF header"))?;
                let mut header = fs::File::create_new(parts.join("header.bgz")).map_err(user)?;
                io::copy(&mut data.take(end), &mut header).map_err(user)?;
                fs::write(parts.join("terminator"), eof).map_err(user)?;
                fs::File::create_new(parts.join("_SUCCESS")).map_err(user)?;
                fs::File::create(dest).map_err(user)?;
                return Err(Failure(
                    3,
                    "java.lang.IllegalArgumentException: Cannot merge zero tabix files".into(),
                ));
            }
            fs::rename(index, dest).map_err(user)?;
        }
        fs::remove_dir(parts).map_err(user)?;
        Ok(())
    }
}
