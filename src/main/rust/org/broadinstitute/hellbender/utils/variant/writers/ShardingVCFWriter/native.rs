//! GATK ShardingVCFWriter. Shard limits apply after interval filtering.
//! Retain one writer and the installed header, never the records of a shard.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::{
    samtools::util::{FileExtensions, RuntimeIOException},
    tribble::Tribble,
    variant::{
        variantcontext::{writer::{OutputType, VariantContextWriter, VariantContextWriterBuilder}, VariantContext},
        vcf::VCFHeader,
    },
};
use std::{io, path::Path};

pub(crate) const MAX_VARIANTS_PER_SHARD: &str = "max-variants-per-shard";
const SHARD_INDEX_PREFIX: &str = ".shard_";
const SHARD_INDEX_SUFFIX: &str = FileExtensions::COMPRESSED_VCF;

pub(crate) fn build(
    mut builder: VariantContextWriterBuilder, path: &Path, limit: i32,
) -> io::Result<Box<dyn VariantContextWriter>> {
    if limit == 0 {
        return builder.build().map_err(|err| ShardingVCFWriter::fileError(
            err, path.display().to_string(), false,
        ));
    }
    Ok(Box::new(ShardingVCFWriter::new(path, limit, builder)?))
}

pub(crate) fn maxVariantsPerShard(value: Option<&str>) -> crate::failure::HtsResult<i32> {
    use crate::{apply_bqsr_unique_arguments::integer, failure::Failure};
    let Some(raw) = value else { return Ok(0); };
    if raw == "null" {
        return Err(Failure(1, format!(
            "Illegal argument value: Argument '{MAX_VARIANTS_PER_SHARD}' is not a nullable argument type."
        )));
    }
    let limit = integer(MAX_VARIANTS_PER_SHARD, raw)?;
    if limit < 0 {
        return Err(Failure(1, format!(
            "Argument {MAX_VARIANTS_PER_SHARD} has a bad value: {limit}. minimum allowed value 0"
        )));
    }
    Ok(limit)
}

pub(crate) struct ShardingVCFWriter {
    writer: Box<dyn VariantContextWriter>,
    header: Option<VCFHeader>,
    maxVariantsPerShard: i32,
    basePath: String,
    builder: VariantContextWriterBuilder,
    shardIndex: i32,
    shardSize: i32,
    enableWriteHeader: bool,
}

impl ShardingVCFWriter {
    pub(crate) fn new(
        basePath: &Path, maxVariantsPerShard: i32, mut builder: VariantContextWriterBuilder,
    ) -> io::Result<Self> {
        if maxVariantsPerShard <= 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "maxVariantsPerShard must be positive"));
        }
        let path = basePath.to_str().ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "Invalid path"))?;
        let prefix = FileExtensions::VCF_LIST.iter().find_map(|suffix| path.strip_suffix(*suffix)).unwrap_or(path);
        let writer = Self::createNewWriter(&mut builder, prefix, 0)?;
        Ok(Self {
            writer, header: None, maxVariantsPerShard, basePath: prefix.to_owned(), builder,
            shardIndex: 0, shardSize: 0, enableWriteHeader: false,
        })
    }

    fn getShardFilename(basePath: &str, shardIndex: i32) -> String {
        format!("{basePath}{SHARD_INDEX_PREFIX}{shardIndex:05}{SHARD_INDEX_SUFFIX}")
    }

    fn createNewWriter(
        builder: &mut VariantContextWriterBuilder, basePath: &str, index: i32,
    ) -> io::Result<Box<dyn VariantContextWriter>> {
        let file = Self::getShardFilename(basePath, index);
        builder.setOutputPath(&file)?.build().map_err(|err| Self::fileError(err, file, false))
    }

    // HTSJDK wraps a stream or a tabix error when closing the writer. An MD5
    // error propagates before index creation, with the stream's own filename.
    pub(crate) fn fileError(err: io::Error, file: String, closing: bool) -> io::Error {
        let Some(outer) = err.get_ref().and_then(|e| e.downcast_ref::<RuntimeIOException>()) else {
            return err;
        };
        let nested = outer.getCause().and_then(|e| e.downcast_ref::<io::Error>())
            .and_then(|e| e.get_ref()).and_then(|e| e.downcast_ref::<RuntimeIOException>());
        let runtime = nested.unwrap_or(outer);
        // BGZF.close promotes an underlying IOException to RuntimeIOException.
        // Text and BCF streams let IndexingVariantContextWriter wrap it.
        let blocked = closing && matches!(
            VariantContextWriterBuilder::determineOutputTypeFromFile(&file),
            Ok(OutputType::BLOCK_COMPRESSED_VCF),
        );
        let mut message = if blocked { runtime } else { outer }.toString();
        if let Some(cause) = runtime.getCause().and_then(|e| e.downcast_ref::<io::Error>()) {
            let path = if !closing {
                file
            } else if nested.is_some() {
                format!("{file}{}", FileExtensions::MD5)
            } else {
                let index = if blocked {
                    Tribble::tabixIndexPath(file)
                } else {
                    Tribble::indexPath(file)
                };
                let Ok(index) = index else { return io::Error::other(message); };
                index.display().to_string()
            };
            let class = match cause.kind() {
                io::ErrorKind::NotFound => "java.nio.file.NoSuchFileException",
                io::ErrorKind::PermissionDenied => "java.nio.file.AccessDeniedException",
                io::ErrorKind::IsADirectory | io::ErrorKind::NotADirectory | io::ErrorKind::ReadOnlyFilesystem =>
                    "java.nio.file.FileSystemException",
                _ => return io::Error::other(message),
            };
            message.push_str(&format!("\nCaused by: {class}: {path}"));
            if class == "java.nio.file.FileSystemException" {
                let os = cause.to_string();
                let reason = os.split_once(" (os error ").map_or(os.as_str(), |v| v.0);
                message.push_str(": ");
                message.push_str(reason);
            }
        }
        io::Error::new(err.kind(), message)
    }

    fn createNextShard(&mut self) -> io::Result<()> {
        self.close()?;
        self.shardIndex = self.shardIndex.wrapping_add(1);
        self.shardSize = 0;
        self.writer = Self::createNewWriter(&mut self.builder, &self.basePath, self.shardIndex)?;
        self.initializeShardHeader()
    }

    fn initializeShardHeader(&mut self) -> io::Result<()> {
        let header = self.header.as_ref().ok_or_else(||
            io::Error::other("Attempted to create new shard before header has been set"))?;
        if self.enableWriteHeader { self.writer.writeHeader(header) } else { self.writer.setHeader(header) }
    }

    fn installHeader(&mut self, header: &VCFHeader, write: bool) -> io::Result<()> {
        if self.header.is_some() { return Err(io::Error::other("Cannot redefine header")); }
        self.header = Some(header.clone());
        self.enableWriteHeader = write;
        self.initializeShardHeader()
    }
}

impl VariantContextWriter for ShardingVCFWriter {
    fn setHeader(&mut self, header: &VCFHeader) -> io::Result<()> {
        self.installHeader(header, false)
    }

    fn writeHeader(&mut self, header: &VCFHeader) -> io::Result<()> {
        self.installHeader(header, true)
    }

    fn close(&mut self) -> io::Result<()> {
        self.writer.close().map_err(|err| Self::fileError(
            err, Self::getShardFilename(&self.basePath, self.shardIndex), true,
        ))
    }
    fn checkError(&self) -> bool { self.writer.checkError() }

    fn add(&mut self, vc: VariantContext) -> io::Result<()> {
        if self.shardSize.wrapping_add(1) > self.maxVariantsPerShard { self.createNextShard()?; }
        self.writer.add(vc)?;
        self.shardSize = self.shardSize.wrapping_add(1);
        Ok(())
    }
}
