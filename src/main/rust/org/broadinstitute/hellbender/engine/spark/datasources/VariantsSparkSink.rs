//! Local Disq single-file output, preserving the source partition order.
#![allow(non_snake_case)]
use crate::{
    non_checksum_local_file_system::OutputPermissions,
    failure::{Failure, HtsResult},
    variant_walker::native::user,
    variant_walker_spark::VariantWalkerSpark,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{
        variantcontext::{writer::{VariantContextWriter, VariantContextWriterBuilder}, VariantContext},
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

/// Disq consumes ordered variants. A source may also have no partitions,
/// distinct from a single partition that produces zero records.
pub(crate) trait VariantSource {
    fn started(&self) -> bool;
    fn noPartitions(&self) -> bool;
    /// Each getVariants call writes one ordered output partition. Most
    /// sources already expose just one body; HC can supply successive parts.
    fn hasNextPartition(&self) -> bool { false }
    fn getVariants(&mut self, emit: impl FnMut(VariantContext) -> HtsResult<()>) -> HtsResult<()>;
}

impl VariantSource for VariantWalkerSpark {
    fn started(&self) -> bool { VariantWalkerSpark::started(self) }
    fn noPartitions(&self) -> bool { VariantWalkerSpark::noPartitions(self) }
    fn getVariants(&mut self, mut emit: impl FnMut(VariantContext) -> HtsResult<()>) -> HtsResult<()> {
        VariantWalkerSpark::getVariants(self, |ctx| emit(ctx.getVariant()))
    }
}

fn writer(
    path: &Path, header: &VCFHeader, permissions: OutputPermissions,
) -> HtsResult<Box<dyn VariantContextWriter>> {
    let mut builder = VariantContextWriterBuilder::new();
    builder.clearOptions().setOutputVCFStream(permissions.createNew(path).map_err(user)?);
    let mut writer = builder.build().map_err(user)?;
    writer.writeHeader(header).map_err(user)?;
    Ok(writer)
}

impl VariantsSparkSink {
    // Disq emits a BGZF header independently of the partition body.
    // The Tabix index covers the full sequence dictionary and its final
    // chunk ends at the start of the empty BGZF terminator.
    #[cfg(feature = "gkl-bgzf")]
    fn writeVariantsSingle(
        part: &Path,
        index: Option<&Path>,
        walker: &mut impl VariantSource,
        header: &VCFHeader,
        permissions: OutputPermissions,
    ) -> HtsResult<()> {
        let writeLine = |stream: &mut BlockCompressedOutputStream, line: &str| {
            if line.is_ascii() {
                stream.write(line.as_bytes()).map_err(user)
            } else {
                let latin = line
                    .chars()
                    .map(|c| u8::try_from(c as u32).unwrap_or(b'?'))
                    .collect::<Vec<_>>();
                stream.write(&latin).map_err(user)
            }
        };
        let dict = header.getSequenceDictionary().map_err(user)?;
        let indexed = if index.is_some() {
            Some(dict.as_ref().ok_or("Missing Tabix dictionary")?)
        } else {
            None
        };
        let newIndex = || indexed.map(|d| AllRefsTabixIndexCreator::new(d, TabixFormat::VCF));
        let mut tbi = newIndex();
        let out = permissions.createNew(part).map_err(user)?;
        let mut stream = BlockCompressedOutputStream::new(out, Some(part)).map_err(user)?;
        let mut line = String::new();
        VCFWriter::writeHeaderTo(
            header,
            &mut line,
            VCFWriter::getVersionLine(),
            &part.display().to_string(),
        )
        .map_err(user)?;
        writeLine(&mut stream, &line)?;
        stream.flush().map_err(user)?;
        let headerEnd = stream.getFilePointer();
        let encoder = VCFEncoder::new(header.clone(), false, false);
        let mut start = headerEnd;
        let mut merger = None;
        loop {
            walker.getVariants(|variant| {
                if let Some(tbi) = &mut tbi {
                    tbi.addFeature(&variant, stream.getFilePointer() - start)
                        .map_err(user)?;
                }
                line.clear();
                encoder.write(&mut line, &variant).map_err(user)?;
                line.push('\n');
                writeLine(&mut stream, &line)
            })?;
            // Every headerless Disq part ends at a BGZF block boundary.
            // Only the merged file receives an empty gzip terminator.
            stream.flush().map_err(user)?;
            let last = stream.getFilePointer();
            let next = walker.hasNextPartition();
            if !next {
                stream.close().map_err(user)?;
                if walker.noPartitions() {
                    return Ok(());
                }
            }
            if let (Some(path), Some(mut creator)) = (index, tbi.take()) {
                // Always finalize the first part, even for a header-only
                // output. Another empty part has the same dictionary, no
                // references and zero bytes to add to the shifted offsets.
                if merger.is_none() || last != start {
                    let length = last - start;
                    let partial = creator.finalizeIndex(length).map_err(user)?;
                    // finalizeIndex and processIndex each take snapshots.
                    // Discard the builder before making the second one,
                    // and the temporary snapshot before merging all parts.
                    drop(creator);
                    if merger.is_none() {
                        merger = Some(TabixIndexMerger::new(
                            permissions.createNew(path).map_err(user)?, headerEnd >> 16,
                        ).map_err(user)?);
                    }
                    merger.as_mut().ok_or("Missing Tabix merger")?
                        .processIndex(&partial, length >> 16).map_err(user)?;
                }
                if !next {
                    merger.as_mut().ok_or("Missing Tabix merger")?
                        .finish(last >> 16).map_err(user)?;
                }
            }
            if !next { break; }
            start = last;
            tbi = newIndex();
        }
        Ok(())
    }

    pub(crate) fn writeVariants(
        output: &str,
        walker: &mut impl VariantSource,
        header: &VCFHeader,
        writeTabixIndex: bool,
        mask: Option<&str>,
        useJdkDeflater: bool,
    ) -> HtsResult<()> {
        Self::writeVariantsWithDeflater(output, walker, header, writeTabixIndex, useJdkDeflater, || {
            OutputPermissions::getUMask(mask).map_err(|e| Failure(3, e))
        })
    }

    // The read pipeline already resolved its Hadoop permissions for BAM
    // and index output. Preserve the path-before-umask order for VCF tools
    // that have not performed a prior write.
    pub(crate) fn writeVariantsWithDeflater(
        output: &str,
        walker: &mut impl VariantSource,
        header: &VCFHeader,
        writeTabixIndex: bool,
        useJdkDeflater: bool,
        getPermissions: impl FnOnce() -> HtsResult<OutputPermissions>,
    ) -> HtsResult<()> {
        #[cfg(not(feature = "gkl-bgzf"))]
        let _ = useJdkDeflater;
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
        let permissions = getPermissions()?;
        if let Some(parent) = parts.parent() {
            permissions.mkdirs(parent).map_err(user)?;
        }
        permissions.mkdir(parts).map_err(user)?;
        let part = parts.join(if compressed {
            "part-00000.vcf.gz"
        } else {
            "part-00000.vcf"
        });
        let index = (compressed && writeTabixIndex).then(|| parts.join("part-00000.vcf.gz.tbi"));
        let result = if compressed {
            #[cfg(feature = "gkl-bgzf")]
            {
                // Disq uses the HTSJDK defaults for the VCF header, the
                // terminatorless partition bodies and the merged Tabix index.
                crate::gkl_bgzf::with_compression(
                    crate::gkl_bgzf::Level::Launcher,
                    useJdkDeflater,
                    || Self::writeVariantsSingle(&part, index.as_deref(), walker, header, permissions),
                )
            }
            #[cfg(not(feature = "gkl-bgzf"))]
            {
                unreachable!()
            }
        } else {
            let mut stream = writer(&part, header, permissions)?;
            let result = loop {
                let body = walker.getVariants(|variant| stream.add(variant).map_err(user));
                if body.is_err() || !walker.hasNextPartition() { break body; }
            };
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
                use std::io::{self, Read, Write};
                let eof = BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK;
                let data = fs::File::open(path).map_err(user)?;
                let end = data
                    .metadata()
                    .map_err(user)?
                    .len()
                    .checked_sub(eof.len() as u64)
                    .ok_or_else(|| user("Truncated BGZF header"))?;
                let mut header = permissions.createNew(parts.join("header.bgz")).map_err(user)?;
                io::copy(&mut data.take(end), &mut header).map_err(user)?;
                permissions.createNew(parts.join("terminator")).map_err(user)?
                    .write_all(eof.as_ref()).map_err(user)?;
                permissions.createNew(parts.join("_SUCCESS")).map_err(user)?;
                // Existing indexes keep their mode when truncated.
                match permissions.createNew(Path::new(&dest)) {
                    Ok(_) => (),
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {
                        fs::File::create(dest).map_err(user)?;
                    }
                    Err(e) => return Err(user(e)),
                }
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
