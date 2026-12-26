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
        let mut tbi = match index {
            Some(_) => Some(AllRefsTabixIndexCreator::new(
                dict.as_ref().ok_or("Missing Tabix dictionary")?,
                TabixFormat::VCF,
            )),
            None => None,
        };
        let out = fs::File::create_new(part).map_err(user)?;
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
        walker.getVariants(|ctx| {
            let variant = ctx.getVariant();
            if let Some(tbi) = &mut tbi {
                tbi.addFeature(&variant, stream.getFilePointer() - headerEnd)
                    .map_err(user)?;
            }
            line.clear();
            encoder.write(&mut line, &variant).map_err(user)?;
            line.push('\n');
            writeLine(&mut stream, &line)
        })?;
        stream.flush().map_err(user)?;
        let last = stream.getFilePointer();
        stream.close().map_err(user)?;
        if walker.noPartitions() {
            // No partition exists to produce a partial Tabix index.
            return Ok(());
        }
        if let (Some(path), Some(mut creator)) = (index, tbi) {
            // Disq builds the index on a headerless partition, then
            // shifts it by the compressed header length. This also
            // adjusts empty linear bins and absent reference entries.
            let index = creator.finalizeIndex(last - headerEnd).map_err(user)?;
            let mut merger =
                TabixIndexMerger::new(fs::File::create_new(path).map_err(user)?, headerEnd >> 16)
                    .map_err(user)?;
            merger
                .processIndex(&index, (last - headerEnd) >> 16)
                .map_err(user)?;
            merger.finish(last >> 16).map_err(user)?;
        }
        Ok(())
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
