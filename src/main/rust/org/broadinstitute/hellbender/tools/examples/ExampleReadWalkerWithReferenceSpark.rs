//! Spark maps each read to one text record. Keep the physical file partitions.
use super::{write_error, write_reference_read};
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    non_checksum_local_file_system::OutputPermissions,
    reads_spark_source::{IndexedBamSplits, ReadsSparkSource},
    reference_context_native::ReferenceContext,
    spark_command_line_program::SparkCommandLineProgram,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsString,
    fs::{self, File},
    io::{BufWriter, Write},
    path::PathBuf,
    process::ExitCode,
};
pub(super) fn run(name: &str, argv: &[OsString], variants: bool) -> ExitCode {
    let mut specs = crate::example_walkers::spark_specs(false);
    for s in &mut specs {
        if s.name == "reference" {
            s.required = !variants;
        }
    }
    if variants {
        specs.push(crate::optional_variant_input_argument_collection::ARGUMENT);
        specs.push(Spec::new("groupVariantsBySource", "", true, false));
    }
    crate::main_program::run_spark_example(name, argv, &specs, |a| {
        SparkCommandLineProgram::new(name, a).doWorkWithProperties(
            a,
            crate::reads_spark_sink::takeUMask,
            |context, mask| {
                let permissions = OutputPermissions::getUMask(mask).map_err(|e| Failure(3, e))?;
                let ctx = GATKSparkTool::initializeInputs(context, a, &["WellformedReadFilter"])?;
                let reference = GATKPath::fromArguments(a, "reference")?
                    .map(|p| ReferenceContext::new(p.toPath()?))
                    .transpose()?;
                #[cfg(feature = "preview-file-tools")]
                if variants {
                    return super::spark_variants::run(ctx, a, permissions, reference);
                }
                let mut source = reference.ok_or("Missing required reference")?;
                let result = save(ctx, a, permissions, |out, read| {
                    write_reference_read(out, read, Some(&mut source))
                });
                result.and(source.close())
            },
        )
    })
}
pub(super) fn save(
    ctx: GATKSparkTool,
    a: &ParsedArguments,
    permissions: OutputPermissions,
    mut emit: impl FnMut(&mut BufWriter<File>, &SAMRecord) -> HtsResult<()>,
) -> HtsResult<()> {
    if matches!(a.get("output"), None | Some("null")) {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Output path is null".into(),
        ));
    }
    let mut reads = ctx.reads.ok_or("Missing reads")?;
    let source = GATKPath::fromArguments(a, "input")?.ok_or("Missing input")?;
    let path = source.toPath()?;
    let len = path.metadata().map_err(user)?.len();
    let (split, count) = ReadsSparkSource::bamPartitionLayout(
        len,
        bamPartitionSplitSize(a)?,
        a.get("use-nio") == Some("true"),
    );
    let mut groups = reads.fixPartitionsIfQueryGrouped();
    let mut sbi = path.as_os_str().to_owned();
    sbi.push(".sbi");
    let index = PathBuf::from(sbi);
    let mut splits = None;
    if count > 1 {
        if !path
            .extension()
            .is_some_and(|x| x.eq_ignore_ascii_case("bam"))
        {
            return Err(Failure(
                69,
                "Multiple text output partitions require a BAM input.".into(),
            ));
        }
        reads.includeFileSource()?;
        if index.is_file() {
            splits = Some(IndexedBamSplits::open(&index, len, split, count)?);
        }
    }
    let dir = crate::pileup_spark::createOutput(a, permissions)?;
    let part = |i: usize| dir.join(format!("part-{i:05}"));
    let mut created = 0usize;
    let result = (|| -> HtsResult<()> {
        let mut file = BufWriter::new(permissions.createNew(part(0)).map_err(write_error)?);
        created = 1;
        reads.forEachRead(
            ctx.filters,
            ctx.intervals.as_deref(),
            ctx.unmapped,
            |read| {
                let physical = match &mut splits {
                    Some(table) => table.partition(read)?,
                    None => ReadsSparkSource::bamPartitionIndex(read, split, count)?,
                };
                let target = groups.as_mut().map_or(physical, |g| {
                    g.putReadsWithTheSameNameInTheSamePartition(physical, read.getReadName())
                });
                if target + 1 < created {
                    return Err(Failure(3, "Non-monotonic input partition order".into()));
                }
                while created <= target {
                    file.flush().map_err(write_error)?;
                    file =
                        BufWriter::new(permissions.createNew(part(created)).map_err(write_error)?);
                    created += 1;
                }
                emit(&mut file, read)?;
                // TextOutputFormat terminates each record independently.
                file.write_all(b"\n").map_err(write_error)
            },
        )?;
        file.flush().map_err(write_error)?;
        drop(file);
        while created < count {
            permissions.createNew(part(created)).map_err(write_error)?;
            created += 1;
        }
        permissions
            .createNew(dir.join("_SUCCESS"))
            .map_err(write_error)?;
        Ok(())
    })();
    if result.is_err() {
        for i in 0..created {
            let _ = fs::remove_file(part(i));
        }
        let _ = fs::remove_dir(dir);
    }
    result
}
