//! Hidden ExampleVariantWalkerSpark projection for the local Spark backend.
use super::VariantWalkerSpark;
use crate::{
    failure::HtsResult,
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_path::GATKPath,
    gatk_tool_native::sequences,
    non_checksum_local_file_system::OutputPermissions,
    queryname_sam as cli,
    read_input_argument_collection::{bindReadValidationStringency, BoundReadPaths},
    read_walker_native::{self as rw, sam::ReadToolOptions},
    reads_spark_sink as sink,
    reads_spark_source::ReadsSparkSource,
    reference_context_native::ReferenceContext,
    spark_command_line_program::SparkCommandLineProgram,
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{samtools::ValidationStringency, variant::vcf::VCFReader};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{BufWriter, Write},
    process::ExitCode,
};

pub(crate) fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    use crate::standard_argument_definitions as names;

    let mut options = rw::ARGS.to_vec();
    options.retain(|s| {
        !matches!(
            s.name,
            "disable-bam-index-caching"
                | "add-output-sam-program-record"
                | "add-output-vcf-command-line"
        )
    });
    for s in &mut options {
        ReadToolOptions::preserve_flag_alias(s);
        if matches!(
            s.name,
            "input" | "read-index" | "reference" | "output" | "tmp-dir"
        ) {
            s.required = false;
            s.taggable = true;
        }
    }
    options.extend(rw::library::ARGUMENTS.iter().map(|(s, _)| *s));
    options.extend(super::ARGUMENTS);
    options.extend(sink::ARGUMENTS);
    options.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    options.extend([
        Spec::new("variant", "V", false, false).required(),
        Spec::new("auxiliaryVariants", "av", false, false).taggable(),
        Spec::new("program-name", "", false, false),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new(names::GATK_CONFIG_FILE_OPTION, "", false, false),
        Spec::new(
            names::NIO_MAX_REOPENS_LONG_NAME,
            names::NIO_MAX_REOPENS_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(
            names::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME,
            "",
            false,
            false,
        ),
    ]);
    crate::main_program::run_spark_example("ExampleVariantWalkerSpark", args, &options, execute)
}
fn execute(a: &ParsedArguments<'_>) -> HtsResult<()> {
    let aux = crate::example_interval_walker::variant_inputs(a, true)?.pop();
    let output = GATKPath::fromArguments(a, "output")?;
    let reference = GATKPath::fromArguments(a, "reference")?;
    let policy =
        bindReadValidationStringency(a)?.unwrap_or(ValidationStringency::DEFAULT_STRINGENCY);
    let inputs = BoundReadPaths::bindOptionalInputs(a)?;
    BoundReadPaths::bindIndices(a)?;
    crate::required_interval_argument_collection::ReadIntervalOptions::bind(a)?;
    let size =
        crate::flow_based_argument_collection_native::integerArg(a, "variantShardSize", 10000)?;
    let retries = rw::bindReadRetries(a)?;
    rw::sam::spark_filters(a, &["WellformedReadFilter"])?;
    let temp = GATKPath::fromArguments(a, "tmp-dir")?;
    let name = "ExampleVariantWalkerSpark";
    let temp = temp.as_ref().map(GATKPath::toPath).transpose()?;
    if retries < 0 {
        return Err(cli::exception(
            "java.lang.IllegalArgumentException",
            "maxRetries must be >= 0",
        ));
    }
    SparkCommandLineProgram::new(name,a).doWorkWithHeaderOnlyProperties(a,sink::takeUMask,|context,mask|{
 let reference_path=reference.as_ref().map(GATKPath::toPath).transpose()?;
 if inputs.len()>1{return Err(user("Sorry, we only support a single reads input for for this spark tool."));}
 // The optional alignment is opened for header validation only. The Java
 // VariantWalkerSpark always supplies a fresh empty ReadsContext to map().
 let reads=inputs.first().map(|h|ReadsSparkSource::withSource(h,policy.name(),reference_path,context.workers,0,None)).transpose()?;
 let read_dict=reads.as_ref().map(|s|s.getHeader().getSequenceDictionary());
 let mut features=aux.map(|f|{
 crate::example_variant_walker::check_variant(f.asHtsPath(),temp)?;
 FeatureDataSource::new(f.getFeaturePath(),f.getTag())
 }).transpose()?;
 let mut walker=VariantWalkerSpark::initializeVariants(a,size,context.maxTaskFailures,read_dict)?;
 let mut reference=reference_path.map(ReferenceContext::new).transpose()?;
 let result=(||{
 if let (Some(r),Some(src))=(&reference,&reads){
 if a.get("disable-sequence-dictionary-validation")!=Some("true"){
 crate::sequence_dictionary_utils::validateDictionaries("reference",&sequences(r.getSequenceDictionary()?)?,"reads",&sequences(src.getHeader().getSequenceDictionary())?,src.isCram)?;
 }}
 walker.computePartitionReadExtents()?;
 let _path=output.as_ref().ok_or_else(||cli::exception("java.lang.NullPointerException",r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.outputFile" is null"#))?.toPath()?;
 write_parts(&mut walker,a,OutputPermissions::getUMask(mask).map_err(internal)?,reference.as_mut(),features.as_mut())
 })();
 result.and(walker.reader.close().map_err(user)).and(reference.map_or(Ok(()),ReferenceContext::close)).and(features.map_or(Ok(()),|mut s|s.reader.close().map_err(user)))
 })
}

fn write_parts(
    walker: &mut VariantWalkerSpark,
    args: &ParsedArguments,
    permissions: OutputPermissions,
    mut reference: Option<&mut ReferenceContext>,
    mut features: Option<&mut FeatureDataSource>,
) -> HtsResult<()> {
    let dest = crate::pileup_spark::createOutput(args, permissions)?;
    // The local walker has one input split and at most one reduce partition.
    // Commit a part only after both traversal and the final flush succeed.
    let temp = dest.join("_temporary");
    let mut out = BufWriter::new(permissions.createNew(&temp).map_err(internal)?);
    let result = walker
        .getVariants(|context| {
            let v = context.getVariant();
            let (c, s, e) = (v.getContig(), v.getStart(), v.getEnd());
            writeln!(out, "Current variant: {}", v.toString().map_err(internal)?)
                .map_err(internal)?;
            if let Some(r) = &mut reference {
                let bases = r.getBases(c, s, e)?;
                writeln!(
                    out,
                    "\tOverlapping reference bases: {}\n",
                    String::from_utf8_lossy(&bases)
                )
                .map_err(internal)?;
            }
            if let Some(f) = &mut features {
                for other in f.getValues(c, s, e, 100_000)? {
                    crate::example_interval_walker::write_overlap(&mut out, other, "\t", ".")?;
                }
                writeln!(out).map_err(internal)?;
            }
            writeln!(out).map_err(internal)
        })
        .and_then(|_| out.flush().map_err(internal));
    drop(out);
    if result.is_err() || walker.noPartitions() {
        std::fs::remove_file(temp).map_err(internal)?;
        result?;
    } else {
        std::fs::rename(temp, dest.join("part-00000")).map_err(internal)?;
    }
    permissions
        .createNew(dest.join("_SUCCESS"))
        .map_err(internal)?;
    Ok(())
}
