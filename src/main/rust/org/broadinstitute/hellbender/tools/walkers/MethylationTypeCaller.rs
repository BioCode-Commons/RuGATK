//! MethylationTypeCaller.java. The base counts use one strand only. DP
//! counts the entire original pileup, including deletions and other bases.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::getDateTimeForDisplay,
    base_utils::{simpleBaseToBaseIndex, simpleReverseComplement},
    copy_number_argument_validation_utils::integer,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        CONVERTED_BASE_COVERAGE_KEY, METHYLATION_REFERENCE_CONTEXT_KEY,
        UNCONVERTED_BASE_COVERAGE_KEY,
    },
    locus_walker_context::LocusWalkerContext,
    locus_walker_contexts::LocusWalker,
    queryname_sam::{exception, getCommandLine},
    tool_status::{warnOnToolStatus, ToolStatus},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::RuntimeIOException, SAMFileHeader, SAMSequenceDictionary},
    variant::{
        variantcontext::{
            writer::{Options, OutputType, VariantContextWriter, VariantContextWriterBuilder},
            Allele, VariantAttribute, VariantContextBuilder,
        },
        vcf::{
            VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFHeaderLineType,
            VCFInfoHeaderLine, VCFMetadataLine, VCFSimpleHeaderLine, VCFStandardHeaderLines,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const TOOL: &str = "MethylationTypeCaller";
const REFERENCE_CONTEXT_LENGTH: i32 = 2;

struct MethylationTypeCaller {
    vcfWriter: Box<dyn VariantContextWriter>,
}

#[track_caller]
fn internal(e: impl std::fmt::Display) -> Failure {
    Failure(3, format!("{e}\nRust source: {}", std::panic::Location::caller()))
}

impl MethylationTypeCaller {
    fn createMethylationHeader(header: &SAMFileHeader, args: &ParsedArguments) -> HtsResult<VCFHeader> {
        let mut lines = Vec::<VCFMetadataLine>::new();
        if args.get("add-output-vcf-command-line") != Some("false") {
            let mut fields = VCFHeaderFields::new();
            fields.insert("ID", TOOL);
            fields.insert("CommandLine", getCommandLine(TOOL, args));
            fields.insert("Version", "4.7.0.0");
            fields.insert("Date", getDateTimeForDisplay()?);
            lines.push(VCFHeaderLine::new("source", TOOL).map_err(internal)?.into());
            lines.push(VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields)
                .map_err(internal)?.into());
        }
        for (id, kind, description) in [
            (UNCONVERTED_BASE_COVERAGE_KEY, VCFHeaderLineType::Integer,
                "Count of reads supporting methylation that are unconverted "),
            (CONVERTED_BASE_COVERAGE_KEY, VCFHeaderLineType::Integer,
                "Count of reads supporting methylation that are converted "),
            (METHYLATION_REFERENCE_CONTEXT_KEY, VCFHeaderLineType::String,
                "Forward Strand Reference context"),
        ] {
            lines.push(VCFInfoHeaderLine::new(id, 1, kind, description).map_err(internal)?.into());
        }
        lines.push(VCFStandardHeaderLines::getInfoLine("DP").map_err(internal)?.clone().into());
        lines.push(VCFStandardHeaderLines::getFormatLine("GT").map_err(internal)?.clone().into());
        let mut samples = header.getReadGroups().iter()
            .map(|rg| rg.getSample().map(str::to_owned).ok_or("Missing sample in the reads header"))
            .collect::<Result<Vec<_>, _>>()?;
        samples.sort_by(|a,b| a.encode_utf16().cmp(b.encode_utf16()));
        samples.dedup();
        VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)
    }
}

impl LocusWalker for MethylationTypeCaller {
    const REQUIRES_REFERENCE: bool = true;
    const OUTPUT_LEVEL: crate::gkl_bgzf::Level = crate::gkl_bgzf::Level::Launcher;
    const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("create-output-variant-md5", "OVM", true, false),
        Spec::new("sites-only-vcf-output", "", true, false),
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("lenient", "LE", true, false),
    ];

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &["WellformedReadFilter", "MappedReadFilter"]
    }

    fn needsReadNames(_args: &ParsedArguments) -> bool { false }

    fn onTraversalStart(
        args: &ParsedArguments, header: &SAMFileHeader, dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        if integer(args, "max-variants-per-shard", 0)? != 0 {
            return Err(Failure(69, "Sharded VCF output is unavailable for this walker".into()));
        }
        if args.get("verbosity") != Some("ERROR") {
            warnOnToolStatus(TOOL, ToolStatus::Experimental);
        }
        let output = HtsPath::new(args.get("output").ok_or("Missing output")?).map_err(user)?;
        let path = output.toPath().map_err(user)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder.clearOptions().setOutputPath(path).map_err(internal)?;
        if VariantContextWriterBuilder::determineOutputTypeFromFile(path).map_err(internal)?
            == OutputType::UNSPECIFIED
        {
            builder.setOutputFileType(OutputType::VCF).map_err(internal)?;
        }
        if args.get("create-output-variant-index") != Some("false") {
            builder.setReferenceDictionary(Some(dictionary.clone()))
                .setOption(Options::INDEX_ON_THE_FLY);
        }
        if args.get("sites-only-vcf-output") == Some("true") {
            builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);
        }
        if args.get("lenient") == Some("true") {
            builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
        }
        builder.setCreateMD5(args.get("create-output-variant-md5") == Some("true"));
        let mut vcfWriter = builder.build().map_err(|e| {
            if e.get_ref().is_some_and(|cause| cause.is::<RuntimeIOException>()) {
                exception("htsjdk.samtools.util.RuntimeIOException", e)
            } else { internal(e) }
        })?;
        vcfWriter.writeHeader(&Self::createMethylationHeader(header, args)?).map_err(internal)?;
        Ok(Self { vcfWriter })
    }

    fn apply(&mut self, mut context: LocusWalkerContext) -> HtsResult<()> {
        let referenceBase = context.getReferenceContext().ok_or("Missing reference")?;
        let (reverse, alt) = match referenceBase {
            b'C' => (false, b'T'),
            b'G' => (true, b'A'),
            _ => return Ok(()),
        };
        let elements = context.getAlignmentContext();
        let depth = elements.len() as i32;
        let mut counts = [0_i32;4];
        for e in elements {
            if e.reverse == reverse && !e.deletion {
                let index = simpleBaseToBaseIndex(e.base);
                if index >= 0 { counts[index as usize] += 1; }
            }
        }
        let unconvertedBases = counts[simpleBaseToBaseIndex(referenceBase) as usize];
        let convertedBases = counts[simpleBaseToBaseIndex(alt) as usize];
        if unconvertedBases + convertedBases == 0 { return Ok(()); }
        let bases = if reverse {
            simpleReverseComplement(&context.getReferenceBases(REFERENCE_CONTEXT_LENGTH, 0)?)
        } else {
            context.getReferenceBases(0, REFERENCE_CONTEXT_LENGTH)?.into_owned()
        };
        let info = [
            (CONVERTED_BASE_COVERAGE_KEY, VariantAttribute::Integer(convertedBases)),
            ("DP", VariantAttribute::Integer(depth)),
            (METHYLATION_REFERENCE_CONTEXT_KEY,
                VariantAttribute::String(String::from_utf8(bases).map_err(internal)?)),
            (UNCONVERTED_BASE_COVERAGE_KEY, VariantAttribute::Integer(unconvertedBases)),
        ];
        if self.vcfWriter.tryWriteUnfilteredSnp(
            context.contig, context.start, referenceBase, alt, &info,
        ).map_err(internal)? {
            return Ok(());
        }
        let alleles = vec![
            Allele::create([referenceBase], true).map_err(internal)?,
            Allele::create([alt], false).map_err(internal)?,
        ];
        let mut vcb = VariantContextBuilder::new();
        let pos = i64::from(context.start);
        vcb.chr(context.contig).start(pos).stop(pos).noID().alleles(alleles)
            .noGenotypes().unfiltered();
        // Unsupported writer types follow the fully validated builder.
        for (key, value) in info { vcb.attribute(key, value); }
        self.vcfWriter.add(vcb.makeOwned().map_err(internal)?).map_err(internal)
    }

    fn closeTool(mut self) -> HtsResult<()> { self.vcfWriter.close().map_err(internal) }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    MethylationTypeCaller::run_os(args)
}
