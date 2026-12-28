//! Experimental GATK 4.7.0.0 merge of the MC3 truth set and Mutect2 calls.
#![allow(non_snake_case)]

use crate::{
    abstract_concordance_walker::{
        full_records::ConcordanceInputs, AbstractConcordanceWalker, TruthVersusEval,
    },
    concordance_state::ConcordanceState::*,
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    queryname_sam::run_cli_with_usage,
    variant_walker_base_native::{
        getDefaultToolVCFHeaderLines, internal, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, GenotypeBuilder, GenotypesContext, VariantAttribute,
        VariantContext, VariantContextBuilder,
    },
    vcf::{
        VCFHeader, VCFHeaderLineCount, VCFHeaderLineType,
        VCFInfoHeaderLine, VCFStandardHeaderLines, VCFStreamRecord,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode, sync::Arc};

pub const CENTERS_KEY: &str = "CENTERS";
pub const M2_CENTER_NAME: &str = "M2";
pub const MC3_REF_COUNT_KEY: &str = "NREF";
pub const MC3_ALT_COUNT_KEY: &str = "NALT";
pub const M2_FILTERS_KEY: &str = "M2_FILTERS";
const TOOL: &str = "MergeMutect2CallsWithMC3";

struct MergeMutect2CallsWithMC3<'a, 's> {
    args: &'a ParsedArguments<'s>,
    outputVcf: &'a str,
    vcfWriter: Option<Box<dyn VariantContextWriter>>,
    tumorSample: String,
    dict: Option<SAMSequenceDictionary>,
    #[cfg(feature = "gkl-bgzf")]
    maxVariantsPerShard: i32,
}

fn parsed(record: &VCFStreamRecord) -> HtsResult<&VariantContext> {
    match record {
        VCFStreamRecord::Parsed(vc) => Ok(vc.as_ref()),
        VCFStreamRecord::ReferenceBlock { .. } => Err(internal("Unexpanded reference block")),
    }
}

impl AbstractConcordanceWalker for MergeMutect2CallsWithMC3<'_, '_> {
    fn makeTruthVariantFilter(_: &VCFStreamRecord) -> bool { true }
    fn makeEvalVariantFilter(_: &VCFStreamRecord) -> bool { true }

    fn areVariantsAtSameLocusConcordant(
        truth: &VCFStreamRecord, eval: &VCFStreamRecord,
    ) -> HtsResult<bool> {
        let truth = parsed(truth)?;
        let eval = parsed(eval)?;
        let sameRefAllele = truth.getReference() == eval.getReference();
        // MC3 has a single ALT. Mutect2 may list it after other alleles.
        let alt = truth.getAlternateAlleles().first().ok_or_else(||
            internal("java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0")
        )?;
        Ok(sameRefAllele && eval.getAlternateAlleles().contains(alt))
    }

    fn onTraversalStart(&mut self, truth: &VCFHeader, eval: &VCFHeader) -> HtsResult<()> {
        let mut lines = truth.getMetaDataInSortedOrder().map_err(internal)?;
        VCFStandardHeaderLines::addStandardFormatLines(&mut lines, true, ["GT", "AD"])
            .map_err(internal)?;
        getDefaultToolVCFHeaderLines(
            &mut lines, self.args, TOOL,
            &[("output", None), ("truth", None), ("evaluation", None), ("confidence", None)],
        )?;
        lines.push(VCFInfoHeaderLine::new(
            M2_FILTERS_KEY, VCFHeaderLineCount::UNBOUNDED, VCFHeaderLineType::String,
            "M2 filters applied to variant.",
        ).map_err(internal)?.into());
        self.tumorSample = eval.getMetaDataLine("tumor_sample")
            .and_then(|line| line.getValue())
            .ok_or_else(|| internal(concat!(
                "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFHeaderLine.getValue()\" ",
                "because the return value of \"htsjdk.variant.vcf.VCFHeader.getMetaDataLine(String)\" is null"
            )))?.to_owned();
        let merged = VCFHeader::fromMetaDataAndSamples(lines, vec![self.tumorSample.clone()])
            .map_err(internal)?;
        #[cfg(feature = "gkl-bgzf")]
        let writer = VariantWalkerBase::createVCFWriterWithShardLimit(
            self.args, &mut self.dict, self.outputVcf, self.maxVariantsPerShard,
        )?;
        #[cfg(not(feature = "gkl-bgzf"))]
        let writer = VariantWalkerBase::createVCFWriterWithDictionary(
            self.args, &mut self.dict, self.outputVcf,
        )?;
        self.vcfWriter = Some(writer);
        self.vcfWriter.as_mut().unwrap().writeHeader(&merged).map_err(writerError)
    }

    fn apply(&mut self, event: TruthVersusEval<'_>) -> HtsResult<()> {
        let site = parsed(event.getTruthIfPresentElseEval())?;
        let eval = event.eval.map(parsed).transpose()?;
        let mut tumor = GenotypeBuilder::withAlleles(&self.tumorSample, site.getAlleles());
        // The Java branch depends on the presence of the M2 record, not of
        // its AD field. An M2 genotype without AD stays without AD.
        if let Some(call) = eval {
            let genotype = call.getGenotype(self.tumorSample.as_str()).map_err(internal)?
                .ok_or_else(|| internal(concat!(
                    "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getAD()\" ",
                    "because the return value of \"htsjdk.variant.variantcontext.VariantContext.getGenotype(String)\" is null"
                )))?;
            if let Some(ad) = genotype.getAD() { tumor.ADFromSlice(ad); }
        } else {
            tumor.ADFromSlice(&[
                site.getAttributeAsInt(MC3_REF_COUNT_KEY, 0).map_err(internal)?,
                site.getAttributeAsInt(MC3_ALT_COUNT_KEY, 0).map_err(internal)?,
            ]);
        }
        let mut builder = match event.state {
            TRUE_POSITIVE => Self::makeVariantContextBuilderWithM2Center(site),
            FALSE_POSITIVE => {
                // An M2-only site does not inherit the evaluation INFO or FILTER.
                let mut b = VariantContextBuilder::withLocation(
                    site.getSource().unwrap_or_default(), site.getContig(),
                    site.getStart().into(), site.getEnd().into(), site.getAlleles(),
                );
                b.attribute(CENTERS_KEY, M2_CENTER_NAME);
                b
            }
            FALSE_NEGATIVE => VariantContextBuilder::fromVariant(site),
            FILTERED_TRUE_NEGATIVE => return Ok(()),
            FILTERED_FALSE_NEGATIVE => {
                let mut b = Self::makeVariantContextBuilderWithM2Center(site);
                let filters = eval.ok_or_else(|| internal("Missing filtered evaluation record"))?
                    .filtersInIterationOrder().iter().map(VariantAttribute::from).collect::<Vec<_>>();
                b.attribute(M2_FILTERS_KEY, filters);
                b
            }
        };
        builder.genotypes(GenotypesContext::fromGenotypes(vec![Arc::new(tumor.into_genotype())]));
        let merged = builder.makeOwned().map_err(internal)?;
        self.vcfWriter.as_mut().ok_or_else(|| internal("Missing MC3 output writer"))?
            .add(merged).map_err(writerError)
    }
}

impl MergeMutect2CallsWithMC3<'_, '_> {
    fn makeVariantContextBuilderWithM2Center(mc3: &VariantContext) -> VariantContextBuilder {
        let mut centers: Vec<VariantAttribute> = mc3.getAttributeAsStringList(CENTERS_KEY, "")
            .into_iter().map(|s| VariantAttribute::String(s.unwrap_or_default())).collect();
        centers.push(M2_CENTER_NAME.into());
        let mut builder = VariantContextBuilder::fromVariant(mc3);
        builder.attribute(CENTERS_KEY, centers);
        builder
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(mut writer) = self.vcfWriter.take() {
            writer.close().map_err(writerError)?;
        }
        Ok(())
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    #[cfg(feature = "gkl-bgzf")]
    let maxVariantsPerShard = crate::sharding_vcf_writer_native::maxVariantsPerShard(
        args.get("max-variants-per-shard"),
    )?;
    let mut inputs = ConcordanceInputs::onStartup(args)?;
    let mut tool = MergeMutect2CallsWithMC3 {
        args, outputVcf: args.get("output").ok_or("Argument output was missing")?,
        tumorSample: String::new(), vcfWriter: None,
        dict: inputs.dict.take(),
        #[cfg(feature = "gkl-bgzf")]
        maxVariantsPerShard,
    };
    let result = inputs.traverse(&mut tool);
    let writer = tool.closeTool();
    let readers = inputs.onShutdown();
    result.and(writer).and(readers)
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    use crate::read_walker_native::sam::{makeReadFilter, sam_specs};
    let fields = [
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
        Spec::new("truth", "truth", false, false).required(),
        Spec::new("evaluation", "eval", false, false).required(),
        // Declared by AbstractConcordanceWalker, unused by its traversal.
        Spec::new("confidence", "C", false, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("create-output-variant-md5", "OVM", true, false),
        #[cfg(feature = "gkl-bgzf")]
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("sites-only-vcf-output", "", true, false),
        Spec::new("lenient", "LE", true, false),
        Spec::new("sequence-dictionary", "", false, false).taggable(),
        Spec::new("seconds-between-progress-updates", "", false, false),
        Spec::new("cloud-prefetch-buffer", "CPB", false, false),
        Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
    ];
    let mut options = sam_specs(false, &fields);
    for spec in &mut options {
        if spec.name == "input" {
            spec.required = false;
        }
        if matches!(spec.name, "reference" | "input" | "read-index" | "tmp-dir") {
            spec.taggable = true;
        }
    }
    let usage = ToolUsage::MergeMutect2CallsWithMC3;
    run_cli_with_usage(args, &options, crate::gkl_bgzf::Level::Launcher, Some(usage),
        |args| {
            let level = args.get("verbosity");
            let bound = crate::command_line_program_native::withVerbosity(
                level.filter(|s| *s != "null"),
                || {
                    for key in ["cloud-prefetch-buffer", "cloud-index-prefetch-buffer", "gcs-max-retries"] {
                        crate::copy_number_argument_validation_utils::integer(args, key, 0)?;
                    }
                    if let Some(raw) = args.get("seconds-between-progress-updates") {
                        use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
                        parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                            "Argument seconds-between-progress-updates has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
                        )))?;
                    }
                    // A concordance walker traverses variants, but the inherited
                    // read-filter descriptor still validates all bound options.
                    makeReadFilter(args, &[]).map(|_| ())
                },
            );
            if matches!(&bound, Err(problem) if problem.0 == 1) {
                usage.print_parse_error_usage();
            }
            bound?;
            if level == Some("null") {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            Ok(())
        },
        |parsed, temp, ()| {
            // AnnotatedIntervalCodec extracts its default config to a temporary
            // file during feature discovery, before traversal opens an output.
            if temp.is_some_and(|dir| dir.is_file()) {
                return Err(crate::queryname_sam::exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    "Unable to automatically instantiate codec org.broadinstitute.hellbender.utils.codecs.AnnotatedIntervalCodec",
                ));
            }
            execute(parsed)
        },
    )
}
