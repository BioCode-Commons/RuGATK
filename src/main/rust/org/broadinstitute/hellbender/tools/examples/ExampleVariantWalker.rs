//! Driving VCF arguments and traversal for both hidden variant examples.
use crate::{
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    feature_manager_native::{checkFeatureInput, getCodecForFile, Codec},
    gatk_path::GATKPath,
    interval_filtering_vcf_writer_native::Mode,
    main_program::ToolUsage,
    read_walker_native::ReadsPathDataSource,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::ReadIntervalOptions,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
    variant_walker_base_native::{internal, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::path::Path;
pub(crate) struct VariantArguments<'a> {
    input: Option<GATKPath<'a>>,
    intervals: ReadIntervalOptions,
    mode: Mode,
}
pub(crate) struct ExampleVariantWalker {
    walker: VariantWalkerBase,
    mode: Mode,
}
pub(crate) fn check_variant(file: &HtsPath, temp: Option<&Path>) -> HtsResult<()> {
    let uri = file.getURIString();
    checkFeatureInput(temp, file.toPath().map_err(user)?, uri)?;
    let actual = match getCodecForFile(uri)? {
        Codec::Vcf(_) | Codec::Vcf3(_) | Codec::Bcf(_) => return Ok(()),
        Codec::Bed(_) => "BEDFeature",
        Codec::IntervalList(_) => "Interval",
        Codec::Gff(_) => "Gff3Feature",
        _ => "Feature",
    };
    Err(user(format!("File {uri} is of the wrong type. It should contain Features of type VariantContext, but instead contains Features of type(s): [{actual}]")))
}
impl<'a> VariantArguments<'a> {
    pub(crate) fn specs(options: &mut Vec<Spec<'static>>, usage: ToolUsage) {
        options.extend([
            Spec::new("variant", "V", false, false).taggable(),
            Spec::new("variant-output-filtering", "", false, false),
        ]);
        if matches!(usage, ToolUsage::ExampleVariantWalker) {
            options.push(Spec::new("auxiliaryVariants", "av", false, false).taggable());
        }
    }
    pub(crate) fn bind(
        args: &'a ParsedArguments<'_>,
        usage: ToolUsage,
        intervals: ReadIntervalOptions,
    ) -> HtsResult<Option<Self>> {
        if !matches!(
            usage,
            ToolUsage::ExampleVariantWalker | ToolUsage::ExampleTwoPassVariantWalker
        ) {
            return Ok(None);
        }
        let input = GATKPath::fromArguments(args, "variant")?;
        let mode = match args.get("variant-output-filtering") {
            None | Some("null") => Mode::Anywhere,
            Some(v) => Mode::from_argument(v)?,
        };
        if !args.has("variant") {
            return Err(Failure(
                1,
                "Argument variant was missing: Argument 'variant' is required".into(),
            ));
        }
        Ok(Some(Self {
            input,
            intervals,
            mode,
        }))
    }
    pub(crate) fn open(
        self,
        args: &ParsedArguments<'_>,
        tracks: &mut Vec<FeatureDataSource>,
        reference: Option<&ReferenceContext>,
        reads: Option<&ReadsPathDataSource<'_>>,
        master: Option<&SAMSequenceDictionary>,
        temp: Option<&Path>,
    ) -> HtsResult<ExampleVariantWalker> {
        let source = self.input.as_ref().map(GATKPath::asHtsPath);
        if let Some(h) = source.filter(|f| !f.getRawInputString().starts_with("gendb://")) {
            check_variant(h, temp)?;
        }
        let read_info = reads.map(|r| (r.getHeader().getSequenceDictionary(), r.has_cram));
        let walker = VariantWalkerBase::newForTraversal(
            args,
            tracks,
            self.intervals,
            source,
            reference,
            master,
            read_info,
            temp,
        )?;
        if self.mode != Mode::Anywhere
            && args.values("intervals").is_empty()
            && args.values("exclude-intervals").is_empty()
        {
            return Err(Failure(1,"Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
        }
        Ok(ExampleVariantWalker {
            walker,
            mode: self.mode,
        })
    }
}
impl ExampleVariantWalker {
    pub(crate) fn traverse(
        mut self,
        mut apply: impl FnMut(&[SimpleInterval], Option<&str>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let result = self.walker.traverse(|vc| {
            let span = SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                .map_err(internal)?;
            let label = vc.toString().map_err(internal)?;
            apply(std::slice::from_ref(&span), Some(&label))
        });
        result.and(self.walker.close())
    }
    pub(crate) fn two_pass(
        mut self,
        args: &ParsedArguments<'_>,
        output: Option<&GATKPath<'_>>,
        seconds: f64,
        has_reads: bool,
    ) -> HtsResult<()> {
        let result = crate::example_two_pass_variant_walker::write(
            args,
            &mut self.walker,
            output.map(GATKPath::getRawInputString),
            self.mode,
            seconds,
            has_reads,
        );
        result.and(self.walker.close())
    }
}
