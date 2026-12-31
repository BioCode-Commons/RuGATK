//! Keep only the ordered QD values between passes and replay the driving VCF.
#![allow(non_snake_case)]
use crate::{
    copy_ratio_segment::doubleStreamSum,
    counting_variant_filter::CountingVariantFilter,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::QUAL_BY_DEPTH_KEY,
    interval_filtering_vcf_writer_native::{IntervalFilteringVcfWriter, Mode},
    logging_utils::infoEnabled,
    multiple_pass_variant_walker,
    progress_meter::ProgressMeter,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    two_pass_variant_walker::TwoPassVariantWalker,
    variant_walker_base_native::{internal, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext, VariantContextBuilder},
    vcf::{VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
const OWNER: &str = "ExampleTwoPassVariantWalker";
const DISTANCE: &str = "QD_DIST";
const COPY: &str = "QD_COPY";
struct ExampleTwoPassVariantWalker<'w> {
    values: Vec<f64>,
    average: f64,
    variance: f64,
    next: usize,
    output: &'w mut dyn VariantContextWriter,
    has_reads: bool,
}
impl TwoPassVariantWalker for ExampleTwoPassVariantWalker<'_> {
    fn firstPassApply(&mut self, vc: VariantContext, _: &SimpleInterval) -> HtsResult<()> {
        self.values.push(
            vc.getAttributeAsDouble(QUAL_BY_DEPTH_KEY, 0.0)
                .map_err(internal)?,
        );
        Ok(())
    }
    fn afterFirstPass(&mut self) -> HtsResult<()> {
        let n = self.values.len();
        // The upstream singleton path retains both zero defaults, including IEEE division by zero on the second pass.
        if n > 1 {
            self.average = doubleStreamSum(self.values.iter().copied()) / (n as f64);
            self.variance = (1.0 / ((n - 1) as f64))
                * doubleStreamSum(self.values.iter().map(|q| {
                    let delta = q - self.average;
                    delta * delta
                }));
        }
        Ok(())
    }
    fn secondPassApply(&mut self, vc: VariantContext, _: &SimpleInterval) -> HtsResult<()> {
        let q = *self
            .values
            .get(self.next)
            .ok_or_else(|| internal("Unexpected variant during second pass"))?;
        self.next += 1;
        let distance = ((q - self.average) / self.variance.sqrt()).abs();
        let value = VariantContextBuilder::fromVariant(&vc)
            .attribute(DISTANCE, distance)
            .attribute(COPY, q)
            .make()
            .map_err(internal)?;
        self.output.add(value).map_err(writerError)
    }
    fn readFilterSummary(&self) -> String {
        format!(
            "No reads filtered by: {}",
            if self.has_reads {
                "WellformedReadFilter"
            } else {
                "AllowAllReadsReadFilter"
            }
        )
    }
}
pub(crate) fn write(
    args: &ParsedArguments<'_>,
    walker: &mut VariantWalkerBase,
    path: Option<&str>,
    mode: Mode,
    seconds: f64,
    has_reads: bool,
) -> HtsResult<()> {
    let mut header = walker.getHeaderForVariants().clone();
    for (key, description) in [
        (
            DISTANCE,
            "distance from the average QD value in the units of standard deviations",
        ),
        (COPY, "copy of the QD INFO field"),
    ] {
        header.addMetaDataLine(
            VCFInfoHeaderLine::new(key, 1, VCFHeaderLineType::Float, description)
                .map_err(internal)?,
        );
    }
    let path = path.ok_or_else(|| {
        exception(
            "java.lang.IllegalArgumentException",
            "Null object is not allowed here.",
        )
    })?;
    let mut dict = walker.getBestAvailableSequenceDictionary().cloned();
    let limit = crate::flow_based_argument_collection_native::integerArg(
        args,
        "max-variants-per-shard",
        0,
    )?;
    #[cfg(not(feature = "gkl-bgzf"))]
    if limit > 0 {
        return Err(Failure(
            69,
            "Sharded VCF output requires the gkl-bgzf feature".into(),
        ));
    }
    let raw = VariantWalkerBase::writerWithOptions(
        args,
        &mut dict,
        path,
        false,
        true,
        (limit > 0).then_some(limit),
    )?;
    let intervals = walker.getIntervals().to_vec();
    let mut underlying = None;
    let mut writer: Box<dyn VariantContextWriter + '_> = if mode == Mode::Anywhere {
        raw
    } else {
        let dest = underlying.insert(raw);
        Box::new(IntervalFilteringVcfWriter::new(
            dest.as_mut(),
            &intervals,
            mode,
            infoEnabled(),
        )?)
    };
    let run = (|| {
        writer.writeHeader(&header).map_err(writerError)?;
        let mut meter = ProgressMeter::with_disabled(seconds, !infoEnabled())?;
        meter.setRecordLabel("variants")?;
        meter.start()?;
        let mut traversal = ExampleTwoPassVariantWalker {
            values: Vec::new(),
            average: 0.0,
            variance: 0.0,
            next: 0,
            output: writer.as_mut(),
            has_reads,
        };
        multiple_pass_variant_walker::traverse(
            &mut traversal,
            walker,
            &CountingVariantFilter::fromList(None),
            &mut meter,
            OWNER,
        )?;
        if traversal.next != traversal.values.len() {
            return Err(Failure(3, "Input changed between variant passes".into()));
        }
        meter.stop()
    })();
    run.and(writer.close().map_err(writerError))
}
