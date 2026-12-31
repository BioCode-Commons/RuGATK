//! Concordance.java VCF outputs. Only requested writers consume records.
//! Keep truth and evaluation headers separate, as in onTraversalStart.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::{appendWalkerArguments, getDateTimeForDisplay, TruthVersusEval},
    concordance_state::ConcordanceState::{self, *},
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::{util::RuntimeIOException, SAMSequenceDictionary},
    variant::{
        variantcontext::{
            writer::{Options, OutputType, VariantContextWriter, VariantContextWriterBuilder},
            VariantContext, VariantContextBuilder,
        },
        vcf::{
            VCFCodec, VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFHeaderLineType,
            VCFHeaderVersion, VCFInfoHeaderLine, VCFMetadataLine, VCFSimpleHeaderLine,
            VCFStreamRecord,
        },
    },
};
use std::{collections::BTreeMap, ffi::OsStr};

const TPFN: &str = "true-positives-and-false-negatives";
const TPFP: &str = "true-positives-and-false-positives";
const FTNFN: &str = "filtered-true-negatives-and-false-negatives";
const STATUS: &str = "STATUS";
const STATUS_DESCRIPTION: &str =
    "Truth status: TP/FP/FN for true positive/false positive/false negative.";

type Writer = Option<Box<dyn VariantContextWriter>>;

#[derive(Default)]
pub(super) struct Output {
    parameters: BTreeMap<&'static str, String>,
    command: Option<String>,
    truePositivesAndFalseNegativesVcfWriter: Writer,
    truePositivesAndFalsePositivesVcfWriter: Writer,
    filteredTrueNegativesAndFalseNegativesVcfWriter: Writer,
    evalBlockDecoder: Option<VCFCodec>,
}

fn error(err: impl ToString) -> Failure {
    Failure(3, err.to_string())
}

impl Output {
    pub(super) fn set(&mut self, name: &str, value: &str) -> HtsResult<()> {
        let key = match name {
            "tpfn" | TPFN => TPFN,
            "tpfp" | TPFP => TPFP,
            "ftnfn" | FTNFN => FTNFN,
            "OVI" | "create-output-variant-index" => "create-output-variant-index",
            "OVM" | "create-output-variant-md5" => "create-output-variant-md5",
            "LE" | "lenient" => "lenient",
            "sites-only-vcf-output" => "sites-only-vcf-output",
            "add-output-vcf-command-line" => "add-output-vcf-command-line",
            "jdk-deflater" | "use-jdk-deflater" => "use-jdk-deflater",
            _ => return Err(format!("Unsupported Concordance option {name}").into()),
        };
        if !matches!(key, TPFN | TPFP | FTNFN) && !matches!(value, "true" | "false") {
            return Err(format!("Argument {name} expects true or false").into());
        }
        if self.parameters.insert(key, value.to_owned()).is_some() {
            return Err(format!("Argument {name} was specified more than once").into());
        }
        Ok(())
    }

    pub(super) fn enabled(&self, key: &str, default: bool) -> bool {
        self.parameters.get(key).map_or(default, |v| v == "true")
    }

    fn requested(&self) -> bool {
        [TPFN, TPFP, FTNFN]
            .iter()
            .any(|key| self.parameters.contains_key(key))
    }

    pub(super) fn open(&mut self, truth: &VCFHeader, eval: &VCFHeader) -> HtsResult<()> {
        if !self.requested() {
            return Ok(());
        }
        let dictionary = truth.getSequenceDictionary().map_err(user)?;
        let status =
            VCFInfoHeaderLine::new(STATUS, 1, VCFHeaderLineType::String, STATUS_DESCRIPTION)
                .map_err(error)?;
        let defaults = self.getDefaultToolVCFHeaderLines()?;
        if self.parameters.contains_key(TPFN) {
            let mut header = truth.clone();
            header.addMetaDataLine(status.clone());
            for line in &defaults {
                header.addMetaDataLine(line.clone());
            }
            self.truePositivesAndFalseNegativesVcfWriter =
                self.createVCFWriter(TPFN, &header, &dictionary)?;
        }
        if self.parameters.contains_key(TPFP) || self.parameters.contains_key(FTNFN) {
            let mut header = eval.clone();
            if self.parameters.contains_key(TPFP) {
                for line in &defaults {
                    header.addMetaDataLine(line.clone());
                }
                header.addMetaDataLine(status.clone());
                self.truePositivesAndFalsePositivesVcfWriter =
                    self.createVCFWriter(TPFP, &header, &dictionary)?;
            }
            if self.parameters.contains_key(FTNFN) {
                header.addMetaDataLine(status);
                for line in &defaults {
                    header.addMetaDataLine(line.clone());
                }
                self.filteredTrueNegativesAndFalseNegativesVcfWriter =
                    self.createVCFWriter(FTNFN, &header, &dictionary)?;
            }
            // Only unfiltered evaluation-only records can be unparsed reference
            // blocks. Decode those lazily with their original, pre-STATUS header.
            if self.truePositivesAndFalsePositivesVcfWriter.is_some() {
                let mut codec = VCFCodec::default();
                let version = eval
                    .getVCFHeaderVersion()
                    .unwrap_or(VCFHeaderVersion::VCF4_2);
                codec.setVCFHeader(eval.clone(), version).map_err(error)?;
                self.evalBlockDecoder = Some(codec);
            }
        }
        Ok(())
    }

    fn createVCFWriter(
        &self,
        key: &str,
        header: &VCFHeader,
        dictionary: &Option<SAMSequenceDictionary>,
    ) -> HtsResult<Writer> {
        let path = &self.parameters[key];
        let mut builder = VariantContextWriterBuilder::new();
        builder.clearOptions().setOutputPath(path).map_err(error)?;
        // GATKVariantContextUtils.createVCFWriter defaults an unrecognized
        // file name to VCF before HTSJDK attempts to open the stream.
        if VariantContextWriterBuilder::determineOutputTypeFromFile(path).map_err(error)?
            == OutputType::UNSPECIFIED
        {
            builder.setOutputFileType(OutputType::VCF).map_err(error)?;
        }
        if self.enabled("create-output-variant-index", true) {
            builder
                .setReferenceDictionary(dictionary.clone())
                .setOption(Options::INDEX_ON_THE_FLY);
        }
        if self.enabled("lenient", false) {
            builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
        }
        if self.enabled("sites-only-vcf-output", false) {
            builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);
        }
        builder.setCreateMD5(self.enabled("create-output-variant-md5", false));
        let mut writer = builder.build().map_err(|e| {
            if e.get_ref()
                .is_some_and(|cause| cause.is::<RuntimeIOException>())
            {
                error(format!(
                    "htsjdk.samtools.util.RuntimeIOException: {e}\nRust source: {}:{}:{}",
                    file!(),
                    line!(),
                    column!()
                ))
            } else {
                error(e)
            }
        })?;
        writer.writeHeader(header).map_err(error)?;
        Ok(Some(writer))
    }

    fn annotateWithConcordanceState(
        vc: &VariantContext,
        state: ConcordanceState,
    ) -> HtsResult<VariantContext> {
        VariantContextBuilder::fromVariant(vc)
            .attribute(STATUS, state.getAbbreviation())
            .make()
            .map_err(error)
    }

    fn tryToWrite(
        writer: &mut Writer,
        record: Option<&VCFStreamRecord>,
        state: ConcordanceState,
        decoder: Option<&mut VCFCodec>,
    ) -> HtsResult<()> {
        let Some(writer) = writer else { return Ok(()) };
        let decoded;
        let vc = match record {
            Some(VCFStreamRecord::Parsed(vc)) => vc.as_ref(),
            Some(block @ VCFStreamRecord::ReferenceBlock { line, .. }) => {
                // A canonical reference block can only be an evaluation FP.
                // BCF and writers that transform genotypes fall back to the codec.
                if state == FALSE_POSITIVE
                    && writer
                        .tryWriteReferenceBlockWithInfo(block, STATUS, state.getAbbreviation())
                        .map_err(error)?
                {
                    return Ok(());
                }
                let codec = decoder.ok_or_else(|| error("Missing evaluation block decoder"))?;
                decoded = codec
                    .decode(line)
                    .map_err(error)?
                    .ok_or_else(|| error("Unexpected empty reference block"))?;
                &decoded
            }
            None => return Err(error("Missing concordance record for writer")),
        };
        writer
            .add(Self::annotateWithConcordanceState(vc, state)?)
            .map_err(error)
    }

    pub(super) fn write(&mut self, event: &TruthVersusEval<'_>) -> HtsResult<()> {
        match event.state {
            TRUE_POSITIVE | FALSE_NEGATIVE | FILTERED_FALSE_NEGATIVE => {
                Self::tryToWrite(
                    &mut self.truePositivesAndFalseNegativesVcfWriter,
                    event.truth,
                    event.state,
                    None,
                )?;
            }
            FALSE_POSITIVE | FILTERED_TRUE_NEGATIVE => {}
        }
        match event.state {
            TRUE_POSITIVE | FALSE_POSITIVE => Self::tryToWrite(
                &mut self.truePositivesAndFalsePositivesVcfWriter,
                event.eval,
                event.state,
                self.evalBlockDecoder.as_mut(),
            ),
            FILTERED_TRUE_NEGATIVE | FILTERED_FALSE_NEGATIVE => Self::tryToWrite(
                &mut self.filteredTrueNegativesAndFalseNegativesVcfWriter,
                event.eval,
                event.state,
                None,
            ),
            FALSE_NEGATIVE => Ok(()),
        }
    }

    pub(super) fn close(&mut self) -> HtsResult<()> {
        for writer in [
            &mut self.truePositivesAndFalsePositivesVcfWriter,
            &mut self.truePositivesAndFalseNegativesVcfWriter,
            &mut self.filteredTrueNegativesAndFalseNegativesVcfWriter,
        ]
        .into_iter()
        .flatten()
        {
            writer.close().map_err(error)?;
        }
        Ok(())
    }

    /// Barclay serializes supplied arguments in declaration order first, then
    /// defaults in that same order. Both sequences are part of the VCF output.
    pub(super) fn commandLine(
        &mut self,
        args: &[impl AsRef<OsStr>],
        summary: &str,
        filter: Option<&str>,
        truth: &str,
        eval: &str,
        intervals: &[&str],
        reference: Option<&str>,
    ) {
        if !self.requested() || !self.enabled("add-output-vcf-command-line", true) {
            return;
        }
        let mut command = String::from("Concordance");
        let append = |dst: &mut String, name: &str, value: &str| {
            dst.push_str(" --");
            dst.push_str(name);
            dst.push(' ');
            dst.push_str(value);
        };
        append(&mut command, "summary", summary);
        if let Some(value) = filter {
            append(&mut command, "filter-analysis", value);
        }
        for key in [TPFN, TPFP, FTNFN] {
            if let Some(value) = self.parameters.get(key) {
                append(&mut command, key, value);
            }
        }
        append(&mut command, "truth", truth);
        append(&mut command, "evaluation", eval);
        for i in intervals {
            append(&mut command, "intervals", i);
        }
        if let Some(path) = reference {
            append(&mut command, "reference", path);
        }
        self.command = Some(appendWalkerArguments(command, args, &mut self.parameters));
    }

    fn getDefaultToolVCFHeaderLines(&self) -> HtsResult<Vec<VCFMetadataLine>> {
        let Some(command) = &self.command else {
            return Ok(Vec::new());
        };
        let mut fields = VCFHeaderFields::new();
        fields.insert("ID", "Concordance");
        fields.insert("CommandLine", command.as_str());
        fields.insert("Version", "4.7.0.0");
        fields.insert("Date", getDateTimeForDisplay()?);
        Ok(vec![
            VCFHeaderLine::new("source", "Concordance")
                .map_err(error)?
                .into(),
            VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields)
                .map_err(error)?
                .into(),
        ])
    }
}
