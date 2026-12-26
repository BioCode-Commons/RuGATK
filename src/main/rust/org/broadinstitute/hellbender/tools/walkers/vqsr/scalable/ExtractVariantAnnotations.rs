//! GATK 4.7.0.0 annotation extraction on indexed local variant files.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::validateOutputFiles,
    failure::{Failure, HtsResult},
    labeled_variant_annotations_data::LabeledVariantAnnotationsData as Data,
    labeled_variant_annotations_walker::{warn, LabeledVariantAnnotationsWalker as Walker},
    queryname_sam::exception,
    variant_walker_base_native::{enabled, internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{writer::VariantContextWriter, VariantContext};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{
    lang::{integer, j_str::JStr},
    util::random::Random,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};
const MAX: &str = "maximum-number-of-unlabeled-variants";
const SEED: &str = "reservoir-sampling-random-seed";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new(MAX, "", false, false),
    Spec::new(SEED, "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("resource", "", false, true).taggable(),
    Spec::new("annotation", "A", false, true).required(),
    Spec::new("mode", "", false, true),
    Spec::new("ignore-filter", "", false, true),
    Spec::new("ignore-all-filters", "", true, false),
    Spec::new("do-not-trust-all-polymorphic", "", true, false),
    Spec::new("resource-matching-strategy", "", false, false),
    Spec::new("omit-alleles-in-hdf5", "", true, false),
    Spec::new("do-not-gzip-vcf-output", "", true, false),
];

struct ExtractVariantAnnotations<'a> {
    data: Data<'a>,
    unlabeledDataReservoir: Option<Data<'a>>,
    rng: Random,
    maximumNumberOfUnlabeledVariants: i32,
    unlabeledIndex: i32,
    writer: Box<dyn VariantContextWriter>,
}
impl ExtractVariantAnnotations<'_> {
    fn nthPassApply(&mut self, walker: &mut Walker<'_>, vc: VariantContext) -> HtsResult<()> {
        let metadata = walker.extractVariantMetadata(&vc, self.unlabeledDataReservoir.is_some())?;
        if metadata.is_empty() {
            return Ok(());
        }
        let (labeled, unlabeled): (Vec<_>, Vec<_>) =
            metadata.into_iter().partition(|m| !m.labels.is_empty());
        if !labeled.is_empty() {
            self.data.add(&vc, labeled)?;
            Walker::writeExtractedVariantToVCF(self.writer.as_mut(), &vc, self.data.last())?;
        }
        if let Some(reservoir) = &mut self.unlabeledDataReservoir {
            if !unlabeled.is_empty() {
                if self.unlabeledIndex < self.maximumNumberOfUnlabeledVariants {
                    reservoir.add(&vc, unlabeled)?;
                } else {
                    // As in the release, the bound is the number of previously
                    // seen records. Do not use the count of individual alleles.
                    let j = self
                        .rng
                        .nextIntBounded(self.unlabeledIndex)
                        .map_err(internal)?;
                    if j < self.maximumNumberOfUnlabeledVariants {
                        reservoir.set(j as usize, &vc, unlabeled)?;
                    }
                }
                self.unlabeledIndex = self.unlabeledIndex.wrapping_add(1);
            }
        }
        Ok(())
    }
    fn afterNthPass(mut self, prefix: &str, omit: bool) -> HtsResult<()> {
        if self.data.size() == 0 {
            warn("Found no input variants for extraction. This may be because the specified genomic region contains no input variants of the requested type(s) or, if extracting training labels, because none of the input variants were contained in the resource VCFs or no resource VCFs were provided. The annotations HDF5 file will not be generated.");
        } else {
            self.data
                .writeHDF5(Path::new(&format!("{prefix}.annot.hdf5")), omit)?;
        }
        if let Some(reservoir) = self.unlabeledDataReservoir {
            if reservoir.size() == 0 {
                return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                "No unlabeled variants were present in the input VCF. Consider setting the maximum-number-of-unlabeled-variants argument to 0."));
            }
            reservoir.writeHDF5(Path::new(&format!("{prefix}.unlabeled.annot.hdf5")), omit)?;
        }
        self.writer.close().map_err(writerError)
    }
}
fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let parse = |key: &str| -> HtsResult<i32> {
        let Some(value) = args.get(key) else {
            return Ok(0);
        };
        integer::parseInt(&JStr::from(value)).map_err(|_|Failure(1,format!(
            "Argument {key} has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'.")))
    };
    let max = parse(MAX)?;
    if max < 0 {
        return Err(Failure(
            1,
            format!("Argument {MAX} has a bad value: {max}. minimum allowed value 0"),
        ));
    }
    let seed = parse(SEED)?;
    let prefix = args.get("output").unwrap();
    let mut resources = Vec::new();
    let mut source = VariantWalkerBase::new(args, &mut resources)?;
    let suffix = if enabled(args, "do-not-gzip-vcf-output", false) {
        ".vcf"
    } else {
        ".vcf.gz"
    };
    let output = format!("{prefix}{suffix}");
    validateOutputFiles(&[
        Path::new(&format!("{prefix}.annot.hdf5")),
        Path::new(&output),
    ])?;
    let mut walker = Walker::new(args, resources, source.getHeaderForVariants())?;
    let mut names = args.values("annotation").to_vec();
    names.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    let mut duplicates = Vec::new();
    names.dedup_by(|b, a| {
        if a != b {
            return false;
        }
        if duplicates.last() != Some(a) {
            duplicates.push(a.clone());
        }
        true
    });
    if !duplicates.is_empty() {
        warn(format!(
            "Ignoring duplicate annotations: [{}].",
            duplicates.join(", ")
        ));
    }
    let labels = walker.resourceLabels.clone();
    let make = || Data::new(&names, &labels, walker.useASAnnotations);
    // createVCFWriterAt moves the dictionary into the index creator.
    let header = walker.constructVCFHeader(args, &source)?;
    // ExtractVariantAnnotations closes the writer in afterNthPass only.
    // An early error must not flush pending bytes or generate sidecars.
    let mut writer = source.createVCFWriterWithClosePolicy(args, &output, true)?;
    writer.writeHeader(&header).map_err(writerError)?;
    if !labels.iter().any(|s| s == "training") {
        warn("No training set found! If you are using the downstream TrainVariantAnnotationsModel and ScoreVariantAnnotations tools, provide sets of known polymorphic loci marked with the training=true feature input tag. For example, --resource:hapmap,training=true hapmap.vcf");
    }
    if !labels.iter().any(|s| s == "calibration") {
        warn("No calibration set found! If you are using the downstream TrainVariantAnnotationsModel and ScoreVariantAnnotations tools and wish to convert scores to sensitivity with respect to a calibration set of variants, provide sets of known polymorphic loci marked with the calibration=true feature input tag. For example, --resource:hapmap,calibration=true hapmap.vcf");
    }
    let mut tool = ExtractVariantAnnotations {
        data: make(),
        unlabeledDataReservoir: (max > 0).then(make),
        rng: Random::new(i64::from(seed)),
        maximumNumberOfUnlabeledVariants: max,
        unlabeledIndex: 0,
        writer,
    };
    source.traverse(|vc| tool.nthPassApply(&mut walker, vc))?;
    tool.afterNthPass(prefix, enabled(args, "omit-alleles-in-hdf5", false))?;
    source.close()
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
