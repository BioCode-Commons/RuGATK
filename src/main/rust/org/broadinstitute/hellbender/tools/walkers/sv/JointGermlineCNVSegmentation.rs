//! JointGermlineCNVSegmentation for local, pedigree-annotated inputs.
//! Clustering is streamed, then copy numbers are resolved per contig.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    binned_cnv_linkage::BinnedCNVLinkage,
    canonical_sv_collapser::{BreakpointSummaryStrategy as Breakpoint, CanonicalSVCollapser},
    failure::{Failure, HtsResult},
    gatksv_variant_context_utils::{copies, makeGenotypeAllelesFromCopyNumber},
    multi_variant_input_argument_collection::VARIANT,
    multi_variant_walker_native::MultiVariantWalker,
    queryname_sam::run_cli_with_temp,
    reference_context_native::ReferenceContext,
    sample_db::{PedigreeValidationType, SampleDB, Sex},
    sv_call_record::ActiveCall as Call,
    sv_call_record_utils::{argument, createWithIntervals, getVariantBuilder, state},
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Params,
    sv_cluster_engine::{ClusteringType, SVClusterEngine},
    sv_cluster_engine_factory::{
        createBinnedCNVDefragmenter, createCNVDefragmenter, createCanonical,
    },
    sv_clustering_parameters::ClusteringParameters,
    sv_stratification_engine::gatk,
    variant_context_getters_native::getAttributeAsInt,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary as Dict,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Allele, Genotype, GenotypeBuilder,
            VariantAttribute as Value, VariantContext as VC, VariantContextBuilder as Builder,
        },
        vcf::{
            VCFHeader, VCFHeaderLineCount as Count, VCFHeaderLineType as Kind, VCFInfoHeaderLine,
            VCFStandardHeaderLines,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{collections::HashMap, ffi::OsStr, process::ExitCode};

const QS: &str = "minimum-qs-score";
const FRACTION: &str = "min-sample-set-fraction-overlap";
const PADDING: &str = "defragmentation-padding-fraction";
const OVERLAP: &str = "clustering-interval-overlap";
const WINDOW: &str = "clustering-breakend-window";
const SIZE: &str = "clustering-size-similarity";
const MODEL: &str = "model-call-intervals";
const BREAKPOINT: &str = "breakpoint-summary-strategy";
const ALT: &str = "alt-allele-summary-strategy";
const PLOIDY: &str = "autosomal-ref-copy-number";
const DISTANCE: &str = "combine-variants-distance";
const MAX: &str = "max-distance";
const IGNORE: &str = "ignore-variants-starting-outside-interval";
const ARGUMENTS: &[(&str, Option<&str>)] = &[
    (QS, Some("20")),
    (FRACTION, Some("0.0")),
    (PADDING, Some("0.25")),
    (OVERLAP, Some("0.8")),
    (WINDOW, Some("10000000")),
    (SIZE, Some("0.0")),
    (MODEL, None),
    (BREAKPOINT, Some("MEDIAN_START_MEDIAN_END")),
    (ALT, Some("COMMON_SUBTYPE")),
    ("output", None),
    (PLOIDY, Some("2")),
    ("pedigree", None),
    ("max-records-in-ram", Some("10000")),
    (IGNORE, Some("false")),
    (DISTANCE, Some("0")),
    (MAX, Some("2147483647")),
    ("ref-padding", Some("1")),
];

struct CopyNumberAndEndRecord {
    copyNumber: i32,
    endPosition: i32,
}
struct JointGermlineCNVSegmentation {
    dictionary: Dict,
    db: SampleDB,
    samples: Vec<String>,
    minQS: i32,
    refAutosomalCopyNumber: i32,
    defragmenter: SVClusterEngine,
    clusterEngine: SVClusterEngine,
    currentContig: Option<String>,
    defragmentBuffer: Vec<Call>,
    outputBuffer: Vec<Call>,
}
fn getSamplePloidy(
    db: &SampleDB,
    autosomal: i32,
    sample: &str,
    contig: &str,
    g: Option<&Genotype>,
) -> HtsResult<i32> {
    if let Some(g) = g.filter(|g| g.hasExtendedAttribute("ECN")) {
        return getAttributeAsInt(g, "ECN", 0);
    }
    if !matches!(contig, "X" | "chrX" | "Y" | "chrY") {
        return Ok(autosomal);
    }
    let Some(data) = db.getSample(sample) else {
        return g
            .map(Genotype::getPloidy)
            .ok_or_else(|| state(format!("Sample {sample} is missing from the pedigree")));
    };
    Ok(match (data.sex, contig) {
        (Sex::FEMALE, "X" | "chrX") => 2,
        (Sex::FEMALE, "Y" | "chrY") => 0,
        _ => 1,
    })
}
fn correctGenotypePloidy(g: &Genotype, ploidy: i32, reference: &Allele) -> HtsResult<Vec<Allele>> {
    if matches!(g.getAlleles(),[a] if a.isNoCall()) {
        return copies(ploidy, &Allele::NO_CALL);
    }
    if g.getPloidy() > ploidy {
        return Err(state(format!(
            "Encountered genotype with ploidy {ploidy} but {} alleles.",
            g.getPloidy()
        )));
    }
    let mut alleles = g.getAlleles().to_vec();
    alleles
        .try_reserve_exact(ploidy as usize - alleles.len())
        .map_err(internal)?;
    alleles.resize(ploidy as usize, reference.clone());
    Ok(alleles)
}
fn prepareGenotype(
    db: &SampleDB,
    autosomal: i32,
    vc: &VC,
    g: &Genotype,
) -> HtsResult<Option<Genotype>> {
    let ploidy = getSamplePloidy(
        db,
        autosomal,
        g.getSampleName().ok_or("Missing sample")?,
        vc.getContig(),
        Some(g),
    )?;
    // The ploidy lookup (including ECN parsing) is mandatory. When no
    // allele would be added or dropped, giving a non-variant genotype an
    // ECN cannot change the subsequent nonVariant test.
    if ploidy == g.getPloidy() && nonVariant(g) {
        return Ok(None);
    }
    let mut b = GenotypeBuilder::fromGenotype(g);
    b.alleles(correctGenotypePloidy(g, ploidy, vc.getReference())?)
        .attribute("ECN", ploidy)
        .map_err(internal)?;
    let fixed = b.into_genotype();
    Ok((!nonVariant(&fixed)).then_some(fixed))
}
fn isNullCall(g: &Genotype) -> HtsResult<bool> {
    Ok(g.hasExtendedAttribute("CN") && getAttributeAsInt(g, "CN", 0)? == 0 && g.isNoCall())
}
fn nonVariant(g: &Genotype) -> bool {
    g.isHomRef() || (g.isNoCall() && !g.hasExtendedAttribute("CN"))
}

impl JointGermlineCNVSegmentation {
    fn createDepthOnlyFromGCNVWithOriginalGenotypes(&self, vc: VC) -> HtsResult<Option<Call>> {
        let genotypes = vc.getGenotypes().getGenotypes().map_err(internal)?;
        if let [g] = genotypes {
            if nonVariant(g) || getAttributeAsInt(g, "QS", 0)? < self.minQS || isNullCall(g)? {
                return Ok(None);
            }
        }
        let mut prepared = Vec::with_capacity(genotypes.len());
        for g in genotypes {
            if let Some(fixed) = prepareGenotype(&self.db, self.refAutosomalCopyNumber, &vc, g)? {
                prepared.push(fixed)
            }
        }
        let mut b = Builder::fromOwnedVariant(vc);
        b.attribute("ALGORITHMS", Value::List(vec!["depth".into()]))
            .genotypeList(prepared);
        let input = b.makeOwned().map_err(internal)?;
        let mut intervals = Vec::new();
        let projected = createWithIntervals(&input, &self.dictionary, Some(&mut intervals))?;
        let build = Call::prepare(&projected, &input, intervals);
        Ok(Some(build(input)))
    }
    fn buildAndSanitizeRecord(call: Call) -> HtsResult<VC> {
        let mut b = getVariantBuilder(call)?;
        b.rmAttributes(["MEMBERS", "ALGORITHMS"]);
        let genotypes = b
            .getGenotypes()
            .ok_or("Missing genotype collection")?
            .iterator()
            .map_err(internal)?
            .map(|g| {
                let mut fields = g.getExtendedAttributes();
                fields.remove("ECN");
                GenotypeBuilder::fromGenotypeWithAttributes(g, fields).into_genotype()
            })
            .collect::<Vec<_>>();
        b.genotypeList(genotypes);
        b.makeOwned().map_err(internal)
    }

    fn updateGenotypes(
        &self,
        vc: VC,
        prior: &HashMap<String, CopyNumberAndEndRecord>,
    ) -> HtsResult<VC> {
        let reference = vc.getReference();
        let alts = vc.getAlternateAlleles();
        if alts
            .iter()
            .any(|a| *a != Allele::SV_SIMPLE_DEL && *a != Allele::SV_SIMPLE_DUP)
        {
            let text = alts
                .iter()
                .map(Allele::getDisplayString)
                .collect::<Vec<_>>()
                .join(", ");
            return Err(argument(format!("At site {}:{} variant context contains alternate alleles in addition to CNV <DEL> and <DUP> alleles: [{text}]",vc.getContig(),vc.getStart())));
        }
        let mut an = 0i32;
        let mut del = 0i64;
        let mut dup = 0i64;
        let mut result = Vec::with_capacity(self.samples.len());
        for sample in &self.samples {
            let g = vc
                .getGenotype(sample.as_str())
                .map_err(internal)?
                .map(|g| g.as_ref());
            let mut genotype = match g {
                Some(g) => GenotypeBuilder::fromGenotype(g),
                None => GenotypeBuilder::withName(sample),
            };
            let ploidy = getSamplePloidy(
                &self.db,
                self.refAutosomalCopyNumber,
                sample,
                vc.getContig(),
                g,
            )?;
            an = an.wrapping_add(ploidy);
            let last = prior.get(sample.as_str());
            let (copy, alleles) =
                if let Some(active) = last.filter(|entry| entry.endPosition > vc.getStart()) {
                    (active.copyNumber, copies(ploidy, reference)?)
                } else if let Some(g) = g {
                    let copy = getAttributeAsInt(g, "CN", ploidy)?;
                    let alleles = if ploidy == g.getPloidy() {
                        g.getAlleles().to_vec()
                    } else {
                        makeGenotypeAllelesFromCopyNumber(copy, ploidy, reference)?
                    };
                    (copy, alleles)
                } else if last.is_some() {
                    (
                        ploidy,
                        makeGenotypeAllelesFromCopyNumber(ploidy, ploidy, reference)?,
                    )
                } else {
                    (ploidy, copies(ploidy, reference)?)
                };
            if g.is_some() {
                if alleles.contains(&Allele::SV_SIMPLE_DEL) {
                    del += alleles.iter().filter(|a| a.isNonReference()).count() as i64;
                } else if copy > ploidy {
                    dup += 1
                }
            }
            genotype
                .attribute("CN", copy)
                .map_err(internal)?
                .alleles(alleles);
            result.push(genotype.into_genotype());
        }
        let alts = alts.to_vec();
        let mut b = Builder::fromOwnedVariant(vc);
        b.genotypeList(result);
        if an > 0 {
            let count = |a: &Allele| {
                if *a == Allele::SV_SIMPLE_DEL {
                    del
                } else {
                    dup
                }
            };
            if let [alt] = alts.as_slice() {
                let ac = count(alt);
                b.attribute("AC", ac).attribute("AF", ac as f64 / an as f64);
            } else {
                // The Java multiallelic path writes raw counts as doubles.
                b.attribute(
                    "AC",
                    Value::List(alts.iter().map(|a| Value::Long(count(a))).collect()),
                )
                .attribute(
                    "AF",
                    Value::List(
                        alts.iter()
                            .map(|a| Value::Double(count(a) as f64))
                            .collect(),
                    ),
                );
            }
            b.attribute("AN", an);
        }
        b.makeOwned().map_err(internal)
    }
    fn sampleCopies(&self, vc: &VC) -> HtsResult<Vec<(String, CopyNumberAndEndRecord)>> {
        let mut copies = Vec::new();
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if g.hasExtendedAttribute("CN") {
                let copyNumber = getAttributeAsInt(g, "CN", self.refAutosomalCopyNumber)?;
                let endPosition = vc
                    .getAttributeAsInt("END", vc.getStart())
                    .map_err(argument)?;
                copies.push((
                    g.getSampleName().ok_or("Missing sample")?.to_owned(),
                    CopyNumberAndEndRecord {
                        copyNumber,
                        endPosition,
                    },
                ));
            }
        }
        Ok(copies)
    }
    fn resolveVariantContexts(&self, events: impl Iterator<Item = VC>) -> HtsResult<Vec<VC>> {
        let mut prior = HashMap::new();
        let mut resolved = Vec::new();
        for vc in events {
            // Read the original CN and END before transferring ownership.
            // As in Java, a failure while updating the site takes precedence.
            let copies = self.sampleCopies(&vc);
            resolved.push(self.updateGenotypes(vc, &prior)?);
            prior.extend(copies?);
        }
        Ok(resolved)
    }
    fn write(&self, calls: Vec<Call>, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        let mut sites = calls
            .into_iter()
            .map(Self::buildAndSanitizeRecord)
            .collect::<HtsResult<Vec<_>>>()?
            .into_iter();
        while let [first, rest @ ..] = sites.as_slice() {
            let mut end = first.getEnd();
            let mut n = 1;
            for site in rest {
                if site.getStart() >= end || site.getContig() != first.getContig() {
                    break;
                }
                end = end.max(site.getEnd());
                n += 1;
            }
            let group = self.resolveVariantContexts(sites.by_ref().take(n))?;
            for vc in group {
                writer.add(vc).map_err(writerError)?;
            }
        }
        Ok(())
    }
    fn processClusters(
        &mut self,
        reference: &mut ReferenceContext,
        writer: &mut dyn VariantContextWriter,
    ) -> HtsResult<()> {
        self.defragmentBuffer
            .extend(self.defragmenter.flush(reference)?);
        self.defragmentBuffer.sort_by_key(|v| v.site.getStart());
        for call in self.defragmentBuffer.drain(..) {
            let length = self
                .dictionary
                .getSequence(call.site.getContig())
                .ok_or("Unknown contig")?
                .getSequenceLength();
            self.outputBuffer
                .extend(self.clusterEngine.addAndFlush(call, length, reference)?);
        }
        self.outputBuffer
            .extend(self.clusterEngine.flush(reference)?);
        self.outputBuffer.sort_by_key(|v| v.site.getStart());
        let calls = std::mem::take(&mut self.outputBuffer);
        self.write(calls, writer)
    }
    fn apply(
        &mut self,
        group: &mut Vec<VC>,
        reference: &mut ReferenceContext,
        writer: &mut dyn VariantContextWriter,
    ) -> HtsResult<()> {
        let contig = group[0].getContig();
        if self.currentContig.as_deref().is_some_and(|c| c != contig) {
            self.processClusters(reference, writer)?;
        }
        if self.currentContig.as_deref() != Some(contig) {
            self.currentContig = Some(contig.to_owned());
        }
        let length = self
            .dictionary
            .getSequence(contig)
            .ok_or("Unknown contig")?
            .getSequenceLength();
        for vc in group.drain(..) {
            if let Some(call) = self.createDepthOnlyFromGCNVWithOriginalGenotypes(vc)? {
                if self.samples.len() == 1 {
                    self.defragmentBuffer
                        .extend(self.defragmenter.addAndFlush(call, length, reference)?);
                } else {
                    self.outputBuffer
                        .extend(self.clusterEngine.addAndFlush(call, length, reference)?);
                }
            }
        }
        Ok(())
    }
    fn traverse(
        &mut self,
        walker: &mut MultiVariantWalker,
        args: &ParsedArguments,
        reference: &mut ReferenceContext,
        writer: &mut dyn VariantContextWriter,
    ) -> HtsResult<()> {
        let mut pending = Vec::<VC>::new();
        let distance = number(args, DISTANCE, 0)?;
        let max = number(args, MAX, i32::MAX)?;
        let restrict = enabled(args, IGNORE, false);
        let intervals = if restrict {
            walker.getTraversalIntervals().to_vec()
        } else {
            Vec::new()
        };
        walker.traverseWithSource(|index, vc| {
            if restrict
                && !intervals.is_empty()
                && !intervals.iter().any(|r| {
                    r.getContig() == vc.getContig()
                        && r.getStart() <= vc.getStart()
                        && r.getEnd() >= vc.getStart()
                })
            {
                return Ok(());
            }
            if let Some(last) = pending.last() {
                if last.getContig() != vc.getContig()
                    || last.getStart() < vc.getStart().wrapping_sub(distance)
                    || pending[0].getStart() < vc.getStart().wrapping_sub(max)
                {
                    // The input that triggered the flush supplies the source
                    // and coordinate in MultiVariantWalker's exception.
                    self.apply(&mut pending, reference, writer)
                        .map_err(|cause| {
                            let mut b = Builder::fromVariant(&vc);
                            b.source(args.values("variant").get(index).map(String::as_str));
                            let text = b
                                .makeOwned()
                                .and_then(|v| v.toString())
                                .unwrap_or_else(|_| vc.toStringWithoutGenotypes());
                            let mut error = gatk(format!(
                                "Exception thrown at {}:{} {text}",
                                vc.getContig(),
                                vc.getStart()
                            ));
                            error.1.push_str("\nCaused by: ");
                            error.1.push_str(&cause.1);
                            error
                        })?;
                }
            }
            pending.push(vc);
            Ok(())
        })?;
        if !pending.is_empty() {
            self.apply(&mut pending, reference, writer)?;
        }
        self.processClusters(reference, writer)
    }
}

fn number(args: &ParsedArguments, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key)
        .map(|s| integer(key, s))
        .transpose()
        .map(|v| v.unwrap_or(default))
}
fn fraction(args: &ParsedArguments, key: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(key) else {
        return Ok(default);
    };
    double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))
}
fn collapser(args: &ParsedArguments) -> HtsResult<CanonicalSVCollapser> {
    let read = |name: &str, ty: &str, choices: &[&str]| -> HtsResult<usize> {
        let Some(raw) = args.get(name) else {
            return Ok(0);
        };
        choices.iter().position(|&c|c==raw).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {ty}. Allowed values are Possible values: {{{}}} ",choices.join(", "))))
    };
    let breakpointSummaryStrategy = [
        Breakpoint::Median,
        Breakpoint::MinMax,
        Breakpoint::MaxMin,
        Breakpoint::Mean,
        Breakpoint::Representative,
    ][read(
        BREAKPOINT,
        "BreakpointSummaryStrategy",
        &[
            "MEDIAN_START_MEDIAN_END",
            "MIN_START_MAX_END",
            "MAX_START_MIN_END",
            "MEAN_START_MEAN_END",
            "REPRESENTATIVE",
        ],
    )?];
    let mostSpecific = read(
        ALT,
        "AltAlleleSummaryStrategy",
        &["COMMON_SUBTYPE", "MOST_SPECIFIC_SUBTYPE"],
    )? == 1;
    Ok(CanonicalSVCollapser {
        breakpointSummaryStrategy,
        mostSpecific,
    })
}
fn getVCFWriter(
    args: &ParsedArguments,
    walker: &MultiVariantWalker,
    samples: &[String],
) -> HtsResult<Box<dyn VariantContextWriter>> {
    let mut lines = walker.getHeaderForVariants().getMetaDataInInputOrder();
    getDefaultToolVCFHeaderLines(&mut lines, args, "JointGermlineCNVSegmentation", ARGUMENTS)?;
    lines.push(
        VCFInfoHeaderLine::new(
            "SVLEN",
            Count::UNBOUNDED,
            Kind::Integer,
            "Difference in length between REF and ALT alleles",
        )
        .map_err(internal)?
        .into(),
    );
    lines.push(
        VCFInfoHeaderLine::new("SVTYPE", 1, Kind::String, "Type of structural variant")
            .map_err(internal)?
            .into(),
    );
    for field in ["AF", "AC", "AN"] {
        lines.push(
            VCFStandardHeaderLines::getInfoLine(field)
                .map_err(internal)?
                .clone()
                .into(),
        );
    }
    let mut writer = VariantWalkerBase::createVCFWriterWithDictionary(
        args,
        &mut Some(walker.getBestAvailableSequenceDictionary().clone()),
        args.get("output").ok_or("Missing output")?,
    )?;
    let header = VCFHeader::fromMetaDataAndSamples(lines, samples.to_vec()).map_err(internal)?;
    writer.writeHeader(&header).map_err(writerError)?;
    Ok(writer)
}
fn execute(args: &ParsedArguments) -> HtsResult<()> {
    let minQS = number(args, QS, 20)?;
    let refAutosomalCopyNumber = number(args, PLOIDY, 2)?;
    if refAutosomalCopyNumber < 0 {
        return Err(Failure(1,format!("Argument {PLOIDY} has a bad value: {refAutosomalCopyNumber}. minimum allowed value 0")));
    }
    let padding = fraction(args, PADDING, 0.25)?;
    let fractionOverlap = fraction(args, FRACTION, 0.0)?;
    let cluster = ClusteringParameters::new(
        fraction(args, OVERLAP, 0.8)?,
        fraction(args, SIZE, 0.0)?,
        number(args, WINDOW, 10_000_000)?,
        0.0,
    );
    let strategy = collapser(args)?;
    let input = HtsPath::new(args.get("reference").ok_or("Reference missing")?).map_err(user)?;
    let mut reference = ReferenceContext::new(input.toPath().map_err(user)?)?;
    let mut walker = MultiVariantWalker::new(args, reference.getSequenceDictionary()?)?;
    let outcome = (|| {
        let samples = walker.getSamplesForVariants();
        let pedigree = args.get("pedigree").ok_or("Missing pedigree")?;
        let db = SampleDB::createSampleDBFromPedigreeAndDataSources(
            Some(pedigree),
            &samples,
            PedigreeValidationType::STRICT,
        ).map_err(|mut error| {
            if let Ok(hts) = HtsPath::new(pedigree) {
                if let Ok(file) = hts.toPath() {
                    if matches!(file.try_exists(), Ok(false)) {
                        error.1.push_str(&format!("\nCaused by: java.nio.file.NoSuchFileException: {}", file.display()));
                    }
                }
            }
            error
        })?;
        let dictionary = walker.getBestAvailableSequenceDictionary().clone();
        let defragmenter = if let Some(path) = args.get(MODEL) {
            let bins = BinnedCNVLinkage::new(
                path,
                &dictionary,
                reference.getSequenceDictionary()?,
                walker.getTraversalIntervals(),
            )?;
            createBinnedCNVDefragmenter(strategy, padding, fractionOverlap, bins)
        } else {
            createCNVDefragmenter(strategy, padding, fractionOverlap)
        };
        let clusterEngine = createCanonical(
            ClusteringType::MaxClique,
            strategy,
            true,
            Params {
                depth: cluster,
                ..Params::new(args)?
            },
        );
        let mut tool = JointGermlineCNVSegmentation {
            dictionary,
            db,
            samples,
            minQS,
            refAutosomalCopyNumber,
            defragmenter,
            clusterEngine,
            currentContig: None,
            defragmentBuffer: Vec::new(),
            outputBuffer: Vec::new(),
        };
        let mut writer = getVCFWriter(args, &walker, &tool.samples)?;
        let result = tool.traverse(&mut walker, args, &mut reference, writer.as_mut());
        result.and(writer.close().map_err(writerError))
    })();
    outcome.and(walker.close()).and(reference.close())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut options = Vec::new();
    for &(name, _) in ARGUMENTS {
        options.push(match name {
            "output" => Spec::new(name, "O", false, false).required().taggable(),
            "pedigree" => Spec::new(name, "ped", false, false).required().taggable(),
            MODEL => Spec::new(name, "", false, false).taggable(),
            _ => Spec::new(name, "", name == IGNORE, false),
        })
    }
    options.push(VARIANT);
    options.push(
        Spec::new("reference", "R", false, false)
            .required()
            .taggable(),
    );
    options.extend(
        crate::variant_walker_base_native::OPTIONS
            .iter()
            .filter(|s| !matches!(s.name, "variant" | "reference"))
            .copied(),
    );
    run_cli_with_temp(
        args,
        &options,
        crate::gkl_bgzf::Level::Launcher,
        |args, _| execute(args),
    )
}
