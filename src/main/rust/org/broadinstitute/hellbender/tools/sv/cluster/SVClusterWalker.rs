//! Shared lifecycle, FASTA lookup, genotype population and sorted VCF output.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    canonical_sv_collapser::{BreakpointSummaryStrategy as Breakpoint, CanonicalSVCollapser},
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    grouped_sv_cluster::GroupedSVCluster,
    multi_variant_input_argument_collection::VARIANT,
    multi_variant_walker_native::MultiVariantWalker,
    ploidy_table::PloidyTable,
    queryname_sam::run_cli_with_temp,
    reference_context_native::ReferenceContext,
    sv_call_record::ActiveCall as Call,
    sv_call_record_utils::{argument, createWithIntervals, getVariantBuilder},
    sv_cluster_engine::{ClusteringType, SVClusterEngine},
    sv_stratification_engine::gatk,
    sv_stratify::addStratifyMetadata,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::SortingCollection, SAMSequenceDictionary as Dict},
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Allele, GenotypeBuilder, VariantContext as VC,
            VariantContextBuilder as Builder,
        },
        vcf::{
            VCFHeader, VCFHeaderLineCount as Count, VCFHeaderLineType as Kind, VCFInfoHeaderLine,
            VCFRecordCodec, VCFStandardHeaderLines,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode, sync::Arc};

const RECORDS: &str = "max-records-in-ram";
const OPTIONS: &[Spec<'static>] = &[
    VARIANT,
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("ploidy-table", "", false, false)
        .required()
        .taggable(),
    Spec::new("variant-prefix", "", false, false),
    Spec::new("enable-cnv", "", true, false),
    Spec::new("fast-mode", "", true, false),
    Spec::new("omit-members", "", true, false),
    Spec::new("breakpoint-summary-strategy", "", false, false),
    Spec::new("alt-allele-summary-strategy", "", false, false),
    Spec::new("flag-field-logic", "", false, false),
    Spec::new("algorithm", "", false, false),
    Spec::new("default-no-call", "", true, false),
    Spec::new(RECORDS, "", false, false),
];
pub(crate) struct Settings {
    pub(crate) collapser: CanonicalSVCollapser,
    pub(crate) algorithm: Option<ClusteringType>,
    pub(crate) enableCnv: bool,
    omitMembers: bool,
    defaultNoCall: bool,
    fastMode: bool,
    variantPrefix: Option<String>,
    maxRecordsInRam: i32,
}
impl Settings {
    fn parse(args: &ParsedArguments) -> HtsResult<Self> {
        let read = |name: &str, ty: &str, choices: &[&str], default: usize| -> HtsResult<usize> {
            let Some(raw) = args.get(name) else {
                return Ok(default);
            };
            choices.iter().position(|&c|c==raw).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {ty}. Allowed values are Possible values: {{{}}} ",choices.join(", "))))
        };
        let algorithm = [
            None,
            Some(ClusteringType::SingleLinkage),
            Some(ClusteringType::MaxClique),
        ][read(
            "algorithm",
            "CLUSTER_ALGORITHM",
            &["DEFRAGMENT_CNV", "SINGLE_LINKAGE", "MAX_CLIQUE"],
            1,
        )?];
        let breakpointSummaryStrategy = [
            Breakpoint::Median,
            Breakpoint::MinMax,
            Breakpoint::MaxMin,
            Breakpoint::Mean,
            Breakpoint::Representative,
        ][read(
            "breakpoint-summary-strategy",
            "BreakpointSummaryStrategy",
            &[
                "MEDIAN_START_MEDIAN_END",
                "MIN_START_MAX_END",
                "MAX_START_MIN_END",
                "MEAN_START_MEAN_END",
                "REPRESENTATIVE",
            ],
            4,
        )?];
        let mostSpecific = read(
            "alt-allele-summary-strategy",
            "AltAlleleSummaryStrategy",
            &["COMMON_SUBTYPE", "MOST_SPECIFIC_SUBTYPE"],
            0,
        )? == 1;
        read(
            "flag-field-logic",
            "FlagFieldLogic",
            &["OR", "AND", "ALWAYS_FALSE"],
            0,
        )?;
        Ok(Self {
            collapser: CanonicalSVCollapser {
                breakpointSummaryStrategy,
                mostSpecific,
            },
            algorithm,
            enableCnv: enabled(args, "enable-cnv", false),
            fastMode: enabled(args, "fast-mode", false),
            defaultNoCall: enabled(args, "default-no-call", false),
            omitMembers: enabled(args, "omit-members", false),
            variantPrefix: args.get("variant-prefix").map(str::to_owned),
            maxRecordsInRam: args
                .get(RECORDS)
                .map(|n| integer(RECORDS, n))
                .transpose()?
                .unwrap_or(10000),
        })
    }
}
fn createHeader(
    input: &VCFHeader,
    samples: Vec<String>,
    dict: &Dict,
    omit: bool,
    grouped: bool,
) -> HtsResult<VCFHeader> {
    let mut h = VCFHeader::fromMetaDataAndSamples(input.getMetaDataInInputOrder(), samples)
        .map_err(internal)?;
    h.setSequenceDictionary(dict).map_err(internal)?;
    h.addMetaDataLine(
        VCFStandardHeaderLines::getInfoLine("END")
            .map_err(internal)?
            .clone(),
    );
    h.addMetaDataLine(
        VCFInfoHeaderLine::new(
            "SVLEN",
            Count::UNBOUNDED,
            Kind::Integer,
            "Difference in length between REF and ALT alleles",
        )
        .map_err(internal)?,
    );
    for (key, kind, description) in [
        ("SVTYPE", Kind::String, "Type of structural variant"),
        ("END2", Kind::Integer, "Second position"),
        ("CHR2", Kind::String, "Second contig"),
        ("STRANDS", Kind::String, "First and second strands"),
    ] {
        h.addMetaDataLine(VCFInfoHeaderLine::new(key, 1, kind, description).map_err(internal)?);
    }
    for (key, description) in [
        ("ALGORITHMS", "Source algorithms"),
        ("MEMBERS", "Cluster variant ids"),
    ] {
        if omit && key == "MEMBERS" {
            continue;
        }
        h.addMetaDataLine(
            VCFInfoHeaderLine::new(key, Count::UNBOUNDED, Kind::String, description)
                .map_err(internal)?,
        );
    }
    h.addMetaDataLine(
        VCFStandardHeaderLines::getFormatLine("GT")
            .map_err(internal)?
            .clone(),
    );
    if grouped {
        addStratifyMetadata(&mut h)?;
    }
    Ok(h)
}
enum Engines {
    Single(SVClusterEngine),
    Grouped(GroupedSVCluster),
}
type Sorter = SortingCollection<VC, VCFRecordCodec, Box<dyn Fn(&VC, &VC) -> i32>>;
struct SVClusterWalker {
    settings: Settings,
    ploidyTable: PloidyTable,
    header: VCFHeader,
    dictionary: Dict,
    numVariantsBuilt: u32,
    orderError: std::rc::Rc<std::cell::RefCell<Option<Failure>>>,
    sortingBuffer: Sorter,
    engines: Engines,
}
impl SVClusterWalker {
    fn buildVariantContext(&mut self, call: Call) -> HtsResult<VC> {
        let id = self
            .settings
            .variantPrefix
            .as_ref()
            .map(|prefix| format!("{prefix}{:08x}", self.numVariantsBuilt));
        let samples = self.header.getGenotypeSamples();
        let current = call.site.getGenotypes().getGenotypes().map_err(internal)?;
        // The normal single-input case is already complete. Retaining the
        // validated context avoids rebuilding all sample offsets solely to
        // find that no genotype is missing.
        let complete = current.len() == samples.len()
            && current
                .iter()
                .zip(samples)
                .all(|(g, s)| g.getSampleName() == Some(s.as_str()) && g.getPloidy() != 0);
        let update = if complete {
            None
        } else {
            let refAllele = if self.settings.defaultNoCall {
                Allele::NO_CALL
            } else {
                call.site.getReference().clone()
            };
            let cn = matches!(call.svType, Type::DEL | Type::DUP | Type::CNV)
                && self.header.hasFormatLine("CN");
            let mut genotypes = current.to_vec();
            for g in &mut genotypes {
                if g.getPloidy() == 0 {
                    let mut rebuilt = GenotypeBuilder::fromGenotype(g);
                    rebuilt.alleles(vec![Allele::NO_CALL]);
                    *g = Arc::new(rebuilt.into_genotype());
                }
            }
            for sample in samples {
                if call.site.hasGenotype(sample.as_str()).map_err(internal)? {
                    continue;
                }
                let ploidy = self.ploidyTable.get(sample, call.site.getContig())?;
                if ploidy < 0 {
                    return Err(argument(format!("List length = {ploidy}")));
                }
                let mut b = GenotypeBuilder::withName(sample);
                b.attribute("ECN", ploidy).map_err(internal)?;
                if cn {
                    b.attribute("CN", ploidy).map_err(internal)?;
                }
                b.alleles(if ploidy == 0 {
                    vec![Allele::NO_CALL]
                } else {
                    let mut alleles = Vec::new();
                    alleles
                        .try_reserve_exact(ploidy as usize)
                        .map_err(internal)?;
                    alleles.resize(ploidy as usize, refAllele.clone());
                    alleles
                });
                genotypes.push(Arc::new(b.into_genotype()));
            }
            Some(genotypes)
        };
        let mut b = getVariantBuilder(call)?;
        if let Some(genotypes) = update {
            b.genotypeList(genotypes);
        }
        if let Some(id) = id {
            b.id(id.as_str());
            self.numVariantsBuilt = self.numVariantsBuilt.wrapping_add(1);
        }
        if self.settings.omitMembers {
            b.rmAttribute("MEMBERS");
        }
        b.makeOwned().map_err(internal)
    }
    fn write(&mut self, calls: Vec<Call>) -> HtsResult<()> {
        for call in calls {
            let vc = self.buildVariantContext(call)?;
            self.sortingBuffer.add(vc).map_err(internal)?;
            if let Some(error) = self.orderError.borrow_mut().take() {
                return Err(error);
            }
        }
        Ok(())
    }
    fn apply(
        &mut self,
        vc: VC,
        source: Option<&str>,
        reference: &mut ReferenceContext,
    ) -> HtsResult<()> {
        use std::rc::Rc;
        // Keep the original record available to error reporting through the
        // end of addAndFlush. Usually the cluster retains it beyond this call.
        let report = |vc: &VC, cause: Failure| {
            let mut b = Builder::fromVariant(vc);
            b.source(source);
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
        };
        let mut intervals = Vec::new();
        let site = createWithIntervals(&vc, &self.dictionary, Some(&mut intervals))
            .map_err(|cause| report(&vc, cause))?;
        let length = self
            .dictionary
            .getSequence(site.contigA)
            .ok_or_else(|| report(&vc, "Unknown contig".into()))?
            .getSequenceLength();
        let fast = self.settings.fastMode && site.svType != Type::CNV;
        let build = Call::prepare(&site, &vc, intervals);
        let (original, call) = if fast {
            // Fast mode drops non-carriers, so retain a separate input for
            // diagnostics only in this branch.
            let mut call = build(vc.clone());
            let mut carriers = Vec::new();
            for g in vc
                .getGenotypes()
                .iterator()
                .map_err(internal)
                .map_err(|cause| report(&vc, cause))?
            {
                if call.isCarrier(g).map_err(|cause| report(&vc, cause))? {
                    carriers.push(g.clone());
                }
            }
            let mut b = Builder::fromOwnedVariant(call.site);
            b.genotypeList(carriers);
            call.site = b
                .makeOwned()
                .map_err(internal)
                .map_err(|cause| report(&vc, cause))?;
            (Some(vc), Rc::new(call))
        } else {
            (None, Rc::new(build(vc)))
        };
        let done = match &mut self.engines {
            Engines::Single(e) => e.addAndFlush(call.clone(), length, reference),
            Engines::Grouped(e) => e.applyRecord(call.clone(), length, reference),
        };
        done.and_then(|items| self.write(items))
            .map_err(|cause| report(original.as_ref().unwrap_or(&call.site), cause))
    }
    fn onTraversalSuccess(
        &mut self,
        reference: &mut ReferenceContext,
        writer: &mut dyn VariantContextWriter,
    ) -> HtsResult<()> {
        let done = match &mut self.engines {
            Engines::Single(e) => e.flush(reference)?,
            Engines::Grouped(e) => e.onTraversalSuccess(reference)?,
        };
        self.write(done)?;
        let mut it = self.sortingBuffer.iterator().map_err(internal)?;
        if let Some(error) = self.orderError.borrow_mut().take() {
            return Err(error);
        }
        while it.hasNext() {
            let v = it.nextOrError().map_err(internal)?;
            if let Some(error) = self.orderError.borrow_mut().take() {
                return Err(error);
            }
            writer.add(v).map_err(writerError)?;
        }
        it.close();
        Ok(())
    }
}
fn execute(args: &ParsedArguments, tmp: Option<&Path>, grouped: bool) -> HtsResult<()> {
    let settings = Settings::parse(args)?;
    let source = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let mut reference = ReferenceContext::new(source.toPath().map_err(user)?)?;
    let dictionary = reference.getSequenceDictionary()?.clone();
    let mut walker = MultiVariantWalker::new(args, &dictionary)?;
    let ploidyTable = PloidyTable::new(args.get("ploidy-table").ok_or("Missing ploidy table")?)?;
    let mut writer = VariantWalkerBase::createVCFWriterWithDictionary(
        args,
        &mut Some(walker.getBestAvailableSequenceDictionary().clone()),
        args.get("output").ok_or("Missing output")?,
    )?;
    let status = (|| {
        let header = createHeader(
            walker.getHeaderForVariants(),
            walker.getSamplesForVariants(),
            &dictionary,
            settings.omitMembers,
            grouped,
        )?;
        writer.writeHeader(&header).map_err(writerError)?;
        if settings.maxRecordsInRam <= 0 {
            return Err(argument("maxRecordsInRam must be > 0"));
        }
        let coord = header.getVCFRecordComparator().map_err(internal)?;
        let orderError = std::rc::Rc::new(std::cell::RefCell::new(None));
        let issue = orderError.clone();
        let sortingBuffer = SortingCollection::newInstanceFromPaths(
            VCFRecordCodec::withMissingFields(VCFHeader::copy(&header), true).map_err(internal)?,
            Box::new(move |a: &VC, b: &VC| {
                coord.compare(a, b).unwrap_or_else(|err| {
                    issue.borrow_mut().get_or_insert_with(|| internal(err));
                    0
                })
            }) as Box<dyn Fn(&VC, &VC) -> i32>,
            settings.maxRecordsInRam,
            [tmp.map(Path::to_path_buf)
                .unwrap_or_else(std::env::temp_dir)],
        )
        .map_err(internal)?;
        let engines = if grouped {
            Engines::Grouped(GroupedSVCluster::onTraversalStart(
                args,
                &settings,
                &dictionary,
            )?)
        } else {
            Engines::Single(crate::sv_cluster::onTraversalStart(args, &settings)?)
        };
        let mut tool = SVClusterWalker {
            settings,
            ploidyTable,
            header,
            dictionary,
            numVariantsBuilt: 0,
            orderError,
            sortingBuffer,
            engines,
        };
        let result = walker
            .traverseWithSource(|index, vc| {
                tool.apply(
                    vc,
                    args.values("variant").get(index).map(String::as_str),
                    &mut reference,
                )
            })
            .and_then(|()| tool.onTraversalSuccess(&mut reference, writer.as_mut()));
        tool.sortingBuffer.cleanup();
        result
    })();
    status
        .and(walker.close())
        .and(reference.close())
        .and(writer.close().map_err(writerError))
}
pub(crate) fn run_cluster(
    args: &[impl AsRef<OsStr>],
    mut options: Vec<Spec<'static>>,
    grouped: bool,
) -> ExitCode {
    options.extend_from_slice(OPTIONS);
    options.extend(
        crate::variant_walker_base_native::OPTIONS
            .iter()
            .filter(|s| s.name != "variant" && s.name != "reference")
            .copied(),
    );
    run_cli_with_temp(
        args,
        &options,
        crate::gkl_bgzf::Level::Launcher,
        |args, tmp| execute(args, tmp, grouped),
    )
}
