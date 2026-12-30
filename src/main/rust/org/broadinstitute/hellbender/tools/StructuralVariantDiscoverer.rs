//! Queryname-ordered structural variant discovery. Keep one group of raw
//! records at a time. Only simple and complex evidence survives the group.
#![allow(non_snake_case)]
use crate::{
    annotated_variant_producer::filterMergedVariantList,
    base_utils::simpleReverseComplement,
    cpx_interpreter,
    discover_variants_from_contig_alignments_sam_spark::{self as cli, Mode},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    read_walker_native::{self as walker, ReadsPathDataSource},
    reference_multi_spark_source::ReferenceMultiSparkSource,
    reference_spark_source::ReferenceSparkSource,
    reference_window_functions::IDENTITY_FUNCTION,
    segmented_cpx_extractor,
    sequence_dictionary_utils::validateDictionaries,
    structural_variation_discovery_pipeline_spark::broadcastCNVCalls,
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
    sv_discovery_input_metadata::SvDiscoveryInputMetaData as Metadata,
    sv_fine_tuned_alignments::{
        AlignmentSignatureBasicType as Signature,
        AssemblyContigWithFineTunedAlignments as Contig,
    },
    sv_simple_novel_adjacency_interpreter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{io::HtsPath, samtools::{SAMRecord, SortOrder}};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;

const DEFAULT_FILTERS: &[&str] = &["MappedReadFilter", "NotSecondaryAlignmentReadFilter"];
const SCORE_DIFF_TOLERANCE: f64 = 0.0;

#[derive(Default)]
struct StructuralVariantDiscoverer {
    currentContigName: Option<String>,
    alignments: Vec<AlignmentInterval>,
    primary: Option<Vec<u8>>,
    simple: Vec<Contig>,
    complex: Vec<Contig>,
}

impl StructuralVariantDiscoverer {
    fn apply(&mut self, read: &SAMRecord, canonical: &LinkedHashSet<&str>) -> HtsResult<()> {
        let name = read.tryGetReadName().map_err(|e| Failure(3, e.to_string()))?.unwrap_or("null");
        if self.currentContigName.as_deref() != Some(name) {
            self.processContigAlignments(canonical)?;
            self.currentContigName = Some(name.to_owned());
        }
        if !read.getSupplementaryAlignmentFlag() {
            let bases = read.tryGetReadBases().map_err(|e| Failure(3, e.to_string()))?
                .ok_or_else(|| user(format!("No primary line for {name}")))?;
            // The last non-supplementary record supplies the contig sequence.
            self.primary = Some(if read.getReadNegativeStrandFlag() {
                simpleReverseComplement(bases)
            } else {
                bases.to_vec()
            });
        }
        self.alignments.push(AlignmentInterval::fromRead(read)?);
        Ok(())
    }

    fn processContigAlignments(&mut self, canonical: &LinkedHashSet<&str>) -> HtsResult<()> {
        let Some(name) = self.currentContigName.take() else { return Ok(()) };
        let sequence = self.primary.take().ok_or_else(|| user(format!("No primary line for {name}")))?;
        let aligned = AlignedContig::new(name, sequence, Some(std::mem::take(&mut self.alignments)))?;
        if !aligned.hasGoodMQ() { return Ok(()); }
        for contig in aligned.reconstructContigFromBestConfiguration(canonical, SCORE_DIFF_TOLERANCE)? {
            match contig.getAlignmentSignatureBasicType() {
                Signature::SIMPLE_CHIMERA => self.simple.push(contig),
                Signature::COMPLEX => self.complex.push(contig),
                Signature::NORMAL | Signature::UNKNOWN => {}
            }
        }
        Ok(())
    }

    fn onTraversalSuccess<F>(mut self, metadata: &Metadata<'_, '_, F>) -> HtsResult<()> {
        let data = metadata.getReferenceData();
        self.processContigAlignments(data.getCanonicalChromosomesBroadcast())?;
        let mut calls = sv_simple_novel_adjacency_interpreter::makeInterpretation(
            &self.simple, metadata, None,
        )?;
        let reference = data.getReferenceBroadcast();
        let complex = cpx_interpreter::makeInterpretation(
            &self.complex, data.getReferenceSequenceDictionaryBroadcast(),
            |span| Ok(reference.getBases(span)?.as_ref().to_vec()),
        )?;
        let converted = segmented_cpx_extractor::extractFromClassifiedContigs(
            &complex, metadata, &self.complex, None,
        )?;
        calls.extend(converted.getMergedReinterpretedCalls());
        let filtered = filterMergedVariantList(calls, metadata.getDiscoverStageArgs())?;
        cli::writeAnnotatedVariants(metadata, filtered)
    }
}

pub(crate) fn traverse(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mode = Mode::Walker;
    let (thresholds, _) = cli::validateParams(mode, args)?;
    let output = args.get("outputVCFName").ok_or("Missing outputVCFName")?.to_owned();
    let mut filters = walker::sam::resolveReadFiltersWithStringency(
        args, DEFAULT_FILTERS, 0, None, args.get("read-validation-stringency"), false,
    )?.predicates(args)?;
    walker::library::check_header_arguments(args)?;
    let spec = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let reference = ReferenceMultiSparkSource::new(&spec, IDENTITY_FUNCTION)?;
    let dict = reference.getReferenceSequenceDictionary(None)?
        .ok_or_else(|| user("The reference sequence dictionary is missing."))?;
    let mut reads = ReadsPathDataSource::open(args, Some(reference.getReferencePath()), false)?;
    let result = (|| -> HtsResult<()> {
        let header = reads.getSharedHeader();
        let readDict = header.getSequenceDictionary();
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let cram = args.values("input").iter().any(|s| s.to_ascii_lowercase().ends_with(".cram"));
            validateDictionaries("reference", &sequences(&dict)?, "reads", &sequences(readDict)?, cram)?;
        }
        let (regions, unmapped) = walker::setReadTraversalBounds(args, readDict)?;
        reads.setTraversalBounds(&regions, unmapped)?;
        walker::filter_options::native::checkResolvedInstances(args)?;
        if header.getSortOrder() != SortOrder::queryname {
            return Err(user("This tool requires a queryname-sorted source of reads."));
        }
        let cnv = broadcastCNVCalls(&header, args.get("cnv-calls"))?;
        let mut lines = Vec::new();
        crate::variant_walker_base_native::getDefaultToolVCFHeaderLines(
            &mut lines, args, mode.name(), &mode.options(),
        )?;
        let logger = |line: &str| {
            if !matches!(args.get("verbosity"), Some("ERROR" | "WARNING" | "OFF")) {
                eprintln!("{line}");
            }
        };
        let metadata = Metadata::new(
            &thresholds, args.get("non-canonical-contig-names-file"), output,
            None, None, None, cnv.as_ref(), &header, &reference, &lines, Some(&logger),
        )?;
        let canonical = metadata.getReferenceData().getCanonicalChromosomesBroadcast();
        let mut state = StructuralVariantDiscoverer::default();
        let total = reads.traverse(&regions, unmapped, &mut filters, &mut state,
                                   |s, read| s.apply(read, canonical))?;
        walker::sam::report_filter_counts(args, &filters, total);
        state.onTraversalSuccess(&metadata)
    })();
    result.and(reads.close())
}

pub(crate) fn run_cli_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    cli::runMode(Mode::Walker, args)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{fs, time::{SystemTime, UNIX_EPOCH}};

    #[test]
    fn required_output_name_and_non_spark_arguments() {
        for flags in [
            vec!["-I", "in.sam", "-R", "ref.fasta"],
            vec!["-I", "in.sam", "-R", "ref.fasta", "--output", "out.vcf"],
            vec!["-I", "in.sam", "-R", "ref.fasta", "-O", "out.vcf", "--write-sam", "true"],
            vec!["-I", "in.sam", "-R", "ref.fasta", "-O", "out.vcf", "--spark-master", "local"],
        ] {
            let args: Vec<String> = flags.into_iter().map(str::to_owned).collect();
            assert!(matches!(cli::instanceMain(Mode::Walker, &args), Err(err) if err.0 == 1));
        }
    }

    #[test]
    fn check_order_ignore_secondary_and_flush_last_contig_to_named_file() {
        let dir = std::env::temp_dir().join(format!("rugatk-sv-walker-{}-{}",
            std::process::id(), SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos()));
        fs::create_dir(&dir).unwrap();
        let fasta = dir.join("ref.fasta");
        let sam = dir.join("input.sam");
        let out = dir.join("calls.vcf");
        let sq = "@SQ\tSN:20\tLN:1000\n";
        fs::write(&fasta, format!(">20\n{}\n", "A".repeat(1000))).unwrap();
        fs::write(dir.join("ref.fasta.fai"), "20\t1000\t4\t1000\t1001\n").unwrap();
        fs::write(dir.join("ref.dict"), format!("@HD\tVN:1.6\n{sq}")).unwrap();
        let args: Vec<_> = ["-I", sam.to_str().unwrap(), "-R", fasta.to_str().unwrap(),
            "--outputVCFName", out.to_str().unwrap(), "--add-output-vcf-command-line", "false"]
            .into_iter().map(str::to_owned).collect();
        let header = |order: &str| format!("@HD\tVN:1.6\tSO:{order}\n{sq}@RG\tID:rg\tSM:sample\n");
        let record = |name: &str, flag: i32, start: i32, cigar: &str| format!(
            "{name}\t{flag}\t20\t{start}\t60\t{cigar}\t*\t0\t0\t{}\t*\tRG:Z:rg\tNM:i:0\tAS:i:50\n",
            "A".repeat(100));
        let run = || cli::instanceMain(Mode::Walker, &args);
        fs::write(&sam, header("coordinate")).unwrap();
        assert!(matches!(run(), Err(e) if e.0 == 2 && e.1.contains("queryname-sorted")));
        assert!(!out.exists());
        let header = header("queryname");
        let orphan = record("orphan", 2048, 1, "100M");
        fs::write(&sam, format!("{header}{orphan}")).unwrap();
        assert!(matches!(run(), Err(e) if e.0 == 2 && e.1.contains("No primary line for orphan")));
        assert!(!out.exists());
        let mut input = header.clone();
        input.push_str(&record("first", 0, 1, "100M"));
        input.push_str(&record("secondary", 256, 101, "100M"));
        input.push_str(&record("tig", 0, 101, "50M50S"));
        input.push_str(&record("tig", 2048, 301, "50S50M"));
        fs::write(&sam, input).unwrap();
        run().unwrap();
        let vcf = fs::read_to_string(&out).unwrap();
        let rows: Vec<_> = vcf.lines().filter(|r| !r.starts_with('#')).collect();
        assert_eq!(rows.len(), 1);
        assert!(rows[0].starts_with("20\t150\tDEL_20_150_300\tA\t<DEL>\t"));
        assert!(rows[0].contains("CTG_NAMES=tig"));
        assert!(!dir.join("sample_merged_simple.vcf").exists());
        fs::write(&sam, header).unwrap();
        fs::remove_file(&out).unwrap();
        run().unwrap();
        let empty = fs::read_to_string(&out).unwrap();
        assert!(empty.contains("#CHROM\tPOS\tID") && empty.lines().all(|r| r.starts_with('#')));
        fs::remove_dir_all(&dir).unwrap();
    }
}
