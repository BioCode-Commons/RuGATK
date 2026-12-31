//! Assembly and read recruitment shared by the evidence and discovery drivers.
#![allow(non_snake_case)]
use super::*;
use crate::{
    aligned_assembly_or_excuse::{
        writeAssemblySAMFile, writeIntervalFile, AlignedAssemblyOrExcuse,
    },
    fermi_lite_assembly_handler::FermiLiteAssemblyHandler,
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    qname_and_interval::QNameAndInterval,
    qname_finder::QNameFinder,
    reads_for_qnames_finder::ReadsForQNamesFinder,
    spark_context_factory::LocalSparkContext,
    structural_variation_discovery_arguments::FindBreakpointEvidenceSparkArgumentCollection,
};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
use std::collections::HashMap;

type Templates = HopscotchUniqueMultiMapSpark<QNameAndInterval>;
pub(crate) fn extendArguments(specs: &mut Vec<Spec<'static>>) {
    for name in [
        "k-size",
        "kmer-max-dust-score",
        "min-evidence-coverage-ratio",
        "min-coherent-evidence-coverage-ratio",
        "min-kmers-per-interval",
        "cleaner-max-intervals",
        "cleaner-min-kmer-count",
        "cleaner-max-copy-number",
        "assembly-to-mapped-size-ratio-guess",
        "max-fastq-size",
        "exclusion-interval-padding",
        "external-evidence-weight",
        "external-evidence-uncertainty",
        "adapter-sequence",
        "z-dropoff",
        "external-evidence",
        "breakpoint-intervals",
        "qname-intervals-mapped",
        "kmer-intervals",
        "qname-intervals-for-assembly",
        "fastq-dir",
        "target-link-file",
        "exclusion-intervals",
        "breakpoint-evidence-dir",
        "unfiltered-breakpoint-evidence-dir",
    ] {
        specs.push(Spec::new(name, "", false, false));
    }
    for name in [
        "include-mapping-location",
        "interval-only-assembly",
        "write-gfas",
        "pop-variant-bubbles",
        "remove-shadowed-contigs",
        "expand-assembly-graph",
    ] {
        specs.push(Spec::new(name, "", true, false));
    }
    specs.push(Spec::new(
        "assembled-contigs-output-order",
        "sort",
        false,
        false,
    ));
}
struct Settings {
    k: i32,
    dust: i32,
    min_words: i32,
    max_intervals: i32,
    min_count: i32,
    max_copy: i32,
    ratio: i32,
    threshold: f64,
    coherence: f64,
    weight: i32,
    uncertainty: i32,
    padding: i32,
    interval_only: bool,
    include_mapping: bool,
    sort: SortOrder,
    handler: FermiLiteAssemblyHandler,
}
fn invalid(field: &str, value: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("java.lang.IllegalArgumentException: invalid value provided to {field}: {value}"),
    )
}
impl Settings {
    fn parse(
        a: &ParsedArguments,
        p: &FindBreakpointEvidenceSparkArgumentCollection,
    ) -> HtsResult<Self> {
        let int = |key: &str, default: i32| match a.get(key) {
            Some(s) => s
                .parse::<i32>()
                .map_err(|_| Failure(1, format!("Argument {key} has a bad value: {s}."))),
            None => Ok(default),
        };
        let num = |key: &str, field: &str, default: i32, min: i32| {
            let n = int(key, default)?;
            if n < min {
                return Err(invalid(field, n));
            }
            Ok(n)
        };
        let weight = |key: &str, field: &str, n: f64| {
            let v = match a.get(key) {
                Some(s) => s
                    .parse::<f64>()
                    .map_err(|_| Failure(1, format!("Invalid {key}: {s}")))?,
                None => n / 42.855164,
            };
            if !(v > 0.) {
                return Err(invalid(
                    field,
                    rupicard_jdk::java::lang::double::toString(v),
                ));
            }
            Ok(v)
        };
        let flag = |key: &str, default: bool| a.get(key).map_or(default, |s| s == "true");
        let k = num("k-size", "kSize", 51, 1)?;
        let dust = num("kmer-max-dust-score", "maxDUSTScore", 49, 1)?;
        for (field, n, min) in [
            ("minEvidenceMapQ", p.minEvidenceMapQ, 0),
            ("minEvidenceMatchLength", p.minEvidenceMatchLength, 1),
            (
                "allowedShortFragmentOverhang",
                p.allowedShortFragmentOverhang,
                0,
            ),
            ("maxTrackedFragmentLength", p.maxTrackedFragmentLength, 1),
            (
                "highDepthCoveragePeakFactor",
                p.highDepthCoveragePeakFactor,
                1,
            ),
        ] {
            if n < min {
                return Err(invalid(field, n));
            }
        }
        let sort=match a.get("assembled-contigs-output-order").unwrap_or("coordinate"){
            "coordinate"=>SortOrder::coordinate,"queryname"=>SortOrder::queryname,
            value=>return Err(user(format!("We currently support only coordinate or query name sort order for assembly alignment SAM output. User provided sort order: {value}"))),
        };
        Ok(Self {
            k,
            dust,
            sort,
            threshold: weight(
                "min-evidence-coverage-ratio",
                "minEvidenceWeightPerCoverage",
                15.,
            )?,
            coherence: weight(
                "min-coherent-evidence-coverage-ratio",
                "minCoherentEvidenceWeightPerCoverage",
                7.,
            )?,
            min_words: num("min-kmers-per-interval", "minKmersPerInterval", 5, 1)?,
            max_intervals: num("cleaner-max-intervals", "cleanerMaxIntervals", 3, 1)?,
            min_count: num("cleaner-min-kmer-count", "cleanerMinKmerCount", 4, 1)?,
            max_copy: num("cleaner-max-copy-number", "cleanerMaxCopyNumber", 4, 1)?,
            ratio: num(
                "assembly-to-mapped-size-ratio-guess",
                "assemblyToMappedSizeRatioGuess",
                7,
                1,
            )?,
            interval_only: flag("interval-only-assembly", false),
            include_mapping: flag("include-mapping-location", true),
            padding: num(
                "exclusion-interval-padding",
                "exclusionIntervalPadding",
                0,
                0,
            )?,
            weight: num("external-evidence-weight", "externalEvidenceWeight", 10, 1)?,
            uncertainty: num(
                "external-evidence-uncertainty",
                "externalEvidenceUncertainty",
                150,
                1,
            )?,
            handler: FermiLiteAssemblyHandler {
                aligner_index_file: a
                    .get("aligner-index-image")
                    .ok_or("Missing index image")?
                    .to_owned(),
                max_fastq_size: num("max-fastq-size", "maxFASTQSize", 3000000, 1)?,
                fastq_dir: a.get("fastq-dir").map(PathBuf::from),
                write_gfas: flag("write-gfas", false),
                pop_variant_bubbles: flag("pop-variant-bubbles", false),
                remove_shadowed_contigs: flag("remove-shadowed-contigs", true),
                expand_assembly_graph: flag("expand-assembly-graph", true),
                z_dropoff: int("z-dropoff", 20)?,
            },
        })
    }
}

// Reopen the unfiltered stream for each pass. In particular, the names of
// mapped reads must also select their unmapped primary mates during assembly.
struct Source<'a> {
    partition_sizes: &'a [usize],
    context: &'a LocalSparkContext,
    args: &'a ParsedArguments<'a>,
}
impl Source<'_> {
    fn scan(&self, consume: impl FnMut(SAMRecord) -> HtsResult<()>) -> HtsResult<()> {
        let ctx =
            GATKSparkTool::initializeInputs(self.context, self.args, &["WellformedReadFilter"])?;
        let reads = ctx.reads.ok_or("Missing reads")?;
        reads.forEachOwnedRead(vec![], ctx.intervals.as_deref(), ctx.unmapped, consume)
    }
    fn getQNames(
        &self,
        meta: &ReadMetadata,
        spans: &[SVInterval],
        high: &SVIntervalTree,
        ratio: i32,
    ) -> HtsResult<Templates> {
        let mut finder = QNameFinder::forScan(&meta.header, spans, high);
        let mut pairs = Vec::new();
        self.scan(|r| {
            if let Some(pair) = finder.apply(&r)? {
                pairs.push(pair);
            }
            Ok(())
        })?;
        let capacity = i32::try_from(pairs.len())
            .ok()
            .and_then(|n| n.checked_mul(ratio))
            .ok_or("Template map capacity overflow")?;
        let mut names = Templates::new(capacity);
        for pair in pairs {
            names.add(pair)?;
        }
        if let Some(path) = self.args.get("qname-intervals-mapped") {
            QNameAndInterval::writeQNames(
                &mut BufWriter::new(createFile(path)?),
                path,
                names.iterator(),
            )?;
        }
        Ok(names)
    }
    fn handleAssemblies(
        &self,
        names: &Templates,
        count: usize,
        settings: &Settings,
        out: &mut Vec<AlignedAssemblyOrExcuse>,
    ) -> HtsResult<()> {
        let mut selected = Vec::new();
        self.scan(|r| {
            if SVReadFilter::isPrimaryLine(&r)
                && r.getReadName().is_some_and(|n| names.find(n).is_some())
            {
                selected.push(Ok::<_, String>(r));
            }
            Ok(())
        })?;
        let grouped =
            ReadsForQNamesFinder::new(names, count as i32, settings.include_mapping, selected)?;
        let mut index = None;
        for (id, reads) in grouped.iterator() {
            out.push(settings.handler.applyWithIndex(id, reads, &mut index)?);
        }
        Ok(())
    }
}

use crate::{
    extract_original_alignment_records_by_name_spark::readNameFile,
    hopscotch_set_spark::HopscotchSetSpark, kmer_and_interval::KmerAndInterval,
    kmer_cleaner::KmerCleaner, qname_interval_finder::QNameIntervalFinder,
    qname_kmerizer::QNameKmerizer, sv_kmer::SVKmer, sv_kmer_long::SVKmerLong,
    sv_kmerizer::SVKmerizer,
};
fn killSet(args: &ParsedArguments, k: i32) -> HtsResult<HopscotchSetSpark<SVKmerLong>> {
    let path = args.get("kmers-to-ignore").ok_or("Missing kmer file")?;
    let bytes = readNameFile(path)?;
    let mut kill = HopscotchSetSpark::new((bytes.len() / (k as usize + 1)) as i32);
    for line in String::from_utf8_lossy(&bytes).lines() {
        let n = line.encode_utf16().count();
        if n != k as usize {
            return Err(Failure(
                3,
                format!(
                    "SVKmer kill set contains a line of length {n} but we were expecting K = {k}"
                ),
            ));
        }
        let word = SVKmerizer::new(line.as_bytes(), k, 1, SVKmerLong::new(k)?)
            .next()
            .ok_or_else(|| {
                Failure(
                    3,
                    format!("Unable to kmerize the kmer kill set string '{line}'."),
                )
            })?;
        kill.add(word)?;
    }
    if let Some(seq) = args.get("adapter-sequence") {
        SVKmerLong::new(k)?;
        for word in SVKmerizer::stream(seq.as_bytes(), k, 0, SVKmerLong::default()) {
            kill.add(word.canonical(k)?)?;
        }
    }
    Ok(kill)
}
impl Source<'_> {
    fn removeUbiquitousKmers(
        &self,
        meta: &ReadMetadata,
        p: &Settings,
        map: &mut HopscotchUniqueMultiMapSpark<KmerAndInterval>,
    ) -> HtsResult<()> {
        use crate::sv_kmer_counter::KmerCounter;
        let span = meta.getMedianPartitionSpan();
        if span == 0 {
            return Err(Failure(
                3,
                "java.lang.ArithmeticException: / by zero".into(),
            ));
        }
        // The upstream division uses two ints before conversion to float.
        let per_locus = span
            .wrapping_add(meta.avgReadLen)
            .wrapping_sub(p.k)
            .wrapping_div(span) as f32;
        let max_parts = (p.max_copy as f32 * per_locus) as i32;
        // Unlike the earlier interval-based pass, truncate rather than round.
        let max_count = (p.max_copy as f32 * meta.getAccurateKmerCoverage(p.k)) as i32;
        if map.size() == 0 {
            return Ok(());
        }
        let counter = KmerCounter::new(p.k, map.size() as i32, map);
        let mut totals = HashMap::<SVKmerLong, (usize, i32, i32)>::new();
        let mut part = 0;
        let mut offset = 0;
        self.scan(|r| {
            // Consume the original boundaries before applying either read filter.
            while self.partition_sizes.get(part) == Some(&offset) {
                part += 1;
                offset = 0;
            }
            if part >= self.partition_sizes.len() {
                return Err(Failure(3, "Extra reads on BAM replay".into()));
            }
            offset += 1;
            if SVReadFilter::notJunk(&r) && SVReadFilter::isPrimaryLine(&r) {
                counter.visitSelected(&r, |word| {
                    let (last, parts, count) = totals.entry(word).or_insert((usize::MAX, 0, 0));
                    if *last != part {
                        *last = part;
                        *parts += 1;
                    }
                    *count = count.wrapping_add(1);
                    Ok(())
                })?;
            }
            Ok(())
        })?;
        if offset != self.partition_sizes[part..].iter().sum::<usize>() {
            return Err(Failure(3, "Missing reads on BAM replay".into()));
        }
        for (key, (_, parts, count)) in totals {
            if parts > max_parts || count > max_count {
                while map.remove(&key) {}
            }
        }
        Ok(())
    }

    fn addAssemblyQNames(
        &self,
        names: &mut Templates,
        n: usize,
        meta: &ReadMetadata,
        p: &Settings,
        out: &mut Vec<AlignedAssemblyOrExcuse>,
    ) -> HtsResult<()> {
        let kill = killSet(self.args, p.k)?;
        let mut collector = QNameKmerizer::new(names, &kill, p.k, p.dust);
        let mut entries = Vec::<(KmerAndInterval, i32)>::new();
        let mut index = HashMap::new();
        self.scan(|r| {
            for (key, freq) in collector.apply(&r)? {
                let i = *index.entry(key).or_insert_with(|| {
                    entries.push((key, 0));
                    entries.len() - 1
                });
                entries[i].1 = entries[i].1.wrapping_add(freq);
            }
            Ok(())
        })?;
        drop(index);
        let effective = meta.getAccurateKmerCoverage(p.k);
        let haploid = effective / 2.0;
        let round = |x: f32| (x as f64 + 0.5).floor() as i32;
        let min = p.min_count.max(round(haploid - 3.0 * haploid.sqrt()));
        let max = round(p.max_copy as f32 * effective);
        let cleaner = KmerCleaner::new(
            entries.iter().copied(),
            i32::try_from(entries.len())
                .map_err(|_| Failure(3, "Too many distinct kmers".into()))?,
            min,
            max,
            p.max_intervals,
        )?;
        let mut counts = vec![0; n];
        for k in cleaner.iterator() {
            counts[k.getIntervalId() as usize] += 1;
        }
        let keep = |i: i32| counts[i as usize] >= p.min_words;
        for (i, c) in counts.iter().enumerate() {
            if *c < p.min_words {
                out.push(AlignedAssemblyOrExcuse::Excuse {
                    interval_id: i as i32,
                    message: "FASTQ not written -- too few kmers".to_owned(),
                });
            }
        }
        if !out.is_empty() {
            let mut retained = Templates::new(names.capacity() as i32);
            for p in names.iterator() {
                if keep(p.getIntervalId()) {
                    retained.add(QNameAndInterval::new(p.getQName(), p.getIntervalId()))?;
                }
            }
            *names = retained;
        }
        let mut filtered: Vec<_> = cleaner
            .iterator()
            .filter(|v| keep(v.getIntervalId()))
            .copied()
            .collect();
        // Reproduce Spark partition order and the upstream table's home buckets
        // without reserving a reference-sized array for a small input region.
        let np = self.partition_sizes.len() as i32;
        let bases = meta.header.getSequenceDictionary().getReferenceLength();
        let hint = (bases.wrapping_mul(2) / i64::from(np)) as i32;
        use crate::hopscotch_collection::{bucketForHash, capacityForHint};
        let capacity = capacityForHint(hint);
        filtered.sort_by_key(|w| {
            (
                w.hashCode().rem_euclid(np),
                bucketForHash(w.hashCode(), capacity),
            )
        });
        if let Some(path) = self.args.get("kmer-intervals") {
            let mut w = BufWriter::new(createFile(path)?);
            for word in &filtered {
                writeln!(w, "{} {}", word.toString(p.k), word.getIntervalId()).map_err(user)?;
            }
            w.flush().map_err(user)?;
        }
        let mut map = HopscotchUniqueMultiMapSpark::fromCollection(filtered.into_iter())?;
        self.removeUbiquitousKmers(meta, p, &mut map)?;
        let finder = QNameIntervalFinder::new(p.k, &map);
        if map.size() > 0 {
            self.scan(|r| {
                if SVReadFilter::notJunk(&r) && SVReadFilter::isPrimaryLine(&r) {
                    for pair in finder.apply(&r)? {
                        names.add(pair)?;
                    }
                }
                Ok(())
            })?;
        }
        if let Some(path) = self.args.get("qname-intervals-for-assembly") {
            QNameAndInterval::writeQNames(
                &mut BufWriter::new(createFile(path)?),
                path,
                names.iterator(),
            )?;
        }
        Ok(())
    }
}

pub(crate) struct AssembledEvidenceResults {
    pub metadata: ReadMetadata,
    pub intervals: Vec<SVInterval>,
    pub assemblies: Vec<AlignedAssemblyOrExcuse>,
    pub links: Vec<EvidenceTargetLink>,
}
pub(crate) fn gatherEvidenceAndWriteContigSamFile(
    context: &LocalSparkContext,
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    params: FindBreakpointEvidenceSparkArgumentCollection,
    output: Option<&str>,
) -> HtsResult<AssembledEvidenceResults> {
    use crate::sv_read_classifier::ReadClassifier;
    for opt in [
        "breakpoint-evidence-dir",
        "unfiltered-breakpoint-evidence-dir",
    ] {
        if args.get(opt).is_some() {
            return Err(Failure(
                69,
                format!("Diagnostic output --{opt} is not yet available."),
            ));
        }
    }
    let p = Settings::parse(args, &params)?;
    let filter = SVReadFilter(params);
    let (layout, _) = crate::calc_metadata_spark::partitionLayout(&ctx, args)?;
    let EvidenceInput {
        metadata,
        coverage,
        partition_sizes,
        reads,
        ..
    } = buildMetadata(ctx, args, &filter, layout, None)?;
    let bounds = metadata.getAllPartitionBounds();
    let dict = metadata.header.getSequenceDictionary();
    let external = readExternalEvidence(
        args.get("external-evidence")
            .or_else(|| args.get("cnv-calls")),
        dict,
        &bounds,
        p.weight,
        p.uncertainty,
    )?;
    let high = findGenomewideHighCoverageIntervalsToIgnore(&metadata, coverage, &filter, args)?;
    let mut parts = Vec::with_capacity(reads.len());
    for (batch, extra) in reads.iter().zip(external) {
        let mut classifier = ReadClassifier::new(&metadata, &filter, &high);
        let mut part = Vec::new();
        for r in batch.iter().map(Some).chain(std::iter::once(None)) {
            for observation in classifier.apply(r)? {
                part.push(ClassifiedEvidence::from(observation));
            }
        }
        part.extend(extra.into_iter().map(|evidence| ClassifiedEvidence {
            evidence,
            template: None,
            splitRead: false,
        }));
        parts.push(part);
    }
    let (mut intervals, links) = getIntervalsAndEvidenceTargetLinks(
        parts,
        &bounds,
        dict.size(),
        metadata.getMaxMedianFragmentSize(),
        metadata.coverage,
        p.threshold,
        p.coherence,
    )?;
    drop(reads);
    if let Some(path) = args.get("target-link-file") {
        writeTargetLinks(&mut BufWriter::new(createFile(path)?), path, dict, &links)?;
    }
    let mut assemblies = Vec::new();
    if !intervals.is_empty() {
        intervals =
            removeIntervalsNearGaps(intervals, p.padding, dict, args.get("exclusion-intervals"))?;
        intervals.retain(|&iv| !SVReadFilter::containedInRegionToIgnore(iv, &high));
        let source = Source {
            context,
            args,
            partition_sizes: &partition_sizes,
        };
        let mut names = source.getQNames(&metadata, &intervals, &high, p.ratio)?;
        if !intervals.is_empty() {
            if !p.interval_only {
                source.addAssemblyQNames(
                    &mut names,
                    intervals.len(),
                    &metadata,
                    &p,
                    &mut assemblies,
                )?;
            }
            source.handleAssemblies(&names, intervals.len(), &p, &mut assemblies)?;
            assemblies.sort_by_key(|r| r.getAssemblyId());
            if let Some(path) = args.get("breakpoint-intervals") {
                writeIntervalFile(path, &metadata.header, &intervals, &assemblies)?;
            }
            if let Some(path) = output {
                writeAssemblySAMFile(path, &assemblies, &metadata.header, p.sort)?;
            }
        }
    }
    Ok(AssembledEvidenceResults {
        metadata,
        intervals,
        assemblies,
        links,
    })
}
pub(crate) fn runTool(
    context: &LocalSparkContext,
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    params: FindBreakpointEvidenceSparkArgumentCollection,
) -> HtsResult<()> {
    let output = args.get("output").ok_or("Missing output")?;
    if !output.ends_with(".bam") && !output.ends_with(".sam") {
        return Err(user(format!(
            r#"Output assembly alignments does not end with ".bam" or ".sam": {output}"#
        )));
    }
    gatherEvidenceAndWriteContigSamFile(context, ctx, args, params, Some(output)).map(|_| ())
}
