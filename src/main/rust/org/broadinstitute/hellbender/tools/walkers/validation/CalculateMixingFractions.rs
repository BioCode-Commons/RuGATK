//! GATK 4.7.0.0 CalculateMixingFractions for a local VCF/BCF and indexed BAM.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_interval_iterator_native::traverseVariants,
    gatk_tool_native::sequences,
    mixing_fraction_native::MixingFraction,
    read_walker_native::wellformedReadFilter,
    reads_context::{ReadsContext, ReadsDataSource},
    reference_context_native::ReferenceContext,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_context_getters_native::attributeToList,
    variant_walker::native::{arguments, intervals, report, set_once, user},
};
use ruhtsjdk::htsjdk::{
    samtools::{CigarOperator, SAMRecord},
    variant::{
        variantcontext::{VariantAttribute as Value, VariantContext},
        vcf::{VCFFileReader, VCFHeader, VCFReader},
    },
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr},
    util::hash_map::HashMap,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

#[derive(Default)]
struct AltAndTotalReadCounts {
    altCount: i64,
    totalCount: i64,
}

impl AltAndTotalReadCounts {
    fn addCounts(&mut self, numAlts: i64, numTotal: i64) {
        self.altCount = self.altCount.wrapping_add(numAlts);
        self.totalCount = self.totalCount.wrapping_add(numTotal);
    }

    fn getAltFraction(&self) -> f64 {
        self.altCount as f64 / self.totalCount as f64
    }
}

struct Singleton {
    sample: String,
    altBase: u8,
    locus: SimpleInterval,
    counts: AltAndTotalReadCounts,
}

#[derive(Default)]
struct CalculateMixingFractions {
    sampleCounts: HashMap<String, AltAndTotalReadCounts>,
}

#[track_caller]
fn internal(error: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("{error}\nRust source: {}", std::panic::Location::caller()),
    )
}

impl CalculateMixingFractions {
    fn onTraversalStart(&mut self, header: &VCFHeader) -> HtsResult<()> {
        for sample in header.getGenotypeSamples() {
            self.sampleCounts
                .put(sample.clone(), AltAndTotalReadCounts::default())
                .map_err(user)?;
        }
        Ok(())
    }

    fn getArrayAttribute(vc: &VariantContext, key: &str) -> HtsResult<Vec<f64>> {
        let Some(value) = vc.getAttribute(key) else {
            return Ok(Vec::new());
        };
        attributeToList(value.clone())
            .into_iter()
            .map(|v| match v {
                Value::Integer(x) => Ok(f64::from(x)),
                Value::Long(x) => Ok(x as f64),
                Value::Double(x) => Ok(x),
                Value::Float(x) => Ok(f64::from(x)),
                Value::Missing | Value::Null => Ok(-1.0),
                Value::String(x) if x == "." => Ok(-1.0),
                other => double::parseDouble(&JStr::from(other.to_string().as_str()))
                    .map_err(|e| internal(e)),
            })
            .collect()
    }

    fn isBiallelicSingletonHetSnp(vc: &VariantContext) -> HtsResult<bool> {
        if !vc.isBiallelic() || !vc.isSNP() {
            return Ok(false);
        }
        if vc.hasAttribute("AC") {
            let ac = Self::getArrayAttribute(vc, "AC")?;
            let first = ac.first().ok_or_else(|| {
                internal(
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
                )
            })?;
            if *first == 1.0 {
                return Ok(true);
            }
        }
        let genotypes = vc.getGenotypes().getGenotypes().map_err(internal)?;
        Ok(genotypes.iter().filter(|g| g.isHet()).count() == 1)
    }

    fn apply(vc: &VariantContext) -> HtsResult<Option<Singleton>> {
        if !Self::isBiallelicSingletonHetSnp(vc)? {
            return Ok(None);
        }
        let genotypes = vc.getGenotypes().getGenotypes().map_err(internal)?;
        let Some(sample) = genotypes
            .iter()
            .find(|g| g.isHet())
            .and_then(|g| g.getSampleName())
        else {
            return Ok(None);
        };
        let altBase = vc.getAlternateAlleles()[0].getBases()[0];
        Ok(Some(Singleton {
            sample: sample.into(),
            altBase,
            locus: SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                .map_err(user)?,
            counts: AltAndTotalReadCounts::default(),
        }))
    }

    fn countReads(
        sites: &mut [Singleton],
        context: &mut ReadsContext<'_>,
    ) -> HtsResult<()> {
        let reads = if let [site] = &*sites {
            context.iteratorForInterval(Some(&site.locus))?
        } else {
            let intervals: Vec<_> = sites.iter().map(|s| &s.locus).collect();
            context.iteratorForIntervals(&intervals)?
        };
        for read in reads {
            let read = read?;
            if read.getReadFailsVendorQualityCheckFlag() {
                continue;
            }
            let start = read.getAlignmentStart();
            let end = read.getAlignmentEnd().map_err(internal)?;
            let first = sites.partition_point(|s| s.locus.getStart() < start);
            for site in &mut sites[first..] {
                let position = site.locus.getStart();
                if position > end {
                    break;
                }
                if let Some(base) = pileupBase(&read, position)? {
                    site.counts.addCounts(i64::from(base == site.altBase), 1);
                }
            }
        }
        Ok(())
    }

    fn addSite(&mut self, site: Singleton) -> HtsResult<()> {
        let counts = self
            .sampleCounts
            .getMut(&site.sample)
            .map_err(user)?
            .ok_or_else(|| internal(format!("Unknown genotype sample {}", site.sample)))?;
        counts.addCounts(site.counts.altCount, site.counts.totalCount);
        Ok(())
    }

    #[cold]
    fn replaySites(
        &mut self,
        sites: &mut Vec<Singleton>,
        context: &mut ReadsContext<'_>,
    ) -> HtsResult<()> {
        // A later locus in a merged query can fail before the first locus
        // has finished. No counts were committed, so discard the partial
        // values and repeat the original one-context-per-variant traversal.
        for mut site in sites.drain(..) {
            site.counts = AltAndTotalReadCounts::default();
            Self::countReads(std::slice::from_mut(&mut site), context)?;
            self.addSite(site)?;
        }
        Ok(())
    }

    fn accumulate(
        &mut self,
        sites: &mut Vec<Singleton>,
        context: &mut ReadsContext<'_>,
    ) -> HtsResult<()> {
        if sites.is_empty() {
            return Ok(());
        }
        if context.hasBackingDataSource() {
            if let Err(error) = Self::countReads(sites, context) {
                if sites.len() == 1 {
                    sites.clear();
                    return Err(error);
                }
                return self.replaySites(sites, context);
            }
        }
        for site in sites.drain(..) {
            self.addSite(site)?;
        }
        Ok(())
    }

    fn onTraversalSuccess(&self, output: &str) -> HtsResult<&'static str> {
        // Sequential DoubleStream.sum uses compensated summation in HashMap
        // iteration order. In particular a zero denominator propagates NaN.
        let (mut sum, mut correction, mut simple) = (0.0, 0.0, 0.0);
        for counts in self.sampleCounts.values().map_err(user)? {
            let value = counts.getAltFraction();
            let adjusted = value - correction;
            let next = sum + adjusted;
            correction = (next - sum) - adjusted;
            sum = next;
            simple += value;
        }
        let mut normalizer = sum - correction;
        if normalizer.is_nan() && simple.is_infinite() {
            normalizer = simple;
        }
        let rows = self
            .sampleCounts
            .entrySet()
            .map_err(user)?
            .map(|(sample, counts)| {
                MixingFraction::new(sample, counts.getAltFraction() / normalizer)
            })
            .collect::<Vec<_>>();
        MixingFraction::writeMixingFractions(&rows, output)?;
        Ok("SUCCESS")
    }
}

// Project AlignmentStateMachine.stepForwardOnGenome one CIGAR run at a time.
// ReadPileup(reads, offsets) reconstructs the *first* element at each offset.
// A deletion after a match therefore observes the preceding aligned base;
// an offset reached only through an insertion has no such earlier match.
fn pileupBase(read: &SAMRecord, target: i32) -> HtsResult<Option<u8>> {
    let mut ref_pos = read.getAlignmentStart();
    let mut offset = 0i32;
    let mut aligned_before = false;
    let cigar = read.getCigar().map_err(internal)?;
    for el in cigar.getCigarElements() {
        let op = el.getOperator();
        let length = el.getLength();
        if op == CigarOperator::D && offset == 0 {
            return Err(user(format!(
                "Read {} {}:{}-{} is malformed: read starts with deletion. Cigar: {}. Although the SAM spec technically permits such reads, this is often indicative of malformed files.",
                read.getReadName().unwrap_or("null"), read.getReferenceName(), read.getAlignmentStart(),
                read.getAlignmentEnd().map_err(internal)?, read.getCigarString().unwrap_or("*")
            )));
        }
        if op.consumesReferenceBases() {
            let after = ref_pos.wrapping_add(length);
            if target < after {
                let index = if op.consumesReadBases() {
                    offset.wrapping_add(target - ref_pos)
                } else if !aligned_before && op == CigarOperator::D {
                    return Ok(Some(b'D'));
                } else {
                    offset.wrapping_sub(1)
                };
                let bases = read.getReadBases().unwrap_or_default();
                let base = bases.get(index as usize).ok_or_else(|| internal(format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}", bases.len()
                )))?;
                return Ok(Some(*base));
            }
            ref_pos = after;
        }
        if op.consumesReadBases() {
            offset = offset.wrapping_add(length);
            aligned_before = op.consumesReferenceBases();
        }
    }
    Ok(None)
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut input, mut reference, mut index, mut variant, mut output) =
        (None, None, None, None, None);
    let specs = arguments(args, |name, value| match name {
        "V" | "variant" => set_once(&mut variant, name, value),
        "O" | "output" => set_once(&mut output, name, value),
        "I" | "input" => set_once(&mut input, name, value),
        "R" | "reference" => set_once(&mut reference, name, value),
        "read-index" => set_once(&mut index, name, value),
        _ => Err(Failure(1, format!("{name} is not a recognized option"))),
    })?;
    let required = |name: &str| {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    };
    let output = output.ok_or_else(|| required("output"))?;
    let variant = variant.ok_or_else(|| required("variant"))?;
    let reference = reference.map(ReferenceContext::new).transpose()?;
    let mut reads = input
        .map(|bam| ReadsDataSource::open(bam, index))
        .transpose()?;
    if !Path::new(variant).exists() {
        let absolute = std::path::absolute(variant).map_err(user)?;
        return Err(user(format!(
            "Couldn't read file file://{}. Error was: It doesn't exist.",
            absolute.display()
        )));
    }
    let mut reader = VCFFileReader::withRequirement(variant, !specs.is_empty()).map_err(user)?;
    let header = reader.getHeader();
    let ranges = intervals(header, &specs)?;
    let readDictionary = reads
        .as_ref()
        .map(ReadsDataSource::getSequenceDictionary)
        .transpose()?;
    let refDictionary = reference
        .as_ref()
        .map(ReferenceContext::getSequenceDictionary)
        .transpose()?;
    if let (Some(r), Some(b)) = (refDictionary, readDictionary) {
        validateDictionaries("reference", &sequences(r)?, "reads", &sequences(b)?, false)?;
    }
    if let (Some(d), Some(v)) = (
        refDictionary.or(readDictionary),
        header.getSequenceDictionary().map_err(user)?,
    ) {
        validateDictionaries(
            if refDictionary.is_some() {
                "reference"
            } else {
                "reads"
            },
            &sequences(d)?,
            "features",
            &sequences(&v)?,
            false,
        )?;
    }
    let mut tool = CalculateMixingFractions::default();
    tool.onTraversalStart(header)?;
    let mut context = ReadsContext::new(reads.as_mut(), None, Some(wellformedReadFilter));
    let mut batch: Vec<Singleton> = Vec::with_capacity(256);
    let traversal = traverseVariants(&mut reader, &ranges, |vc| {
        let Some(site) = CalculateMixingFractions::apply(&vc)? else {
            return Ok(());
        };
        if batch.last().is_some_and(|s| {
            site.locus.getContig() != s.locus.getContig()
                || site.locus.getStart() < s.locus.getStart()
        }) {
            tool.accumulate(&mut batch, &mut context)?;
        }
        batch.push(site);
        if batch.len() == 256 {
            tool.accumulate(&mut batch, &mut context)?;
        }
        Ok(())
    });
    // VariantWalker queried these earlier singletons before any later
    // VCF iterator or genotype error. A failed BAM batch drains itself.
    tool.accumulate(&mut batch, &mut context)?;
    traversal?;
    let result = tool.onTraversalSuccess(output)?;
    reader.close().map_err(user)?;
    if let Some(reads) = reads {
        reads.close()?;
    }
    if let Some(reference) = reference {
        reference.close()?;
    }
    println!("Tool returned:\n{result}");
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
