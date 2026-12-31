//! Local VCF annotations using an indexed GENCODE feature source.
use super::{
    engine, exception, field,
    gencode::{self, TranscriptFasta, Tx},
    options,
    selection::Selection,
    sources, user,
    vcf::variants::VcfOutputRenderer,
};
use crate::{
    failure::{Failure, HtsResult},
    filter_funcotations::funcotator_utils::variants::getNonOverlappingAltAlleleBaseString,
    reference_context_native::ReferenceContext,
    variant_walker_base_native::{enabled, internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    VariantContext as VC, VariantContextBuilder as Builder,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::lang::double;
use std::{cmp::Reverse, ffi::OsStr, process::ExitCode};

#[path = "AminoAcid.rs"]
mod amino_acid;
#[path = "dataSources/gencode/GencodeFuncotation.rs"]
pub(super) mod annotation;
#[path = "FuncotatorVariantArgumentCollection.rs"]
pub(in crate::funcotate_segments) mod args;
#[path = "dataSources/gencode/GencodeFuncotationBuilder.rs"]
mod builder;
#[path = "dataSources/cosmic/CosmicFuncotationFactory.rs"]
pub(super) mod cosmic;
#[path = "DataSourceFuncotationFactory.rs"]
pub(in crate::funcotate_segments) mod factory;
#[path = "FlankSettings.rs"]
mod flank;
#[path = "Funcotation.rs"]
pub(super) mod funcotation;
#[path = "metadata/FuncotationMetadata.rs"]
mod metadata;
#[path = "metadata/FuncotationMetadataUtils.rs"]
mod metadata_utils;
#[path = "ProteinChangeInfo.rs"]
mod protein;
#[path = "StrandCorrectedReferenceBases.rs"]
mod reference_bases;
#[path = "SequenceComparison.rs"]
mod sequence;
use reference_bases::StrandCorrectedReferenceBases;
#[path = "dataSources/xsv/LocatableXsvFuncotationFactory.rs"]
pub(super) mod locatable;
#[path = "StrandCorrectedAllele.rs"]
mod strand;
#[path = "dataSources/TableFuncotation.rs"]
pub(super) mod table;
#[path = "metadata/VcfFuncotationMetadata.rs"]
mod vcf_metadata;
#[path = "dataSources/vcf/VcfFuncotationFactory.rs"]
pub(super) mod vcf_source;
#[path = "dataSources/xsv/SimpleKeyXsvFuncotationFactory.rs"]
pub(super) mod xsv;

pub(in crate::funcotate_segments) use annotation::GencodeFuncotation;
use args::FuncotatorVariantArgumentCollection as Settings;
use flank::FlankSettings;
pub(in crate::funcotate_segments) fn unsupported(detail: &str) -> Failure {
    Failure(69, format!("Funcotator: {detail}"))
}

pub(in crate::funcotate_segments) struct Site<'a> {
    source: &'a VC,
    pub chromosome: &'a str,
    pub assembly: &'a str,
    pub start: i32,
    pub end: i32,
    pub reference: &'a str,
    pub alt: &'a str,
    pub kind: &'static str,
    pub gc: String,
    pub context: StrandCorrectedReferenceBases,
    pub change: String,
}
impl<'a> Site<'a> {
    fn new(
        input: &'a VC,
        alt: &'a [u8],
        assembly: &'a str,
        reference: &mut ReferenceContext,
    ) -> HtsResult<Self> {
        let chromosome = input.getContig();
        let start = input.getStart();
        let end = input.getEnd();
        let r = std::str::from_utf8(input.getReference().getBases()).map_err(internal)?;
        let a = std::str::from_utf8(alt).map_err(internal)?;
        if a.is_empty()
            || r.is_empty()
            || (a != "*"
                && !r
                    .bytes()
                    .chain(a.bytes())
                    .all(|c| matches!(c, b'A' | b'C' | b'G' | b'T' | b'N')))
        {
            return Err(unsupported("symbolic or non-IUPAC alternate allele"));
        }
        let kind = if a == "*" {
            "NA"
        } else if r.len() < a.len() {
            "INS"
        } else if r.len() > a.len() {
            "DEL"
        } else {
            match a.len() {
                1 => "SNP",
                2 => "DNP",
                3 => "TNP",
                _ => "ONP",
            }
        };
        let change = match kind {
            "NA" => String::new(),
            "INS" => format!(
                "g.{chromosome}:{start}_{}ins{}",
                start + 1,
                getNonOverlappingAltAlleleBaseString(r, a, false)
            ),
            "DEL" => {
                let last = start + r.len() as i32 - 1;
                let suffix = if last == start + 1 {
                    String::new()
                } else {
                    format!("_{last}")
                };
                format!(
                    "g.{chromosome}:{}{suffix}del{}",
                    start + 1,
                    getNonOverlappingAltAlleleBaseString(r, a, true)
                )
            }
            "SNP" => format!("g.{chromosome}:{start}{r}>{a}"),
            _ => format!(
                "g.{chromosome}:{start}_{}{r}>{a}",
                start + r.len() as i32 - 1
            ),
        };
        // GATK classifies unequal lengths as an indel for GC windows,
        // including a spanning deletion. The symbolic reference snippet
        // instead compares the reference to itself.
        let shift = i32::from(a.len() != r.len());
        let lo = (start - 200 + shift).max(1);
        let bases = reference.getBases(chromosome, lo, end.saturating_add(200))?;
        let count = bases.iter().filter(|&&b| matches!(b, b'G' | b'C')).count();
        let gc = double::toString(count as f64 / bases.len() as f64);
        let first = ((start - 10 + if kind == "NA" { 0 } else { shift }).max(1) - lo) as usize;
        let last = ((end.saturating_add(10) - lo + 1) as usize).min(bases.len());
        let context = StrandCorrectedReferenceBases::new(
            std::str::from_utf8(&bases[first..last]).map_err(internal)?,
            false,
        );
        Ok(Self {
            source: input,
            chromosome,
            assembly,
            start,
            end,
            reference: r,
            alt: a,
            kind,
            change,
            gc,
            context,
        })
    }
    fn transcriptError(&self, transcript: &str, message: &str) {
        eprintln!(
            "ERROR GencodeFuncotationFactory - Problem creating a GencodeFuncotation on transcript {transcript} for variant: {}:{}-{}({}* -> {}): {message}",
            self.chromosome, self.start, self.end, self.reference, self.alt
        );
    }
    fn changed(&self) -> (i32, i32) {
        if self.alt.len() == self.reference.len() {
            return (self.start, self.end);
        }
        let leading = if self.alt.len() > 1 && self.reference.len() > 1 {
            0
        } else {
            i32::from(self.alt.as_bytes()[0] == self.reference.as_bytes()[0])
        };
        let end = if self.kind == "INS" {
            self.end + self.alt.len() as i32 - leading
        } else {
            self.end
        };
        (self.start + leading, end)
    }
}

fn createGencodeFuncotationsByAllTranscripts<'a>(
    site: &Site<'_>,
    txs: &'a [Tx],
    settings: &Settings,
    fasta: &mut TranscriptFasta,
) -> HtsResult<Vec<GencodeFuncotation<'a>>> {
    let mut values = Vec::new();
    let selection = &settings.strategy;
    for tx in txs {
        // A cached window can span many sites. Non-basic MANE records must
        // contain the current site, not just intersect the look-ahead window.
        if selection.prefer_mane && !tx.basic && (site.start < tx.start || site.end > tx.end) {
            continue;
        }
        if let Some(v) = GencodeFuncotation::createGencodeFuncotationOnSingleTranscript(
            tx,
            site,
            fasta,
            settings.flanks,
            selection.splice_window,
        )? {
            values.push(v)
        }
    }
    if values.is_empty() {
        values.push(GencodeFuncotation {
            classification: "IGR",
            ..Default::default()
        });
    } else {
        values.sort_by_key(|v| {
            let t = v.tx.unwrap();
            let flank = v.is_flank() || site.kind == "NA";
            let user = !selection
                .user
                .contains(t.id.split('.').next().unwrap_or_default());
            let mane = selection.prefer_mane && !t.mane;
            let level = if flank { i32::MAX } else { t.level };
            let appris = if flank { usize::MAX } else { t.appris };
            let length = if flank { 0 } else { t.length };
            let severity = v.severity();
            (
                user,
                if selection.best_effect { severity } else { 0 },
                mane,
                // Symbolic calls (even flanks) do not set geneTranscriptType.
                !t.coding || site.kind == "NA",
                level,
                appris,
                severity,
                Reverse(length),
                v.id(),
            )
        });
    }
    Ok(values)
}

fn apply(
    v: VC,
    txs: &[Tx],
    assembly: &str,
    settings: &Settings,
    reference: &mut ReferenceContext,
    fasta: &mut TranscriptFasta,
    renderer: &mut VcfOutputRenderer,
    compatible: bool,
) -> HtsResult<VC> {
    let mut ids: Vec<(&str, &str)> = Vec::new();
    let mut annotations = Vec::new();
    for alt in v.getAlternateAlleles() {
        let site = Site::new(&v, alt.getBases(), assembly, reference)?;
        let rows = createGencodeFuncotationsByAllTranscripts(&site, txs, settings, fasta)?;
        let mut formatted = Vec::new();
        for tx in rows.iter().take(if settings.mode == "ALL" {
            rows.len()
        } else {
            1
        }) {
            let mut others = String::new();
            for row in &rows {
                if row.id() != tx.id() {
                    if !others.is_empty() {
                        others.push('/')
                    }
                    others.push_str(&row.condense());
                }
            }
            if !ids.iter().any(|(k, _)| *k == tx.id()) {
                ids.push((tx.id(), tx.gene()))
            }
            let mut value = String::new();
            renderer.write(&site, tx, &others, compatible, &mut value);
            renderer.addGencode(tx);
            formatted.push((tx.id(), value));
        }
        annotations.push(formatted)
    }
    renderer.finishGencode(&v)?;
    let mut attr = String::new();
    for (i, rows) in annotations.iter().enumerate() {
        if i != 0 {
            attr.push(',')
        }
        for (j, &(id, gene)) in ids.iter().enumerate() {
            if j != 0 {
                attr.push('#')
            }
            attr.push('[');
            let row = rows.iter().find(|(k, _)| *k == id);
            if let Some((_, s)) = row {
                attr.push_str(s);
            }
            renderer.appendTableAnnotations(&mut attr, id, gene, i, row.is_some());
            attr.push(']');
        }
    }
    let mut result = Builder::fromOwnedVariant(v);
    result.attribute("FUNCOTATION", attr);
    // VcfOutputRenderer.write sets the original genotypes again. Validation
    // decodes them before VCFEncoder decides whether to reuse the input text.
    result.validateInheritedGenotypes();
    result.makeOwned().map_err(internal)
}

/// The generic walker checks compatible intersections. Funcotator additionally
/// requires every contig in the driving header to exist in the reference.
fn checkReferenceDictionaryIsSupersetOfVariantDictionary(
    reference: &ReferenceContext,
    header: &ruhtsjdk::htsjdk::variant::vcf::VCFHeader,
) -> HtsResult<()> {
    use crate::{gatk_tool_native::sequences, sequence_dictionary_utils::validateDictionaries};
    let driving=header.getSequenceDictionary().map_err(internal)?.ok_or_else(||user("Bad input: Funcotator by default requires that the variant input have a sequence dictionary in its header. To disable this safety check, use argument --disable-sequence-dictionary-validation"))?;
    validateDictionaries(
        "Reference",
        &sequences(reference.getSequenceDictionary()?)?,
        "Driving Variants",
        &sequences(&driving)?,
        true,
    )
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let config = Settings::parse(args)?;
    let raw = |k: &str| args.get(k).unwrap_or_default();
    let (mut input, reference) = VariantWalkerBase::newWithReference(args, &mut Vec::new())?;
    let mut reference =
        reference.ok_or_else(|| user("Bad input: Reference fasta sequence dictionary is null!"))?;
    let header = input.getHeaderForVariants();
    if !enabled(args, "disable-sequence-dictionary-validation", false) {
        checkReferenceDictionaryIsSupersetOfVariantDictionary(&reference, header)?;
    }
    if config.output_format == "SEG" {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "This tool does not support segment output.  Please see FuncotateSegments.",
        ));
    }
    let defaults =
        engine::splitAnnotationArgsIntoMap(&field(args, options::ANNOTATION_DEFAULTS_LONG_NAME))?;
    let overrides =
        engine::splitAnnotationArgsIntoMap(&field(args, options::ANNOTATION_OVERRIDES_LONG_NAME))?;
    if header
        .getOtherHeaderLine(
            crate::funcotate_segments::shared::FUNCOTATOR_VERSION_VCF_HEADERLINE_KEY,
        )
        .is_some()
    {
        if !config.reannotate {
            return Err(user(format!(
                "Bad input: Given VCF {} has already been annotated!",
                raw("variant")
            )));
        }
        return Err(unsupported("reannotating an existing FUNCOTATION field"));
    }
    if enabled(args, "force-b37-to-hg19-reference-contig-conversion", false) {
        return Err(unsupported("contig conversion is unavailable"));
    }
    let mut roots = field(args, options::DATA_SOURCES_PATH_LONG_NAME);
    roots.sort();
    let source = sources::getGencodeSource(raw("ref-version"), &roots, true)?;
    let mut db = gencode::open(&source.gtf, config.strategy.prefer_mane)?;
    let mut fasta = TranscriptFasta::open(&source.fasta)?;
    if config.output_format == "MAF" {
        let mut renderer = super::maf::variants::Renderer::new(
            args,
            header,
            &source.version,
            config.mode,
            source.tables,
            defaults,
            overrides,
        )?;
        let outcome = input.traverse(|v| {
            if config.remove_filtered && v.isFiltered() {
                return Ok(());
            }
            let flank = config.flanks.max();
            let window = (
                (v.getStart() - flank).max(1),
                v.getEnd().saturating_add(flank),
            );
            let retain = renderer.factory.has_overrides();
            let (txs, genes) =
                db.query(v.getContig(), window.0, window.1, config.lookahead, retain)?;
            let compatible = retain && renderer.factory.isFeatureListCompatible(genes, window);
            // FuncotationMap uses the ordered union of transcript keys over
            // all ALT alleles, not the independent sort order for each ALT.
            let mut alleles = Vec::with_capacity(v.getAlternateAlleles().len());
            let mut ids = Vec::new();
            for alt in v.getAlternateAlleles() {
                let site = Site::new(&v, alt.getBases(), &source.assembly, &mut reference)?;
                let rows =
                    createGencodeFuncotationsByAllTranscripts(&site, txs, &config, &mut fasta)?;
                for row in rows
                    .iter()
                    .take(if config.mode == "ALL" { rows.len() } else { 1 })
                {
                    if !ids.iter().any(|(id, _)| *id == row.id()) {
                        ids.push((row.id(), row.gene()))
                    }
                }
                alleles.push((site, rows));
            }
            renderer.prepare(&v, config.lookahead, alleles.iter().flat_map(|(_, rows)| {
                rows.iter().take(if config.mode == "ALL" { rows.len() } else { 1 })
            }))?;
            let info = renderer.createFuncotationsFromMetadata(&v)?;
            for (i, (site, rows)) in alleles.iter().enumerate() {
                renderer.write(&v, site, rows, i, config.mode, compatible, &ids, &info)?;
            }
            Ok(())
        });
        let closed = renderer.close();
        outcome?;
        closed?;
        reference.close()?;
        input.close()?;
        println!("Tool returned:\ntrue");
        return Ok(());
    }
    let mut renderer = VcfOutputRenderer::new(
        args,
        &format!("Gencode_{}_", source.version),
        defaults,
        overrides,
        source.tables,
    )?;
    let header = renderer.createVCFHeader(args, header, &source.version, config.mode)?;
    let mut writer = input.createVCFWriter(args)?;
    let outcome = (|| {
        writer.writeHeader(&header).map_err(internal)?;
        input.traverse(|v| {
            if config.remove_filtered && v.isFiltered() {
                return Ok(());
            }
            let flank = config.flanks.max();
            let window = (
                (v.getStart() - flank).max(1),
                v.getEnd().saturating_add(flank),
            );
            let retain_genes = renderer.factory.has_overrides();
            let (txs, genes) = db.query(
                v.getContig(),
                window.0,
                window.1,
                config.lookahead,
                retain_genes,
            )?;
            let compatible =
                retain_genes && renderer.factory.isFeatureListCompatible(genes, window);
            renderer.prepare(&v, config.lookahead)?;
            let result = apply(
                v,
                txs,
                &source.assembly,
                &config,
                &mut reference,
                &mut fasta,
                &mut renderer,
                compatible,
            )?;
            writer.add(result).map_err(writerError)
        })
    })();
    let closed = writer.close().map_err(internal);
    let source_closed = renderer.close();
    outcome?;
    closed?;
    source_closed?;
    reference.close()?;
    input.close()?;
    println!("Tool returned:\ntrue");
    Ok(())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, args::ARGUMENTS, execute)
}
