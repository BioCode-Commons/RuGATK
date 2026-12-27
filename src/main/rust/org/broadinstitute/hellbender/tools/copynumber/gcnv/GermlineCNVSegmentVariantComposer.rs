#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::{ORIGINAL_AC_KEY, ORIGINAL_AF_KEY, ORIGINAL_AN_KEY},
    gatksv_variant_context_utils::makeGenotypeAllelesFromCopyNumber,
    gatksv_vcf_constants as C, gatksv_vcf_header_lines as Lines,
    germline_cnv_variant_composer::{GermlineCNVVariantComposer, ALL_ALLELES, VARIANT_PREFIX},
    integer_copy_number_segment::IntegerCopyNumberSegment as Segment,
    integer_copy_number_state::IntegerCopyNumberState as State,
    reference_context_native::ReferenceContext,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::{reference::ReferenceSequenceFile, SAMSequenceDictionary},
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Allele, GenotypeBuilder, GenotypesContext,
            VariantAttribute, VariantContext, VariantContextBuilder,
        },
        vcf::{
            VCFConstants, VCFFileReader, VCFFormatHeaderLine, VCFHeader, VCFHeaderLine,
            VCFHeaderLineCount as Count, VCFHeaderLineType as Kind, VCFInfoHeaderLine,
            VCFMetadataLine, VCFReader,
        },
    },
};
use std::{cell::RefCell, collections::HashSet, path::Path, sync::Arc};

pub const NP: &str = "NP";
pub const QS: &str = "QS";
pub const QA: &str = "QA";
pub const QSS: &str = "QSS";
pub const QSE: &str = "QSE";
pub const SCHEMA_HEADER_KEY: &str = "gcnvVcfSchemaVersion";
pub const CURRENT_SCHEMA_VERSION: &str = "2.0";

enum SegmentReference<'a> {
    Reader(Box<dyn ReferenceSequenceFile>),
    Cached(&'a mut ReferenceContext),
}

pub struct GermlineCNVSegmentVariantComposer<'a> {
    outputWriter: &'a mut dyn VariantContextWriter,
    sampleName: String,
    refAutosomalCopyNumberState: State,
    allosomalContigSet: HashSet<String>,
    reference: Option<RefCell<SegmentReference<'a>>>,
    dupeQSThreshold: i32,
    hetDelQSThreshold: i32,
    homDelQSThreshold: i32,
    siteFreqThreshold: f64,
    clusteredVCFReader: Option<RefCell<VCFFileReader>>,
}
impl<'a> GermlineCNVSegmentVariantComposer<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        outputWriter: &'a mut dyn VariantContextWriter,
        sampleName: String,
        refAutosomalCopyNumberState: State,
        allosomalContigSet: HashSet<String>,
        reference: Option<Box<dyn ReferenceSequenceFile>>,
        dupeQSThreshold: i32,
        hetDelQSThreshold: i32,
        homDelQSThreshold: i32,
        siteFreqThreshold: f64,
        clusteredCohortVcf: Option<&Path>,
    ) -> HtsResult<Self> {
        let clusteredVCFReader = clusteredCohortVcf
            .map(VCFFileReader::new)
            .transpose()
            .map_err(internal)?
            .map(RefCell::new);
        Ok(Self {
            outputWriter,
            sampleName,
            refAutosomalCopyNumberState,
            allosomalContigSet,
            reference: reference.map(|reader| RefCell::new(SegmentReference::Reader(reader))),
            dupeQSThreshold,
            hetDelQSThreshold,
            homDelQSThreshold,
            siteFreqThreshold,
            clusteredVCFReader,
        })
    }
    /// Borrow the GATK reference opened during startup for the full segment pass.
    pub(crate) fn withCachedReference(mut self, reference: Option<&'a mut ReferenceContext>) -> Self {
        if let Some(reader) = reference {
            self.reference = Some(RefCell::new(SegmentReference::Cached(reader)));
        }
        self
    }
    fn copyAnnotationIfPresent(
        vc: &VariantContext,
        b: &mut VariantContextBuilder,
        from: &str,
        to: &str,
    ) {
        if let Some(value) = vc.getCommonInfo().getAttribute(from) {
            if !matches!(value, VariantAttribute::Null) {
                b.attribute(to, value.clone());
            }
        }
    }
    fn getInfoFilters(&self, s: &Segment, af: &[f64]) -> Vec<&'static str> {
        let mut filters = Vec::new();
        let call = s.getCallIntegerCopyNumberState();
        let baseline = s.getBaselineIntegerCopyNumberState();
        let limit = if call.getCopyNumber() == 0 {
            self.homDelQSThreshold
        } else if call > baseline {
            self.dupeQSThreshold
        } else if call < baseline {
            self.hetDelQSThreshold
        } else {
            0
        };
        if s.getQualitySomeCalled() < f64::from(limit) {
            filters.push(C::LOW_QS_SCORE_FILTER_KEY);
        }
        // The Java allMatch predicate is true for an empty frequency list.
        if af.iter().all(|&x| x >= self.siteFreqThreshold) {
            filters.push(C::FREQUENCY_FILTER_KEY);
        }
        filters
    }
}

impl GermlineCNVVariantComposer<Segment> for GermlineCNVSegmentVariantComposer<'_> {
    fn outputWriter(&mut self) -> &mut dyn VariantContextWriter {
        self.outputWriter
    }
    fn composeVariantContextHeader(
        &mut self,
        dict: &SAMSequenceDictionary,
        mut lines: Vec<VCFMetadataLine>,
    ) -> HtsResult<()> {
        lines.push(
            VCFHeaderLine::new(SCHEMA_HEADER_KEY, CURRENT_SCHEMA_VERSION)
                .map_err(internal)?
                .into(),
        );
        for key in [C::SVTYPE, C::SVLEN] {
            lines.push(
                Lines::getInfoLine(key)
                    .expect("registered SV field")
                    .clone()
                    .into(),
            );
        }
        for line in [
            VCFInfoHeaderLine::new(ORIGINAL_AC_KEY, Count::A, Kind::Integer, "Original AC"),
            VCFInfoHeaderLine::new(ORIGINAL_AF_KEY, Count::A, Kind::Float, "Original AF"),
            VCFInfoHeaderLine::new(ORIGINAL_AN_KEY, 1, Kind::Integer, "Original AN"),
            VCFInfoHeaderLine::new(
                VCFConstants::END_KEY,
                1,
                Kind::Integer,
                "End coordinate of the variant",
            ),
        ] {
            lines.push(line.map_err(internal)?.into());
        }
        for (key,kind,description) in [
 (VCFConstants::GENOTYPE_KEY,Kind::String,"Segment genotype"),
 (C::COPY_NUMBER_FORMAT,Kind::Integer,"Segment most-likely copy-number call"),
 (NP,Kind::Integer,"Number of points (i.e. targets or bins) in the segment"),
 (QS,Kind::Integer,"Complementary Phred-scaled probability that at least one point (i.e. target or bin) in the segment agrees with the segment copy-number call"),
 (QA,Kind::Integer,"Complementary Phred-scaled probability that all points (i.e. targets or bins) in the segment agree with the segment copy-number call"),
 (QSS,Kind::Integer,"Complementary Phred-scaled probability that the segment start position is a genuine copy-number changepoint"),
 (QSE,Kind::Integer,"Complementary Phred-scaled probability that the segment end position is a genuine copy-number changepoint")
 ]{lines.push(VCFFormatHeaderLine::new(key,1,kind,description).map_err(internal)?.into());}
        for key in [C::LOW_QS_SCORE_FILTER_KEY, C::FREQUENCY_FILTER_KEY] {
            lines.push(
                Lines::getFilterLine(key)
                    .expect("registered SV filter")
                    .clone()
                    .into(),
            );
        }
        let mut header = VCFHeader::fromMetaDataAndSamples(lines, vec![self.sampleName.clone()])
            .map_err(internal)?;
        header.setSequenceDictionary(dict).map_err(internal)?;
        self.outputWriter.writeHeader(&header).map_err(internal)
    }
    fn composeVariantContext(&self, s: &Segment) -> HtsResult<VariantContext> {
        let (contig, start, end) = (s.getContig(), s.getStart(), s.getEnd());
        let call = s.getCallIntegerCopyNumberState().getCopyNumber();
        let reference = if let Some(reader) = &self.reference {
            match &mut *reader.borrow_mut() {
                SegmentReference::Cached(context) => {
                    let base = context.getWindowBases(contig, start, start)?;
                    Allele::create(base.as_ref(), true).map_err(internal)?
                }
                SegmentReference::Reader(reader) => {
                    let base = reader
                        .getSubsequenceAt(contig, start.into(), start.into())
                        .map_err(internal)?
                        .ok_or_else(|| internal(format!("No reference at {contig}:{start}")))?;
                    Allele::create(base.getBases(), true).map_err(internal)?
                }
            }
        } else {
            ALL_ALLELES[0].clone()
        };
        let ploidy = if self.allosomalContigSet.contains(contig) {
            s.getBaselineIntegerCopyNumberState()
        } else {
            self.refAutosomalCopyNumberState
        }
        .getCopyNumber();
        let mut b = VariantContextBuilder::new();
        let id = format!("{VARIANT_PREFIX}_{contig}_{start}_{end}");
        b.chr(contig)
            .start(start.into())
            .stop(end.into())
            .id(id.as_str())
            .attribute(VCFConstants::END_KEY, end);
        let mut gb = GenotypeBuilder::new();
        gb.name(self.sampleName.as_str())
            .alleles(makeGenotypeAllelesFromCopyNumber(call, ploidy, &reference)?);
        gb.attribute(C::COPY_NUMBER_FORMAT, call)
            .map_err(internal)?;
        gb.attribute(NP, s.getNumPoints()).map_err(internal)?;
        // Non-negative quality scores round toward +infinity on ties. QUAL uses the unrounded value.
        for (key, q) in [
            (QS, s.getQualitySomeCalled()),
            (QA, s.getQualityAllCalled()),
            (QSS, s.getQualityStart()),
            (QSE, s.getQualityEnd()),
        ] {
            gb.attribute(key, VariantAttribute::Long(q.round() as i64))
                .map_err(internal)?;
        }
        let mut alleles = vec![reference];
        if call > ploidy {
            alleles.push(ALL_ALLELES[2].clone());
        } else if call < ploidy {
            alleles.push(ALL_ALLELES[1].clone());
        }
        if let Some(reader) = &self.clusteredVCFReader {
            let mut reader = reader.borrow_mut();
            let mut cursor = reader.query(contig, start, end).map_err(internal)?;
            let mut af = Vec::new();
            let mut found = false;
            for row in cursor.by_ref() {
                let vc = row.map_err(internal)?;
                if found || vc.getStart() != start || vc.getEnd() != end {
                    continue;
                }
                found = true;
                for (src, dst) in [
                    ("AC", ORIGINAL_AC_KEY),
                    ("AF", ORIGINAL_AF_KEY),
                    ("AN", ORIGINAL_AN_KEY),
                    (C::SVTYPE, C::SVTYPE),
                    (C::SVLEN, C::SVLEN),
                ] {
                    Self::copyAnnotationIfPresent(&vc, &mut b, src, dst);
                }
                af = vc
                    .getCommonInfo()
                    .getAttributeAsDoubleList("AF", 0.0)
                    .map_err(internal)?
                    .into_iter()
                    .map(|v| v.unwrap_or_default())
                    .collect();
                if let Some(g) = vc.getGenotype(self.sampleName.as_str()).map_err(internal)? {
                    gb.alleles(g.getAlleles().to_vec());
                    if !alleles.contains(vc.getReference()) {
                        alleles.retain(|a| a != &ALL_ALLELES[0]);
                        alleles.push(vc.getReference().clone());
                    }
                    if !g.isNoCall() {
                        for a in g.getAlleles() {
                            if !alleles.contains(a) {
                                alleles.push(a.clone());
                            }
                        }
                    }
                    // Use the iteration order of the small Java HashSet used for cohort alleles.
                    alleles.sort_by_key(|a| {
                        let h = a.hashCode() as u32;
                        (h ^ (h >> 16)) & 15
                    });
                }
            }
            cursor.close();
            if !found {
                eprintln!("No matching cohort VC at {contig}:{start}");
            }
            b.filters(self.getInfoFilters(s, &af));
        }
        b.alleles(alleles)
            .genotypes(GenotypesContext::fromGenotypes(vec![Arc::new(gb.make())]))
            .log10PError(s.getQualitySomeCalled() / -10.0);
        b.makeOwned().map_err(internal)
    }
}
