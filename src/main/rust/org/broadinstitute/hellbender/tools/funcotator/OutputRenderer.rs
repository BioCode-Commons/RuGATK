//! FuncotateSegments renderer dispatch. Keep the unmodified segment and
//! source annotations available to each output format.
use super::{
    composite::CompositeOutputRenderer, converter::Segment, maf::MafOutputRenderer, options::*,
    simple::Annotations, vcf::VcfOutputRenderer, HtsResult, ParsedArguments, ReferenceContext,
    MAPPING_DEFAULT, MAPPING_FULL_NAME,
};
use crate::variant_walker_base_native::getDefaultToolVCFHeaderLines;
use ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine;
pub(super) enum OutputRenderer<'a> {
    Seg(CompositeOutputRenderer<'a>),
    Maf(MafOutputRenderer),
    Vcf(VcfOutputRenderer),
}
pub(super) const SOURCE_FIELDS: &[&str] = &[
    "genes",
    "start_gene",
    "end_gene",
    "start_exon",
    "end_exon",
    "alt_allele",
    "ref_allele",
];
pub(super) const META_FIELDS: &[&str] = &[
    "Segment_Mean",
    "Num_Probes",
    "Segment_Call",
    "Sample",
    "build",
];
pub(super) fn segment_values<'a>(
    seg: &'a Segment<'_>,
    annotation: &'a [String; 5],
    symbolic: bool,
) -> [&'a str; 12] {
    let val = |name: &str| seg.field(name);
    let empty = if symbolic { "" } else { "__UNKNOWN__" };
    [
        &annotation[0],
        &annotation[1],
        &annotation[2],
        &annotation[3],
        &annotation[4],
        empty,
        empty,
        val(META_FIELDS[0]),
        val(META_FIELDS[1]),
        val(META_FIELDS[2]),
        val(META_FIELDS[3]),
        val(META_FIELDS[4]),
    ]
}
pub(super) fn ordered_keys<'a>(
    args: &'a ParsedArguments<'_>,
    name: &str,
) -> impl Iterator<Item = &'a str> {
    args.values(name)
        .iter()
        .filter_map(|s| s.split_once(':').map(|(k, _)| k))
}
impl<'a> OutputRenderer<'a> {
    pub fn createOutputRenderer(
        fmt: usize,
        args: &ParsedArguments<'_>,
        exclude: &'a [&'a str],
        annotations: Annotations,
        reference: &ReferenceContext,
    ) -> HtsResult<Self> {
        let path = args.get("output").unwrap();
        if fmt == 2 {
            return CompositeOutputRenderer::new(path, exclude, annotations).map(Self::Seg);
        }
        let mut lines = Vec::<VCFMetadataLine>::new();
        let mut declarations = vec![
            ("segments", None),
            ("output", None),
            (REFERENCE_VERSION_LONG_NAME, None),
            (DATA_SOURCES_PATH_LONG_NAME, None),
            (OUTPUT_FORMAT_LONG_NAME, None),
            (EXCLUSION_FIELDS_LONG_NAME, None),
            (
                "force-b37-to-hg19-reference-contig-conversion",
                Some("false"),
            ),
            (TRANSCRIPT_SELECTION_MODE_LONG_NAME, Some("CANONICAL")),
            (PREFER_MANE_TRANSCRIPT_MODE, Some("false")),
            (TRANSCRIPT_LIST_LONG_NAME, None),
            (ANNOTATION_DEFAULTS_LONG_NAME, None),
            (ANNOTATION_OVERRIDES_LONG_NAME, None),
            (LOOKAHEAD_CACHE_IN_BP_NAME, Some("100000")),
            (MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, Some("150")),
            (SPLICE_SITE_WINDOW_SIZE, Some("2")),
        ];
        if args.has(MAPPING_FULL_NAME) {
            declarations.push((MAPPING_FULL_NAME, None));
        } else {
            declarations.extend(
                MAPPING_DEFAULT
                    .iter()
                    .map(|&v| (MAPPING_FULL_NAME, Some(v))),
            );
        }
        getDefaultToolVCFHeaderLines(&mut lines, args, "FuncotateSegments", &declarations)?;
        let source = format!(
            "{} {}",
            annotations.gencode.trim_end_matches('_').replace('_', " "),
            args.get(TRANSCRIPT_SELECTION_MODE_LONG_NAME)
                .unwrap_or("CANONICAL")
        );
        if fmt == 1 {
            MafOutputRenderer::new(args, path, lines, &source, exclude, annotations).map(Self::Maf)
        } else {
            VcfOutputRenderer::new(args, path, lines, &source, exclude, annotations, reference)
                .map(Self::Vcf)
        }
    }
    pub fn write(&mut self, seg: &Segment<'_>, annotation: Option<[String; 5]>) -> HtsResult<()> {
        if let Self::Seg(s) = self {
            return s.write(seg, annotation);
        }
        let symbolic = annotation.is_some();
        let values =
            annotation.unwrap_or_else(|| std::array::from_fn(|_| "__UNKNOWN__".to_owned()));
        let fields = segment_values(seg, &values, symbolic);
        match self {
            Self::Maf(m) => m.write(&fields),
            Self::Vcf(v) => v.write(seg, &fields),
            Self::Seg(_) => unreachable!(),
        }
    }
    pub fn close(self) -> HtsResult<()> {
        match self {
            Self::Seg(s) => s.close(),
            Self::Maf(m) => m.close(),
            Self::Vcf(v) => v.close(),
        }
    }
}
