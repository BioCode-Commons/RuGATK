use super::{engine, field, options::*, unsupported, Failure, FlankSettings, HtsResult, Selection};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(super) const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new(REFERENCE_VERSION_LONG_NAME, "", false, false).required(),
    Spec::new(DATA_SOURCES_PATH_LONG_NAME, "", false, true)
        .required()
        .suppress_file_expansion(),
    Spec::new(OUTPUT_FORMAT_LONG_NAME, "", false, false).required(),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("remove-filtered-variants", "", true, false),
    Spec::new("five-prime-flank-size", "", false, false),
    Spec::new("three-prime-flank-size", "", false, false),
    Spec::new("reannotate-vcf", "", true, false),
    Spec::new(EXCLUSION_FIELDS_LONG_NAME, "", false, true),
    Spec::new(
        "force-b37-to-hg19-reference-contig-conversion",
        "",
        true,
        false,
    ),
    Spec::new(TRANSCRIPT_SELECTION_MODE_LONG_NAME, "", false, false),
    Spec::new(PREFER_MANE_TRANSCRIPT_MODE, "", true, false),
    Spec::new(TRANSCRIPT_LIST_LONG_NAME, "", false, true),
    Spec::new("annotation-default", "", false, true),
    Spec::new("annotation-override", "", false, true),
    Spec::new(LOOKAHEAD_CACHE_IN_BP_NAME, "", false, false),
    Spec::new(MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, "", false, false),
    Spec::new(SPLICE_SITE_WINDOW_SIZE, "", false, false),
];

pub(in crate::funcotate_segments) const OPTIONS: &[(&str, Option<&str>)] = &[
    ("remove-filtered-variants", Some("false")),
    ("five-prime-flank-size", Some("5000")),
    ("three-prime-flank-size", Some("0")),
    ("reannotate-vcf", Some("false")),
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
    ("annotation-default", None),
    ("annotation-override", None),
    (LOOKAHEAD_CACHE_IN_BP_NAME, Some("100000")),
    (MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, Some("150")),
    (SPLICE_SITE_WINDOW_SIZE, Some("2")),
];

pub(super) struct FuncotatorVariantArgumentCollection {
    pub mode: &'static str,
    pub strategy: Selection,
    pub output_format: &'static str,
    pub flanks: FlankSettings,
    pub lookahead: i32,
    pub remove_filtered: bool,
    pub reannotate: bool,
}

impl FuncotatorVariantArgumentCollection {
    pub fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let arg = |name: &str| args.get(name).unwrap_or_default();
        let choose = |name: &str,
                      ty: &str,
                      values: &'static [&'static str],
                      default: &'static str|
         -> HtsResult<&'static str> {
            let raw = args.get(name).unwrap_or(default);
            values.iter().copied().find(|&x|x==raw).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {ty}. Allowed values are Possible values: {{{}}} ",values.join(", "))))
        };
        let number = |name: &str, default: i32| -> HtsResult<i32> {
            let Some(raw) = args.get(name) else {
                return Ok(default);
            };
            let n=parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?;
            if n < 0 {
                return Err(unsupported("negative lookahead, flank or splice window"));
            }
            Ok(n)
        };
        let output_format = choose(
            OUTPUT_FORMAT_LONG_NAME,
            "OutputFormatType",
            &["VCF", "MAF", "SEG"],
            "VCF",
        )?;
        let mode = choose(
            TRANSCRIPT_SELECTION_MODE_LONG_NAME,
            "TranscriptSelectionMode",
            &["BEST_EFFECT", "CANONICAL", "ALL"],
            "CANONICAL",
        )?;
        number(MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, 150)?;
        let strategy = Selection {
            user: engine::processTranscriptList(&field(args, TRANSCRIPT_LIST_LONG_NAME)),
            prefer_mane: arg(PREFER_MANE_TRANSCRIPT_MODE) == "true",
            best_effect: mode == "BEST_EFFECT",
            splice_window: number(SPLICE_SITE_WINDOW_SIZE, 2)?,
        };
        Ok(Self {
            mode,
            strategy,
            output_format,
            flanks: FlankSettings {
                five_prime: number("five-prime-flank-size", 5000)?,
                three_prime: number("three-prime-flank-size", 0)?,
            },
            lookahead: number(LOOKAHEAD_CACHE_IN_BP_NAME, 100000)?,
            remove_filtered: arg("remove-filtered-variants") == "true",
            reannotate: arg("reannotate-vcf") == "true",
        })
    }
}
