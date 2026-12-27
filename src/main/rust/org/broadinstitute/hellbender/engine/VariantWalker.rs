//! Shared local VCF input and argument handling for native variant walkers.
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "VariantWalker/native.rs"]
pub(crate) mod native;
use crate::{htsjdk_io, simple_interval::SimpleInterval};
use std::collections::{BTreeMap, HashSet};
use std::ffi::OsStr;
use std::io::BufRead;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub(crate) const DRIVING_VARIANT_FILE: &str = "drivingVariantFile";
pub(crate) const SITE_COLUMNS: [&str; 8] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
];

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) trait VariantWalker {
    fn traverse<F>(&mut self, env: &mut jni::JNIEnv, mut variants: F) -> crate::reference_types::HtsResult<()>
    where Self: Sized, F: FnMut(&mut jni::JNIEnv, &mut Self, &crate::variant_walker_base::VariantWalkerBase) -> crate::reference_types::HtsResult<()> {
        let pipeline = crate::variant_walker_base::VariantWalkerBase::new(self);
        variants(env, self, &pipeline)
    }
    fn makeVariantFilter(&self) -> crate::counting_variant_filter::CountingVariantFilter {
        crate::variant_walker_base::makeVariantFilter()
    }
    fn makePreVariantFilterTransformer(&self) -> crate::variant_transformer::VariantTransformer {
        crate::variant_transformer::VariantTransformer::identity()
    }
    fn makePostVariantFilterTransformer(&self) -> crate::variant_transformer::VariantTransformer {
        crate::variant_transformer::VariantTransformer::identity()
    }

    fn genomicsDBOptions(&self) -> Option<crate::feature_data_source::GenomicsDBOptions<'_>> {
        None
    }
    fn readDictionary(&self) -> Option<(jni::objects::GlobalRef, bool)> {
        None
    }
    fn masterDictionary(&self) -> Option<jni::objects::GlobalRef> {
        None
    }
    fn secondaryDictionary(&self) -> Option<jni::objects::GlobalRef> {
        None
    }
    fn secondaryDictionaries(&self) -> Vec<jni::objects::GlobalRef> {
        self.secondaryDictionary().into_iter().collect()
    }
    fn bestAvailableDictionary(&mut self,_env:&mut jni::JNIEnv,_for_intervals:bool)->crate::reference_types::HtsResult<Option<jni::objects::GlobalRef>> { Ok(None) }
    fn needsTraversalDictionary(&self) -> bool {
        false
    }
    fn setTraversalDictionary(
        &mut self,
        _env: &mut jni::JNIEnv,
        _dictionary: &jni::objects::JObject,
    ) -> crate::reference_types::HtsResult<()> {
        Ok(())
    }
    fn onTraversalStart(
        &mut self,
        _env: &mut jni::JNIEnv,
        _header: &jni::objects::JObject,
    ) -> crate::reference_types::HtsResult<()> {
        Ok(())
    }
    fn apply(
        &mut self,
        env: &mut jni::JNIEnv,
        variant: &jni::objects::JObject,
        location: &SimpleInterval,
    ) -> crate::reference_types::HtsResult<()>;
}

// CLI traversal resolves contig names and open ends against the input dictionary.
pub(crate) fn parse_traversal_interval(
    spec: &str,
    lengths: &BTreeMap<String, i32>,
) -> Result<SimpleInterval, String> {
    if let Some(length) = lengths.get(spec) {
        if *length == 0 {
            return Err(format!("unknown length for interval {spec}"));
        }
        return Ok(SimpleInterval::new(Some(spec), 1, *length)?);
    }
    let (contig, bounds) = spec
        .rsplit_once(':')
        .ok_or_else(|| format!("unknown contig or unsupported interval file {spec}"))?;
    let length = lengths
        .get(contig)
        .ok_or_else(|| format!("unknown contig {contig}"))?;
    let coordinate = |v: &str| {
        v.replace(',', "")
            .parse::<i32>()
            .map_err(|_| format!("invalid interval {spec}"))
    };
    let (start, end) = if let Some((start, end)) = bounds.split_once('-') {
        (coordinate(start)?, coordinate(end)?)
    } else if let Some(start) = bounds.strip_suffix('+') {
        (coordinate(start)?, *length)
    } else {
        let pos = coordinate(bounds)?;
        (pos, pos)
    };
    // GenomeLocParser.validateGenomeLoc omits the upper bound check for
    // unknown lengths in a dictionary inferred from a feature index.
    if start < 1 || start > end || (*length != 0 && end > *length) {
        return Err(format!("interval outside contig or reversed: {spec}"));
    }
    Ok(SimpleInterval::new(Some(contig), start, end)?)
}

pub(crate) struct Header {
    pub(crate) lengths: BTreeMap<String, i32>,
    pub(crate) info: Vec<(String, bool)>,
    pub(crate) format: Vec<String>,
    pub(crate) samples: Vec<String>,
}

fn read_header(reader: &mut dyn BufRead) -> Result<Header, String> {
    let mut lines = reader.lines();
    let version = lines
        .next()
        .ok_or("empty VCF")?
        .map_err(|e| e.to_string())?;
    if !matches!(
        version.as_str(),
        "##fileformat=VCFv4.0" | "##fileformat=VCFv4.1" | "##fileformat=VCFv4.2"
    ) {
        return Err(format!(
            "unsupported VCF format header {version:?}; this port reads VCFv4.0 through VCFv4.2"
        ));
    }
    let mut header = Header {
        lengths: BTreeMap::new(),
        info: Vec::new(),
        format: Vec::new(),
        samples: Vec::new(),
    };
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with("##fileformat=") {
            return Err("VCF header contains a second fileformat declaration".into());
        }
        if line.starts_with("##contig=") {
            let attrs = meta_fields(&line)?;
            let id = attrs.get("ID").ok_or("missing contig ID")?;
            let length = attrs
                .get("length")
                .map(|v| v.parse::<i32>())
                .transpose()
                .map_err(|_| format!("invalid contig length for {id}"))?
                .unwrap_or(0);
            if length < 0 || header.lengths.insert(id.clone(), length).is_some() {
                return Err(format!("duplicate contig or invalid length for {id}"));
            }
        } else if line.starts_with("##INFO=") || line.starts_with("##FORMAT=") {
            let attrs = meta_fields(&line)?;
            let id = attrs
                .get("ID")
                .ok_or_else(|| format!("missing metadata ID: {line}"))?;
            if line.starts_with("##INFO=") {
                if !header.info.iter().any(|(k, _)| k == id) {
                    header
                        .info
                        .push((id.clone(), attrs.get("Type").is_some_and(|v| v == "Flag")));
                }
            } else if !header.format.contains(id) {
                header.format.push(id.clone());
            }
        } else if !line.starts_with("##") {
            let fields: Vec<_> = line.trim_end_matches('\t').split('\t').collect();
            if fields.len() < 8
                || fields[..8] != SITE_COLUMNS
                || (fields.len() > 8 && (fields[8] != "FORMAT" || fields.len() == 9))
            {
                return Err("invalid #CHROM header".into());
            }
            let mut seen = HashSet::new();
            for sample in fields.iter().skip(9) {
                if sample.is_empty() || !seen.insert(*sample) {
                    return Err("empty or duplicate VCF sample name".into());
                }
                header.samples.push((*sample).into());
            }
            return Ok(header);
        }
    }
    Err("missing #CHROM header".into())
}

fn meta_fields(line: &str) -> Result<BTreeMap<String, String>, String> {
    let raw = line
        .split_once("=<")
        .and_then(|(_, s)| s.strip_suffix('>'))
        .ok_or("invalid VCF metadata")?;
    let mut out = BTreeMap::new();
    let mut start = 0;
    let mut quoted = false;
    let mut escaped = false;
    for (i, c) in raw.char_indices().chain(std::iter::once((raw.len(), ','))) {
        match c {
            _ if escaped => escaped = false,
            '\\' if quoted => escaped = true,
            '"' => quoted = !quoted,
            ',' if !quoted => {
                let (k, v) = raw[start..i]
                    .split_once('=')
                    .ok_or("invalid VCF metadata field")?;
                out.insert(k.to_string(), v.trim_matches('"').to_string());
                start = i + 1;
            }
            _ => {}
        }
    }
    if quoted {
        return Err("unterminated quoted VCF metadata".into());
    }
    Ok(out)
}

pub(crate) fn open_vcf(
    path: &str,
    require_index: bool,
) -> Result<(htsjdk_io::JavaStream, Header), String> {
    let lower = path.to_ascii_lowercase();
    let compressed = [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|suffix| lower.ends_with(suffix));
    let index = if require_index || compressed {
        "true"
    } else {
        "false"
    };
    let mut stream = htsjdk_io::open_variant_stream(&[OsStr::new(path), OsStr::new(index)])?;
    let mut signature = String::new();
    stream
        .read_line(&mut signature)
        .map_err(|e| e.to_string())?;
    if signature.trim_end() != "RuGATK-HTSJDK-variant-1" {
        return Err("invalid HTSJDK variant transport signature".into());
    }
    let header = read_header(&mut stream)?;
    Ok((stream, header))
}

pub(crate) struct Record<'a> {
    pub(crate) columns: Vec<&'a str>,
    pub(crate) pos: i32,
    pub(crate) end: i32,
    pub(crate) reference: String,
    pub(crate) alts: Vec<String>,
}

pub(crate) fn symbolic(allele: &str) -> bool {
    allele.len() > 1
        && (allele.starts_with('<')
            || allele.ends_with('>')
            || allele.contains(['[', ']'])
            || allele.starts_with('.')
            || allele.ends_with('.'))
}

fn sequence(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

impl<'a> Record<'a> {
    pub(crate) fn parse(line: &'a str, header: &Header) -> Result<Self, String> {
        let columns: Vec<_> = line.split('\t').collect();
        let width = if header.samples.is_empty() {
            8
        } else {
            9 + header.samples.len()
        };
        if columns.len() != width || columns[..8].contains(&"") {
            return Err("unexpected VCF columns".into());
        }
        let pos = columns[1]
            .parse::<i32>()
            .map_err(|_| "invalid VCF position")?;
        if pos < 1 || !sequence(columns[3]) {
            return Err("invalid VCF position or REF".into());
        }
        let reference = columns[3].to_ascii_uppercase();
        let mut alts = Vec::new();
        if columns[4] != "." {
            for alt in columns[4].split(',') {
                let value = if symbolic(alt) {
                    alt.to_string()
                } else if sequence(alt) || alt == "*" {
                    alt.to_ascii_uppercase()
                } else {
                    return Err(format!("invalid ALT: {alt}"));
                };
                if value == reference || alts.contains(&value) {
                    return Err("duplicate VCF allele".into());
                }
                alts.push(value);
            }
        }
        if columns[6] == "0" {
            return Err("invalid VCF4 filter".into());
        }
        let mut info = BTreeMap::new();
        if columns[7] != "." {
            if columns[7].contains(' ') {
                return Err("space within INFO".into());
            }
            for field in columns[7].split(';').filter(|v| !v.is_empty()) {
                let (key, value) = field.split_once('=').unwrap_or((field, ""));
                let kind = header
                    .info
                    .iter()
                    .find(|(id, _)| id == key)
                    .map(|(_, flag)| *flag);
                if kind == Some(true) && value == "0" {
                    continue;
                }
                let value = if !value.is_empty() {
                    value
                } else if field.contains('=') || kind == Some(false) {
                    "."
                } else {
                    "true"
                };
                info.insert(key, value);
            }
        }
        let end = if let Some(value) = info.get("END") {
            value.parse::<i32>().map_err(|_| "invalid INFO/END")?
        } else {
            let span = i32::try_from(reference.len() - 1).map_err(|_| "REF length overflow")?;
            pos.checked_add(span)
                .ok_or("reference coordinate overflow")?
        };
        if end < pos {
            return Err("INFO/END precedes POS".into());
        }
        Ok(Self {
            columns,
            pos,
            end,
            reference,
            alts,
        })
    }

    pub(crate) fn variant_type(&self) -> &'static str {
        let mut types = self.alts.iter().map(|a| {
            if symbolic(a) {
                "SYMBOLIC"
            } else if a.len() != self.reference.len() {
                "INDEL"
            } else if a.len() == 1 {
                "SNP"
            } else {
                "MNP"
            }
        });
        let first = types.next().unwrap_or("NO_VARIATION");
        if types.any(|t| t != first) {
            "MIXED"
        } else {
            first
        }
    }

    pub(crate) fn format_value(&self, sample: usize, key: &str) -> Option<&str> {
        let fields = self.columns.get(8)?;
        let index = fields.split(':').position(|v| v == key)?;
        self.columns[9 + sample]
            .split(':')
            .nth(index)
            .filter(|value| !(key == "GT" && *value == "~"))
    }

    pub(crate) fn genotype(&self, sample: usize) -> Result<Vec<Option<usize>>, String> {
        let Some(gt) = self.format_value(sample, "GT") else {
            return Ok(Vec::new());
        };
        gt.split(['|', '/'])
            .map(|v| {
                if v == "." {
                    return Ok(None);
                }
                let i = v
                    .parse::<usize>()
                    .map_err(|_| "invalid GT allele".to_string())?;
                if i > self.alts.len() {
                    Err(format!("unknown GT allele {i}"))
                } else {
                    Ok(Some(i))
                }
            })
            .collect()
    }
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) mod arguments {
    use crate::command_line_program::{parseArgs, Argument, Cardinality, ParsedArguments};
    use crate::interval_argument_collection::IntervalArgumentCollection;
    use crate::reference_types::{Failure, HtsResult};
    use jni::JNIEnv;
    pub(crate) const fn arg(
        name: &'static str,
        short: &'static str,
        kind: &'static str,
        cardinality: Cardinality,
    ) -> Argument {
        Argument {
            name,
            short,
            kind,
            cardinality,
            doc: "",
        }
    }
    pub(crate) const fn fields(interval_cardinality: Cardinality) -> [Argument; 14] {
        use Cardinality::{ManyOptional, Optional as Single};
        [
            crate::command_line_program::QUIET,
            crate::command_line_program::VERBOSITY,
            crate::command_line_program::useJdkInflater,
            crate::command_line_program::useJdkDeflater,
            arg("output", "O", "GATKPath", Single),
            arg("variant", "V", "GATKPath", Single),
            arg("reference", "R", "GATKPath", Single),
            arg("intervals", "L", "String", interval_cardinality),
            arg("exclude-intervals", "XL", "String", ManyOptional),
            arg("interval-set-rule", "isr", "IntervalSetRule", Single),
            arg("interval-padding", "ip", "Integer", Single),
            arg("interval-exclusion-padding", "ixp", "Integer", Single),
            arg(
                "interval-merging-rule",
                "imr",
                "IntervalMergingRule",
                Single,
            ),
            arg(
                "disable-sequence-dictionary-validation",
                "disable-sequence-dictionary-validation",
                "Boolean",
                Single,
            ),
        ]
    }
    static OPTIONAL: [Argument; 14] = fields(Cardinality::ManyOptional);
    static REQUIRED: [Argument; 14] = fields(Cardinality::ManyRequired);
    #[derive(Default)]
    pub(crate) struct VariantArguments {
        pub input: Option<String>,
        pub output: Option<String>,
        pub reference: Option<String>,
        pub intervals: IntervalArgumentCollection,
        pub disable_validation: bool,
        pub collection_display:std::collections::BTreeMap<&'static str,Vec<String>>,
        pub path_tags: std::collections::BTreeMap<&'static str,Vec<Option<String>>>,
        output_set: bool,
        input_set: bool,
        input_tag: Option<String>,
    }
    fn required(name: &str) -> Failure {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    }
    pub(crate) fn integer(env: &mut JNIEnv, name: &str, value: &str) -> HtsResult<i32> {
        let s = env.new_string(value)?;
        match env.call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[(&s).into()],
        ) {
            Ok(n) => Ok(n.i()?),
            Err(error) => {
                if !env.exception_check()? {
                    return Err(error.into());
                }
                let exception = env.exception_occurred()?;
                env.exception_clear()?;
                if env.is_instance_of(&exception, "java/lang/NumberFormatException")? {
                    return Err(crate::command_line_program::ArgumentExceptionSite::InvalidNumber.error(Failure(1, format!("Argument {name} has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'."))));
                }
                env.throw(exception)?;
                Err(error.into())
            }
        }
    }
    pub(crate) fn parse(
        env: &mut JNIEnv,
        tool: &str,
        args: &[impl AsRef<std::ffi::OsStr>],
        requires_intervals: bool,
        include_conditional: &mut bool,
    ) -> HtsResult<Option<VariantArguments>> {
        parse_tool(
            env,
            tool,
            args,
            requires_intervals,
            include_conditional,
            &[],
            |_, _, _| Ok(false),
        )
    }
    pub(crate) fn parse_tool(
        env: &mut JNIEnv,
        tool: &str,
        args: &[impl AsRef<std::ffi::OsStr>],
        requires_intervals: bool,
        include_conditional: &mut bool,
        tool_fields: &[Argument],
        mut set: impl FnMut(&mut JNIEnv, &Argument, &[String]) -> HtsResult<bool>,
    ) -> HtsResult<Option<VariantArguments>> {
        let common_fields = if requires_intervals {
            &REQUIRED
        } else {
            &OPTIONAL
        };
        let fields = [
            common_fields.as_slice(),
            &[crate::command_line_program::tmpDir],
            tool_fields,
        ].concat();
        let mut tmp_dir = None;
        let mut verbosity = Some("INFO".to_owned());
        let mut jdk_inflater = false;
        let mut jdk_deflater = false;
        let Some(result) = parse_fields(
            env, tool, args, include_conditional, &fields,
            |env, field, values, _| {
                if set(env, field, values)? {
                    return Ok(true);
                }
                let first = values.first().map(String::as_str);
                match field.name {
                    "QUIET" => {},
                    "tmp-dir" => tmp_dir = first.map(str::to_owned),
                    "verbosity" => verbosity = crate::command_line_program::verbosityValue(env, field, first)?,
                    "use-jdk-inflater" => jdk_inflater = first.is_some_and(|v| v.eq_ignore_ascii_case("true")),
                    "use-jdk-deflater" => jdk_deflater = first.is_some_and(|v| v.eq_ignore_ascii_case("true")),
                    _ => return Ok(false),
                }
                Ok(true)
            },
        )? else { return Ok(None); };
        if tool == "VariantsToTable" && !result.output_set {
            return Err(required("output"));
        }
        result.check_required(requires_intervals)?;
        let package = match tool {
            "CountFalsePositives" => "validation.",
            "VariantsToTable" => "variantutils.",
            _ => "",
        };
        let owner = format!("org.broadinstitute.hellbender.tools.walkers.{package}{tool}");
        crate::logging_utils::setLoggingLevel(env, verbosity.as_deref().unwrap_or(""))?;
        crate::command_line_program::instanceMainPostParseArgs(
            env,
            &owner,
            tmp_dir.as_deref(),
            jdk_deflater,
            jdk_inflater,
        )?;
        Ok(Some(result))
    }
    pub(crate) fn parse_fields(
        env: &mut JNIEnv,
        tool: &str,
        args: &[impl AsRef<std::ffi::OsStr>],
        include_conditional: &mut bool,
        fields: &[Argument],
        mut set_tool_field: impl FnMut(
            &mut JNIEnv,
            &Argument,
            &[String],
            Option<&str>,
        ) -> HtsResult<bool>,
    ) -> HtsResult<Option<VariantArguments>> {
        let mut display=crate::command_line_program::ArgumentDisplay::default();
        let parsed=if fields.iter().any(|f|f.name=="snp-tranche") {
            let raw=crate::command_line_program::platformArguments(env,args)?;
            crate::command_line_program::parseWithDisplay(env,fields,raw,Some(&mut display))?
        } else {parseArgs(env,fields,args)?};
        let (values, tags) = match parsed {
            ParsedArguments::Help => {
                crate::command_line_program::print_usage(env, tool, "help")?;
                println!("Tool returned:\n0");
                return Ok(None);
            }
            ParsedArguments::Version => {
                crate::main_program::print_version_to_system_out(env)?;
                return Ok(None);
            }
            ParsedArguments::Values(v, tags) => (v, tags),
        };
        let mut input_set = false;
        let mut output_set = false;
        let mut result = VariantArguments::default();
        result.intervals.use_walker_logger = true;
        for (field, values) in values {
            crate::command_line_program::validateGATKPaths(env, field, &values)?;
            if set_tool_field(env, field, &values, tags.get(field.name).and_then(|v|v.last()).and_then(Option::as_deref))? {
                continue;
            }
            match field.name {
                "intervals" => result.intervals.intervalStrings = values,
                "exclude-intervals" => result.intervals.excludeIntervalStrings = values,
                "output" => {
                    output_set = true;
                    result.output = values.into_iter().next();
                }
                "reference" => result.reference = values.into_iter().next(),
                "variant" => {
                    input_set = true;
                    result.input_tag = tags.get("variant").and_then(|v| v.first()).cloned().flatten();
                    result.input = values.into_iter().next();
                }
                _ => {
                    let Some(v) = values.first() else {
                        continue;
                    };
                    let bad = |allowed: &str| {
                        Failure(1,format!("Argument {} has a bad value: {v}. '{v}' is not a valid value for {}. Allowed values are Possible values: {{{allowed}}} ",field.name,field.kind))
                    };
                    match field.name {
                        "disable-sequence-dictionary-validation" => {
                            result.disable_validation = v.eq_ignore_ascii_case("true")
                        }
                        "interval-padding" => {
                            result.intervals.intervalPadding = Some(integer(env, field.name, v)?)
                        }
                        "interval-exclusion-padding" => {
                            result.intervals.intervalExclusionPadding =
                                Some(integer(env, field.name, v)?)
                        }
                        "interval-set-rule" => {
                            result.intervals.intervalSetRule =
                                Some(v.parse().map_err(|_| bad("UNION, INTERSECTION"))?)
                        }
                        "interval-merging-rule" => {
                            result.intervals.intervalMergingRule =
                                Some(v.parse().map_err(|_| bad("ALL, OVERLAPPING_ONLY"))?)
                        }
                        _ => unreachable!("unexpected variant argument declaration"),
                    }
                }
            }
        }
        *include_conditional = false;
        display.0.retain(|name,items| {
            matches!(*name,"snp-tranche"|"indel-tranche"|"resource") && items.iter().any(|v|v.ends_with(".list")||v.ends_with(".args"))
        });
        result.collection_display=display.0;
        result.path_tags = tags;
        result.output_set = output_set;
        result.input_set = input_set;
        Ok(Some(result))
    }
    impl VariantArguments {
        pub(crate) fn check_required(&self, requires_intervals: bool) -> HtsResult<()> {
            if requires_intervals && !self.output_set {
                return Err(required("output"));
            }
            if !self.input_set {
                return Err(required("variant"));
            }
            if requires_intervals && self.intervals.intervalStrings.is_empty() {
                return Err(required("intervals"));
            }
            Ok(())
        }
        pub(crate) fn input(&self) -> HtsResult<crate::feature_input::FeatureInput<'_>> {
            self.input.as_deref().map(|raw| {
                crate::feature_input::FeatureInput::from_argument(raw, self.input_tag.as_deref())
            }).ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IllegalArgumentException: object cannot be null.".into(),
                )
            })
        }
    }
}
