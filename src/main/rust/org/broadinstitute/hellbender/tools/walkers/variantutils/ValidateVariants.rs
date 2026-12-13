//! GATK 4.7.0.0 ValidateVariants VCF and GVCF traversal.
use std::process::ExitCode;

pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("ValidateVariants")
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|code| code.try_into().ok())
                .unwrap_or(1),
        ),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod native {
    use crate::{
        command_line_program::{Argument, Cardinality},
        feature_data_source,
        genome_loc::GenomeLoc,
        genome_loc_sorted_set::{coveredSize, createSetFromSequenceDictionary, subtractRegions},
        interval_argument_collection::IntervalArgumentCollection,
        interval_utils::sortAndMergeIntervals,
        reference_file_source::with_reference,
        reference_types::{dictionary, hts_path, nio, pending, text, Failure, HtsResult},
        reference_walker::Cache,
        simple_interval::SimpleInterval,
        variant_walker::{
            arguments::{self, arg, fields},
            VariantWalker,
        },
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::collections::HashSet;
    use std::process::ExitCode;

    const ALLELE: &str = "Lhtsjdk/variant/variantcontext/Allele;";
    const SET: &str = "Ljava/util/Set;";
    const BOTH_ALLELES: &str =
        "(Lhtsjdk/variant/variantcontext/Allele;Lhtsjdk/variant/variantcontext/Allele;)V";
    const CONCRETE_TYPES: [&str; 4] = ["REF", "IDS", "ALLELES", "CHR_COUNTS"];
    const fn declarations() -> [Argument; 32] {
        use Cardinality::{ManyOptional, Optional as Single};
        let [quiet, verbosity, inflater, deflater, _, v, r, l, xl, isr, ip, ixp, imr, disable] = fields(ManyOptional);
        [
            arg("dbsnp", "D", "FeatureInput", Single),
            arg(
                "validation-type-to-exclude",
                "Xtype",
                "ValidationType",
                ManyOptional,
            ),
            arg(
                "do-not-validate-filtered-records",
                "do-not-validate-filtered-records",
                "Boolean",
                Single,
            ),
            arg("warn-on-errors", "warn-on-errors", "Boolean", Single),
            arg("validate-GVCF", "gvcf", "Boolean", Single),
            arg("fail-gvcf-on-overlap", "no-overlaps", "Boolean", Single),
            crate::gatk_tool::secondsBetweenProgressUpdates,
            crate::command_line_program::GATK_CONFIG_FILE,
            v,
            r,
            l,
            xl,
            isr,
            ip,
            ixp,
            imr,
            disable,
            quiet,
            verbosity,
            arg("lenient", "LE", "Boolean", Single),
            arg("sequence-dictionary", "", "GATKPath", Single),
            arg("tmp-dir", "", "File", Single),
            arg("input", "I", "GATKPath", ManyOptional),
            arg("read-index", "", "GATKPath", ManyOptional),
            arg(
                "read-validation-stringency",
                "VS",
                "ValidationStringency",
                Single,
            ),
            crate::gatk_tool::disableBamIndexCaching,
            crate::gatk_tool::cloudPrefetchBuffer,
            crate::gatk_tool::cloudIndexPrefetchBuffer,
            crate::command_line_program::NIO_MAX_REOPENS,
            crate::command_line_program::NIO_PROJECT_FOR_REQUESTER_PAYS,
            inflater,
            deflater,
        ]
    }
    static FIELDS: [Argument; 32] = declarations();

    #[derive(Default)]
    struct Options {
        dbsnp: Option<String>,
        dbsnp_tag: Option<String>,
        master: Option<String>,
        tmp_dir: Option<String>,
        jdk_inflater: bool,
        jdk_deflater: bool,
        reads: Vec<String>,
        indices: Vec<String>,
        stringency: Option<String>,
        disable_cache: bool,
        cloud_data: Option<i32>,
        cloud_index: Option<i32>,
        retries: Option<i32>,
        payer: Option<String>,
        quiet: bool,
        verbosity: Option<String>,
        seconds_between_updates: Option<f64>,
        excludeTypes: Vec<String>,
        filtered: Option<bool>,
        warn: bool,
        gvcf: Option<bool>,
        fail_overlap: Option<bool>,
    }
    impl Options {
        fn set(
            &mut self,
            env: &mut JNIEnv,
            field: &Argument,
            values: &[String],
            tag: Option<&str>,
        ) -> HtsResult<bool> {
            let val = values.first();
            let enabled = val.is_some_and(|v| v.eq_ignore_ascii_case("true"));
            match field.name {
                "QUIET" => {},
                "dbsnp" => {
                    self.dbsnp = val.cloned();
                    self.dbsnp_tag = tag.map(str::to_owned);
                }
                "gatk-config-file" => {}
                "seconds-between-progress-updates" => {
                    let raw = val.map(String::as_str).unwrap_or("null");
                    let s = env.new_string(raw)?;
                    self.seconds_between_updates = Some(
                        match env.call_static_method(
                            "java/lang/Double",
                            "parseDouble",
                            "(Ljava/lang/String;)D",
                            &[(&s).into()],
                        ) {
                            Ok(value) => value.d()?,
                            Err(error) => {
                                if env.exception_check()? {
                                    let thrown = env.exception_occurred()?;
                                    env.exception_clear()?;
                                    if env.is_instance_of(
                                        &thrown,
                                        "java/lang/NumberFormatException",
                                    )? {
                                        return Err(Failure(1,format!("Argument {} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.",field.name)));
                                    }
                                    env.throw(thrown)?;
                                }
                                return Err(error.into());
                            }
                        },
                    );
                }
                "verbosity" => {
                    if let Some(v) = val {
                        if !matches!(v.as_str(), "ERROR" | "WARNING" | "INFO" | "DEBUG") {
                            return Err(Failure(1,format!("Argument verbosity has a bad value: {v}. '{v}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} ")));
                        }
                        self.quiet = v == "ERROR";
                        self.verbosity = Some(v.clone());
                    }
                }
                // GATKTool uses this flag only when constructing a VariantContextWriter.
                "lenient" => {}
                "sequence-dictionary" => self.master = val.cloned(),
                "input" => self.reads = values.to_vec(),
                "cloud-prefetch-buffer" => {
                    self.cloud_data = val
                        .map(|v| arguments::integer(env, field.name, v))
                        .transpose()?
                }
                "cloud-index-prefetch-buffer" => {
                    self.cloud_index = val
                        .map(|v| arguments::integer(env, field.name, v))
                        .transpose()?
                }
                "gcs-max-retries" => {
                    self.retries = val
                        .map(|v| arguments::integer(env, field.name, v))
                        .transpose()?
                }
                "gcs-project-for-requester-pays" => self.payer = val.cloned(),
                "read-index" => self.indices = values.to_vec(),
                "disable-bam-index-caching" => self.disable_cache = enabled,
                "read-validation-stringency" => {
                    if let Some(v) = val {
                        if !matches!(v.as_str(), "SILENT" | "LENIENT" | "STRICT") {
                            return Err(Failure(1,format!("Argument read-validation-stringency has a bad value: {v}. '{v}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} ")));
                        }
                    }
                    self.stringency = val.cloned();
                }
                "tmp-dir" => self.tmp_dir = val.cloned(),
                "use-jdk-inflater" => self.jdk_inflater = enabled,
                "use-jdk-deflater" => self.jdk_deflater = enabled,
                "validation-type-to-exclude" => {
                    for v in values {
                        if v != "ALL" && !CONCRETE_TYPES.contains(&v.as_str()) {
                            return Err(Failure(1,format!("Argument validation-type-to-exclude has a bad value: {v}. '{v}' is not a valid value for ValidationType. Allowed values are Possible values: {{ALL, REF, IDS, ALLELES, CHR_COUNTS}} ")));
                        }
                    }
                    self.excludeTypes = values.to_vec();
                }
                "do-not-validate-filtered-records" => self.filtered = Some(enabled),
                "warn-on-errors" => self.warn = enabled,
                "validate-GVCF" => self.gvcf = Some(enabled),
                "fail-gvcf-on-overlap" => self.fail_overlap = Some(enabled),
                _ => return Ok(false),
            }
            Ok(true)
        }
    }

    struct Known {
        reader: GlobalRef,
        path: String,
        queryable: bool,
        dict: Option<GlobalRef>,
        cache: crate::feature_cache::FeatureCache,
    }
    impl Known {
        fn open(
            env: &mut JNIEnv,
            raw: &str,
            tag: Option<&str>,
            reference: Option<&str>,
        ) -> HtsResult<Self> {
            let feature_data_source::FeatureReaderInput {
                reader,
                path,
                pathname: absolute_name,
                hasIndex: has_index,
                supportsRandomAccess: queryable,
            } = feature_data_source::getFeatureReader(
                env,
                raw,
                tag,
                true,
                Some(feature_data_source::GenomicsDBOptions { reference }),
            )?;
            let header = env
                .call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])?
                .l()?;
            let dict = feature_data_source::getSequenceDictionary(env, &header, &path, has_index)?;
            let dict = if dict.is_null() {
                None
            } else {
                Some(env.new_global_ref(&dict)?)
            };
            Ok(Self {
                reader: env.new_global_ref(&reader)?,
                path: absolute_name,
                queryable,
                dict,
                cache: Default::default(),
            })
        }
        // FeatureDataSource.queryAndPrefetch and refillQueryCache.
        fn queryAndPrefetch(&mut self, env: &mut JNIEnv, loc: &SimpleInterval) -> HtsResult<()> {
            if !self.queryable {
                return Err(Failure(2,format!("Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",self.path)));
            }
            if self.cache.cacheHit(loc) {
                self.cache.trimToNewStartPosition(loc.getStart());
                return Ok(());
            }
            let end = loc.getEnd().checked_add(1000).ok_or_else(|| {
                Failure(3, "java.lang.ArithmeticException: integer overflow".into())
            })?;
            let interval = SimpleInterval::new(Some(loc.getContig()), loc.getStart(), end)
                .map_err(|e| Failure(3, e.to_string()))?;
            let contig = env.new_string(loc.getContig())?;
            let it = env
                .call_method(
                    self.reader.as_obj(),
                    "query",
                    "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;",
                    &[(&contig).into(), loc.getStart().into(), end.into()],
                )?
                .l()?;
            let filled = self
                .cache
                .fill(env, &it, interval)
                .map_err(|e| pending(env, e));
            let closed = env
                .call_method(&it, "close", "()V", &[])
                .map(|_| ())
                .map_err(|e| pending(env, e.into()));
            filled.and(closed)
        }
        fn getRSIDs<'a>(
            &mut self,
            env: &mut JNIEnv<'a>,
            loc: &SimpleInterval,
        ) -> HtsResult<JObject<'a>> {
            self.queryAndPrefetch(env, loc)?;
            let idset = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
            for record in self.cache.getCachedFeaturesUpToStopPosition(loc.getEnd()) {
                env.with_local_frame(8, |env| -> HtsResult<()> {
                    let ids = text(env, record.as_obj(), "getID")?;
                    let mut fields = ids.split(';').collect::<Vec<_>>();
                    if !ids.is_empty() {
                        while fields.last() == Some(&"") {
                            fields.pop();
                        }
                    }
                    for value in fields {
                        let key = env.auto_local(env.new_string(value)?);
                        env.call_method(&idset, "add", "(Ljava/lang/Object;)Z", &[(&*key).into()])?;
                    }
                    Ok(())
                })?;
            }
            if env.call_method(&idset, "isEmpty", "()Z", &[])?.z()? {
                Ok(JObject::null())
            } else {
                Ok(idset)
            }
        }
    }

    struct ValidateVariants<'a> {
        reference_path: Option<&'a str>,
        options: &'a Options,
        progressMeter: Option<crate::progress_meter::ProgressMeter>,
        input: &'a str,
        intervals: &'a IntervalArgumentCollection,
        reference: Option<GlobalRef>,
        reference_dict: GlobalRef,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
        known: Option<Known>,
        dictionary: Option<GlobalRef>,
        validationTypes: Vec<&'static str>,
        referenceReader: Cache,
        genomeLocSortedSet: Vec<GenomeLoc>,
        previousInterval: Option<SimpleInterval>,
        previousStart: i32,
        previousContig: String,
        previousIntervalIsReference: bool,
        firstOverlap: Option<SimpleInterval>,
    }
    impl ValidateVariants<'_> {
        fn warn(&self, message: &str) {
            if !self.options.quiet {
                eprintln!("WARN  ValidateVariants - {message}");
            }
        }
        fn throwOrWarn(&self, message: String) -> HtsResult<()> {
            if self.options.warn {
                self.warn(&format!("***** {message} *****"));
                Ok(())
            } else {
                Err(Failure(2, message))
            }
        }
        fn calculateValidationTypesToApply(&self) -> HtsResult<Vec<&'static str>> {
            let mut exclusions = self
                .options
                .excludeTypes
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>();
            if self.options.gvcf == Some(true) && !exclusions.contains(&"ALLELES") {
                self.warn("GVCF format is currently incompatible with allele validation. Not validating Alleles.");
                exclusions.push("ALLELES");
            }
            if exclusions.is_empty() {
                return Ok(vec!["ALL"]);
            }
            let set = exclusions.iter().copied().collect::<HashSet<_>>();
            if set.len() != exclusions.len() {
                self.warn("found repeat redundant validation types listed using the --validation-type-to-exclude argument");
            }
            if set.contains("ALL") {
                if set.len() > 1 {
                    self.warn("found ALL in the --validation-type-to-exclude list together with other concrete type exclusions that are redundant");
                }
                return Ok(Vec::new());
            }
            let result = CONCRETE_TYPES
                .into_iter()
                .filter(|k| !set.contains(k))
                .collect::<Vec<_>>();
            if self.reference.is_none() && result.contains(&"REF") {
                return Err(Failure(2,"Validation type REF was selected but no reference was provided.  A reference is specified with the -R command line argument.".into()));
            }
            Ok(result)
        }
        fn applyValidationType(
            env: &mut JNIEnv,
            vc: &JObject,
            reported: &JObject,
            observed: &JObject,
            ids: &JObject,
            t: &str,
        ) -> HtsResult<()> {
            match t {
                "ALL" if !observed.is_null() && !ids.is_null() => {
                    env.call_method(
                        vc,
                        "extraStrictValidation",
                        format!("({ALLELE}{ALLELE}{SET})V"),
                        &[reported.into(), observed.into(), ids.into()],
                    )?;
                }
                "ALL" => {
                    if !observed.is_null() {
                        env.call_method(
                            vc,
                            "validateReferenceBases",
                            BOTH_ALLELES,
                            &[reported.into(), observed.into()],
                        )?;
                    }
                    env.call_method(vc, "validateAlternateAlleles", "()V", &[])?;
                    env.call_method(vc, "validateChromosomeCounts", "()V", &[])?;
                    if !ids.is_null() {
                        env.call_method(vc, "validateRSIDs", "(Ljava/util/Set;)V", &[ids.into()])?;
                    }
                }
                "REF" => {
                    env.call_method(
                        vc,
                        "validateReferenceBases",
                        BOTH_ALLELES,
                        &[reported.into(), observed.into()],
                    )?;
                }
                "IDS" => {
                    if !ids.is_null() {
                        env.call_method(vc, "validateRSIDs", "(Ljava/util/Set;)V", &[ids.into()])?;
                    }
                }
                "ALLELES" => {
                    env.call_method(vc, "validateAlternateAlleles", "()V", &[])?;
                }
                "CHR_COUNTS" => {
                    env.call_method(vc, "validateChromosomeCounts", "()V", &[])?;
                }
                _ => unreachable!(),
            }
            Ok(())
        }
        fn validateVariantsOrder(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            loc: &SimpleInterval,
        ) -> HtsResult<()> {
            if self.previousContig != loc.getContig() {
                self.previousContig = loc.getContig().into();
                self.previousStart = -1;
            }
            if self.previousStart > -1 && loc.getStart() < self.previousStart {
                self.throwOrWarn(format!("In a GVCF all records must ordered. Record: {} covers a position previously traversed.",text(env,vc,"toStringWithoutGenotypes")?))?;
            }
            Ok(())
        }
        fn validateGVCFVariant(
            &self,
            env: &mut JNIEnv,
            vc: &JObject,
            non_ref: &JObject,
        ) -> HtsResult<()> {
            if !env
                .call_method(vc, "hasAllele", format!("({ALLELE})Z"), &[non_ref.into()])?
                .z()?
            {
                self.throwOrWarn(format!(
                    "In a GVCF all records must contain a <NON_REF> allele. Offending record: {}",
                    text(env, vc, "toStringWithoutGenotypes")?
                ))?;
            }
            Ok(())
        }
        fn addGVCFRecord(
            &mut self,
            env: &mut JNIEnv,
            vc: &JObject,
            loc: &SimpleInterval,
        ) -> HtsResult<()> {
            self.validateVariantsOrder(env, vc, loc)?;
            let non_ref = env
                .get_static_field(
                    "htsjdk/variant/variantcontext/Allele",
                    "NON_REF_ALLELE",
                    ALLELE,
                )?
                .l()?;
            let alts = env
                .call_method(vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?
                .l()?;
            let is_reference = if env.call_method(&alts, "size", "()I", &[])?.i()? == 1 {
                let alt = env
                    .call_method(
                        vc,
                        "getAlternateAllele",
                        format!("(I){ALLELE}"),
                        &[0.into()],
                    )?
                    .l()?;
                env.call_method(alt, "equals", "(Ljava/lang/Object;)Z", &[(&non_ref).into()])?
                    .z()?
            } else {
                false
            };
            let mut start = loc.getStart();
            let mut stop = loc.getEnd();
            if let Some(prev) = &self.previousInterval {
                if prev.overlaps(Some(loc)) && (self.previousIntervalIsReference || is_reference) {
                    self.warn(&format!(
                        "Current interval {loc} overlaps previous interval ending at {}",
                        prev.getEnd()
                    ));
                    self.firstOverlap = Some(loc.clone());
                }
                if prev
                    .overlapsWithMargin(Some(loc), 1)
                    .expect("positive margin")
                {
                    start = prev.getStart();
                    stop = stop.max(prev.getEnd());
                }
            }
            let dict = self
                .dictionary
                .as_ref()
                .expect("checked on traversal start")
                .as_obj();
            let name = env.new_string(loc.getContig())?;
            let rec = env
                .call_method(
                    dict,
                    "getSequence",
                    "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[(&name).into()],
                )?
                .l()?;
            if rec.is_null() {
                return Err(Failure(2,format!("Badly formed genome unclippedLoc: Contig {} given as location, but this contig isn't present in the Fasta sequence dictionary",loc.getContig())));
            }
            let index = env.call_method(&rec, "getSequenceIndex", "()I", &[])?.i()?;
            let length = env
                .call_method(&rec, "getSequenceLength", "()I", &[])?
                .i()?;
            let region = GenomeLoc {
                index,
                start,
                stop,
                length,
            };
            if let Some(last) = self
                .genomeLocSortedSet
                .last_mut()
                .filter(|last| last.overlapsP(region))
            {
                last.start = last.start.min(start);
                last.stop = last.stop.max(stop);
            } else {
                self.genomeLocSortedSet.push(region);
            }
            self.previousInterval = Some(
                SimpleInterval::new(Some(loc.getContig()), start, stop)
                    .map_err(|e| Failure(3, e.to_string()))?,
            );
            self.previousStart = loc.getStart();
            self.previousIntervalIsReference = is_reference;
            self.validateGVCFVariant(env, vc, &non_ref)
        }
        fn onTraversalSuccess(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if self.options.gvcf != Some(true) {
                return Ok(());
            }
            let dict = self
                .dictionary
                .as_ref()
                .expect("checked on traversal start")
                .as_obj();
            let included = if self.intervals.intervalsSpecified() {
                self.intervals.getTraversalParameters(env, dict)?.0.clone()
            } else {
                createSetFromSequenceDictionary(env, dict)?
            };
            let covered =
                sortAndMergeIntervals(std::mem::take(&mut self.genomeLocSortedSet), false);
            let uncovered = subtractRegions(included, &covered);
            let size = coveredSize(&uncovered);
            if size > 0 {
                let first = uncovered[0];
                let rec = env
                    .call_method(
                        dict,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[first.index.into()],
                    )?
                    .l()?;
                let name = text(env, &rec, "getSequenceName")?;
                self.throwOrWarn(format!("A GVCF must cover the entire region. Found {size} loci with no VariantContext covering it. The first uncovered segment is:{}",first.toString(&name)))?;
            }
            if let (Some(true), Some(loc)) = (self.options.fail_overlap, &self.firstOverlap) {
                self.throwOrWarn(format!("This GVCF contained overlapping reference blocks.  The first overlapping interval is {loc}"))?;
            }
            Ok(())
        }
    }
    impl VariantWalker for ValidateVariants<'_> {
        fn genomicsDBOptions(&self) -> Option<feature_data_source::GenomicsDBOptions<'_>> {
            Some(feature_data_source::GenomicsDBOptions {
                reference: self.reference_path,
            })
        }
        fn useFeatureCodec(&self) -> bool {
            true
        }
        fn readDictionary(&self) -> Option<(GlobalRef, bool)> {
            self.reads.clone()
        }
        fn masterDictionary(&self) -> Option<GlobalRef> {
            self.master.clone()
        }
        fn secondaryDictionary(&self) -> Option<GlobalRef> {
            self.known.as_ref().and_then(|k| k.dict.clone())
        }
        fn needsTraversalDictionary(&self) -> bool {
            self.options.gvcf == Some(true)
        }
        fn setTraversalDictionary(&mut self, env: &mut JNIEnv, dict: &JObject) -> HtsResult<()> {
            if !dict.is_null() {
                self.dictionary = Some(env.new_global_ref(dict)?);
            } else if let Some(known) = &self.known {
                self.dictionary = known.dict.clone();
            }
            Ok(())
        }
        fn onTraversalStart(&mut self, env: &mut JNIEnv, _header: &JObject) -> HtsResult<()> {
            let mut meter = crate::progress_meter::ProgressMeter::new(
                self.options.seconds_between_updates.unwrap_or(10.0),
            )?;
            meter.setRecordLabel("variants")?;
            if self.options.gvcf == Some(true) && self.dictionary.is_none() {
                return Err(Failure(2,"Validating a GVCF requires a sequence dictionary but no dictionary was able to be constructed from your input.".into()));
            }
            self.validationTypes = self.calculateValidationTypesToApply()?;
            if self.known.is_none()
                && self
                    .validationTypes
                    .iter()
                    .any(|t| matches!(*t, "ALL" | "IDS"))
            {
                self.warn("IDS validation cannot be done because no DBSNP file was provided");
                self.warn("Other possible validations will still be performed");
            }
            if self.reference.is_none()
                && self
                    .validationTypes
                    .iter()
                    .any(|t| matches!(*t, "ALL" | "REF"))
            {
                self.warn("REF validation cannot be done because no reference file was provided");
                self.warn("Other possible validations will still be performed");
            }
            meter.start(env)?;
            self.progressMeter = Some(meter);
            Ok(())
        }
        fn apply(&mut self, env: &mut JNIEnv, vc: &JObject, loc: &SimpleInterval) -> HtsResult<()> {
            if self.options.filtered == Some(true)
                && env.call_method(vc, "isFiltered", "()Z", &[])?.z()?
            {
                return self
                    .progressMeter
                    .as_mut()
                    .expect("started")
                    .update(env, |_| Ok(Some((loc.getContig().to_owned(), loc.getStart()))));
            }
            let reported = env
                .call_method(vc, "getReference", format!("(){ALLELE}"), &[])?
                .l()?;
            let length = env.call_method(&reported, "length", "()I", &[])?.i()?;
            let observed = if let Some(reader) = &self.reference {
                let bases = self.referenceReader.subsequence(
                    env,
                    reader.as_obj(),
                    self.reference_dict.as_obj(),
                    loc.getContig(),
                    loc.getStart(),
                    loc.getStart().wrapping_add(length).wrapping_sub(1),
                )?;
                let bytes = env.byte_array_from_slice(&bases)?;
                env.call_static_method(
                    "htsjdk/variant/variantcontext/Allele",
                    "create",
                    format!("([B){ALLELE}"),
                    &[(&bytes).into()],
                )?
                .l()?
            } else {
                JObject::null()
            };
            let ids = if let Some(known) = &mut self.known {
                known.getRSIDs(env, loc)?
            } else {
                JObject::null()
            };
            if self.options.gvcf == Some(true) {
                self.addGVCFRecord(env, vc, loc)?;
            }
            for t in &self.validationTypes {
                if let Err(failure) =
                    Self::applyValidationType(env, vc, &reported, &observed, &ids, t)
                {
                    if !env.exception_check()? {
                        return Err(failure);
                    }
                    let error = env.exception_occurred()?;
                    env.exception_clear()?;
                    if env.is_instance_of(&error, "htsjdk/tribble/TribbleException")? {
                        self.throwOrWarn(format!(
                            "Input {} fails strict validation of type {t}: {}",
                            self.input,
                            text(env, &error, "getMessage")?
                        ))?;
                    } else {
                        env.throw(error)?;
                        return Err(failure);
                    }
                }
            }
            self.progressMeter
                .as_mut()
                .expect("started")
                .update(env, |_| Ok(Some((loc.getContig().to_owned(), loc.getStart()))))
        }
    }

    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
    ) -> HtsResult<()> {
        let raw = crate::command_line_program::platformArguments(env, args)?;
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        crate::logging_utils::initialize(env)?;
        let mut settings = Options {
            stringency: Some("SILENT".into()),
            ..Options::default()
        };
        let Some(options) = arguments::parse_fields(
            env,
            "ValidateVariants",
            args,
            conditional,
            &FIELDS,
            |env, field, vs, tag| settings.set(env, field, vs, tag),
        )?
        else {
            return Ok(());
        };
        if settings.filtered.is_some()
            && (settings.gvcf.is_some() || settings.fail_overlap.is_some())
        {
            let mutex = match (settings.gvcf.is_some(), settings.fail_overlap.is_some()) {
                (true, true) => "validate-GVCF fail-gvcf-on-overlap",
                (true, false) => "validate-GVCF",
                _ => "fail-gvcf-on-overlap",
            };
            return Err(Failure(1,format!("Argument 'do-not-validate-filtered-records' cannot be used in conjunction with argument(s) {mutex}")));
        }
        options.check_required(false)?;
        crate::logging_utils::setLoggingLevel(
            env,
            settings.verbosity.as_deref().unwrap_or("INFO"),
        )?;
        crate::command_line_program::instanceMainPostParseArgs(
            env,
            "ValidateVariants",
            settings.tmp_dir.as_deref(),
            settings.jdk_deflater,
            settings.jdk_inflater,
        )?;
        let remote_reads = settings.reads.iter().chain(&settings.indices).any(|p| {
            p.split_once(':').is_some_and(|(scheme, _)| {
                matches!(
                    scheme.to_ascii_lowercase().as_str(),
                    "http" | "https" | "gs"
                )
            })
        });
        if remote_reads || settings.retries.is_some() || settings.payer.is_some() {
            crate::bucket_utils::setGlobalNIODefaultOptions(
                env,
                settings.retries.unwrap_or_else(|| config.gcsMaxRetries()),
                settings
                    .payer
                    .as_deref()
                    .or(Some(config.gcsProjectForRequesterPays())),
            )?;
        }
        let master = settings
            .master
            .as_deref()
            .map(|p| -> HtsResult<_> {
                let m = crate::reference_utils::loadFastaDictionary(env, p)?;
                Ok(env.new_global_ref(m)?)
            })
            .transpose()?;
        let traverse = |env: &mut JNIEnv, reference: &JObject| -> HtsResult<()> {
            let dict = if reference.is_null() {
                JObject::null()
            } else {
                dictionary(env, reference)?
            };
            let walk = |env: &mut JNIEnv, reads: Option<(GlobalRef, bool)>| -> HtsResult<()> {
                let known = settings
                    .dbsnp
                    .as_deref()
                    .map(|v| {
                        Known::open(
                            env,
                            v,
                            settings.dbsnp_tag.as_deref(),
                            options.reference.as_deref(),
                        )
                    })
                    .transpose()?;
                let mut tool = ValidateVariants {
                    reference_path: options.reference.as_deref(),
                    options: &settings,
                    progressMeter: None,
                    input: options.input()?,
                    intervals: &options.intervals,
                    reference: if reference.is_null() {
                        None
                    } else {
                        Some(env.new_global_ref(reference)?)
                    },
                    reference_dict: env.new_global_ref(&dict)?,
                    reads,
                    master,
                    known,
                    dictionary: None,
                    validationTypes: Vec::new(),
                    referenceReader: Cache::new(),
                    genomeLocSortedSet: Vec::new(),
                    previousInterval: None,
                    previousContig: String::new(),
                    previousStart: -1,
                    previousIntervalIsReference: true,
                    firstOverlap: None,
                };
                let result = feature_data_source::iterator_with_reference(
                    env,
                    options.input()?,
                    &options.intervals,
                    &mut tool,
                    &dict,
                    options.disable_validation,
                )
                .and_then(|_| tool.progressMeter.as_mut().expect("started").stop(env))
                .and_then(|_| tool.onTraversalSuccess(env))
                .map_err(|e| pending(env, e));
                if let Some(known) = tool.known {
                    let closed = env
                        .call_method(known.reader.as_obj(), "close", "()V", &[])
                        .map(|_| ())
                        .map_err(|e| pending(env, e.into()));
                    result.and(closed)
                } else {
                    result
                }
            };
            if settings.reads.is_empty() {
                return walk(env, None);
            }
            let reference = options
                .reference
                .as_deref()
                .map(|raw| {
                    let h = hts_path(env, raw)?;
                    nio(env, &h)
                })
                .transpose()?;
            let sources = crate::gatk_tool::ReadSourceArguments {
                inputs: &settings.reads,
                indices: &settings.indices,
                stringency: settings.stringency.as_deref(),
                cache_indices: options.intervals.intervalsSpecified() && !settings.disable_cache,
                cloud_data: settings
                    .cloud_data
                    .unwrap_or_else(|| config.cloudPrefetchBuffer()),
                cloud_index: settings
                    .cloud_index
                    .unwrap_or_else(|| config.cloudIndexPrefetchBuffer()),
            };
            let (source, cram) =
                crate::gatk_tool::GATKTool::initializeVariantReads(env, &sources, reference.as_ref())?;
            let result = (|| -> HtsResult<()> {
                let header = source.getHeaderForReads(env)?;
                let reads = dictionary(env, &header)?;
                let dictionary = env.new_global_ref(reads)?;
                walk(env, Some((dictionary, cram)))
            })()
            .map_err(|e| pending(env, e));
            result.and(source.close(env))
        };
        if let Some(raw) = options.reference.as_deref() {
            with_reference(env, raw, traverse)
        } else {
            traverse(env, &JObject::null())
        }
    }
    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut conditional = true;
        match execute(env, args, &mut conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                let Failure(code, message) = pending(env, err);
                let message = if code == 3 {
                    message
                        .strip_prefix("Java exception was thrown: ")
                        .map(str::to_owned)
                        .unwrap_or(message)
                } else {
                    message
                };
                crate::command_line_program::report(
                    env,
                    "ValidateVariants",
                    Failure(code, message),
                    conditional,
                )
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;
