//! Site-frequency and completion decisions from GetPileupSummaries in GATK 4.7.0.0.
#![allow(non_snake_case)]

/// The two CLI limits are exclusive. Both comparisons reject NaN.
pub fn alleleFrequencyInRange(minimum: f64, frequency: f64, maximum: f64) -> bool {
    minimum < frequency && frequency < maximum
}

/// An empty traversal succeeds. Missing AF is fatal only when no qualifying variant had AF.
pub fn onTraversalSuccess(saw_without_frequency: bool, saw_with_frequency: bool) -> bool {
    !saw_without_frequency || saw_with_frequency
}

pub const fn requiresReads() -> bool {
    true
}
pub const fn requiresReference() -> bool {
    false
}
pub const fn requiresIntervals() -> bool {
    true
}
pub const fn requiresFeatures() -> bool {
    true
}

#[cfg(feature = "htsjdk-jni")]
pub fn getDefaultReadFilters<'j>(
    env: &mut jni::JNIEnv<'j>,
) -> jni::errors::Result<jni::objects::JObject<'j>> {
    const LIBRARY: &str = "org/broadinstitute/hellbender/engine/filters/ReadFilterLibrary";
    const FILTERS: [(&str, &str); 9] = [
        (
            "MAPPING_QUALITY_AVAILABLE",
            "MappingQualityAvailableReadFilter",
        ),
        (
            "MAPPING_QUALITY_NOT_ZERO",
            "MappingQualityNotZeroReadFilter",
        ),
        ("MAPPED", "MappedReadFilter"),
        ("PRIMARY_LINE", "PrimaryLineReadFilter"),
        ("NOT_DUPLICATE", "NotDuplicateReadFilter"),
        (
            "PASSES_VENDOR_QUALITY_CHECK",
            "PassesVendorQualityCheckReadFilter",
        ),
        (
            "NON_ZERO_REFERENCE_LENGTH_ALIGNMENT",
            "NonZeroReferenceLengthAlignmentReadFilter",
        ),
        (
            "MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE",
            "MateOnSameContigOrNoMappedMateReadFilter",
        ),
        ("GOOD_CIGAR", "GoodCigarReadFilter"),
    ];
    let filters = env.new_object("java/util/ArrayList", "()V", &[])?;
    let mapping_quality = env.new_object(
        "org/broadinstitute/hellbender/engine/filters/MappingQualityReadFilter",
        "(I)V",
        &[50.into()],
    )?;
    env.call_method(
        &filters,
        "add",
        "(Ljava/lang/Object;)Z",
        &[(&mapping_quality).into()],
    )?;
    let library = env.find_class(LIBRARY)?;
    for (name, class) in FILTERS {
        let descriptor = format!("L{LIBRARY}${class};");
        let filter = env.get_static_field(&library, name, descriptor)?.l()?;
        env.call_method(
            &filters,
            "add",
            "(Ljava/lang/Object;)Z",
            &[(&filter).into()],
        )?;
    }
    let wellformed = env.new_object(
        "org/broadinstitute/hellbender/engine/filters/WellformedReadFilter",
        "()V",
        &[],
    )?;
    env.call_method(
        &filters,
        "add",
        "(Ljava/lang/Object;)Z",
        &[(&wellformed).into()],
    )?;
    Ok(filters)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) mod traversal {
    use crate::{
        feature_context::FeatureContext,
        feature_data_source::IndexedFeatureSource,
        java_stack_trace::{CallerScope, Site},
        locus_iterator_by_state::LocusRead,
        locus_walker::LocusWalker,
        locus_walker_cli::work,
        pileup_summary::{file, PileupSummary, PileupSummaryTableWriter},
        read_pileup::ReadPileup,
        reference_types::{exception_if, pending, text, Failure, HtsResult},
        table_utils::SAMPLE_METADATA_TAG,
        user_exception,
    };
    use jni::{objects::JObject, JNIEnv};

    pub(crate) const OWNER: &str =
        "org.broadinstitute.hellbender.tools.walkers.contamination.GetPileupSummaries";
    pub(crate) const DEFAULT_MINIMUM_MAPPING_QUALITY: i32 = 50;
    pub(crate) const DEFAULT_MIN_POPULATION_AF: f64 = 0.01;
    pub(crate) const DEFAULT_MAX_POPULATION_AF: f64 = 0.2;

    fn site(method: &'static str, line: i32) -> Site {
        Site::new(OWNER, method, "GetPileupSummaries.java", line)
    }

    pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
        &[
            "MappingQualityReadFilter",
            "MappingQualityAvailableReadFilter",
            "MappingQualityNotZeroReadFilter",
            "MappedReadFilter",
            "PrimaryLineReadFilter",
            "NotDuplicateReadFilter",
            "PassesVendorQualityCheckReadFilter",
            "NonZeroReferenceLengthAlignmentReadFilter",
            "MateOnSameContigOrNoMappedMateReadFilter",
            "GoodCigarReadFilter",
            "WellformedReadFilter",
        ]
    }

    fn userError(message: String, class: &str, at: Site) -> Failure {
        let mut sites = vec![at];
        sites.extend(CallerScope::frames());
        Failure(2, message).with_java_trace(class, &sites)
    }

    fn runtimeError(message: &str, frames: &[Site]) -> Failure {
        frames
            .iter()
            .copied()
            .chain(CallerScope::frames())
            .fold(Failure(3, message.to_owned()), |err, frame| {
                frame.native(err)
            })
    }

    pub(crate) struct GetPileupSummaries<'a, 'j> {
        pub(crate) outputTable: Option<&'a str>,
        pub(crate) minPopulationAlleleFrequency: f64,
        pub(crate) maxPopulationAlleleFrequency: f64,
        sawVariantsWithoutAlleleFrequency: bool,
        sawVariantsWithAlleleFrequency: bool,
        writer: Option<PileupSummaryTableWriter<'j>>,
    }

    impl<'a, 'j> GetPileupSummaries<'a, 'j> {
        pub(crate) fn new(outputTable: Option<&'a str>, minimum: f64, maximum: f64) -> Self {
            Self {
                outputTable,
                minPopulationAlleleFrequency: minimum,
                maxPopulationAlleleFrequency: maximum,
                sawVariantsWithoutAlleleFrequency: false,
                sawVariantsWithAlleleFrequency: false,
                writer: None,
            }
        }
        fn onTraversalStart(
            &mut self,
            env: &mut JNIEnv<'j>,
            source: &IndexedFeatureSource,
            reads: &JObject,
        ) -> HtsResult<()> {
            let header = env
                .call_method(
                    source.reader.as_obj(),
                    "getHeader",
                    "()Ljava/lang/Object;",
                    &[],
                )?
                .l()?;
            let info = env
                .call_method(
                    &header,
                    "getInfoHeaderLines",
                    "()Ljava/util/Collection;",
                    &[],
                )?
                .l()?;
            let it = env
                .call_method(&info, "iterator", "()Ljava/util/Iterator;", &[])?
                .l()?;
            let mut alleleFrequencyInHeader = false;
            while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
                let af = env.with_local_frame(6, |env| -> HtsResult<_> {
                    let line = env
                        .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    Ok(text(env, &line, "getID")? == "AF")
                })?;
                if af {
                    alleleFrequencyInHeader = true;
                    break;
                }
            }
            if !alleleFrequencyInHeader {
                return Err(userError("Bad input: Population vcf does not have an allele frequency (AF) info field in its header.".into(),
                    user_exception::BAD_INPUT,site("onTraversalStart",194)));
            }
            let Some(output) = self.outputTable else {
                return Err(runtimeError("java.lang.IllegalArgumentException: The path cannot be null.",&[
                    Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",643),
                    Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","<init>","TableWriter.java",142),
                    Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.PileupSummary$PileupSummaryTableWriter","<init>","PileupSummary.java",174),
                    site("onTraversalStart",198),
                ]));
            };
            let file = file(env, output)?;
            let path = env
                .call_method(&file, "toPath", "()Ljava/nio/file/Path;", &[])?
                .l()?;
            let action = (|| -> HtsResult<()> {
                self.writer = Some(PileupSummaryTableWriter::new(env, &path)?);
                let samples = crate::read_utils::sampleNamesFromHeader(env, reads)?;
                let Some(name) = samples.first() else {
                    return Err(runtimeError(
                        "java.util.NoSuchElementException: No value present",
                        &[
                            Site::new("java.base/java.util.Optional", "get", "Optional.java", 143),
                            site("onTraversalStart", 199),
                        ],
                    ));
                };
                self.writer.as_ref().expect("opened table").writeMetadata(
                    env,
                    SAMPLE_METADATA_TAG,
                    name,
                )
            })();
            if action.is_err() {
                if let Some(ex) = exception_if(env, "java/io/IOException")? {
                    let path = text(env, &file, "getAbsolutePath")?;
                    let detail = text(env, &ex, "getMessage")?;
                    crate::java_stack_trace::add_frames(env,&ex,&[
                        Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","<init>","TableWriter.java",142),
                        Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.PileupSummary$PileupSummaryTableWriter","<init>","PileupSummary.java",174),
                    ])?;
                    return Err(user_exception::file_error(
                        env,
                        "org/broadinstitute/hellbender/exceptions/UserException$CouldNotCreateOutputFile",
                        format!("Couldn't write file {path} because exception {detail}"),
                        &ex,
                        Some(site("onTraversalStart", 198)),
                        site("onTraversalStart", 202),
                    )?);
                }
            }
            action
        }

        fn alleleFrequencyInRange(&mut self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
            let key = env.new_string("AF")?;
            if !env
                .call_method(
                    vc,
                    "hasAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&key).into()],
                )?
                .z()?
            {
                if !self.sawVariantsWithoutAlleleFrequency {
                    let contig = text(env, vc, "getContig")?;
                    let start = env.call_method(vc, "getStart", "()I", &[])?.i()?;
                    crate::logging_utils::log(env,OWNER,"warn",&format!("Variant context at {contig}:{start} lacks allele frequency (AF) field."))?;
                    self.sawVariantsWithoutAlleleFrequency = true;
                }
                return Ok(false);
            }
            self.sawVariantsWithAlleleFrequency = true;
            let frequency = env
                .call_method(
                    vc,
                    "getAttributeAsDouble",
                    "(Ljava/lang/String;D)D",
                    &[(&key).into(), (-1.0f64).into()],
                )?
                .d()?;
            Ok(super::alleleFrequencyInRange(
                self.minPopulationAlleleFrequency,
                frequency,
                self.maxPopulationAlleleFrequency,
            ))
        }

        fn apply(
            &mut self,
            env: &mut JNIEnv,
            pileup: &ReadPileup<LocusRead>,
            context: FeatureContext<'_>,
        ) -> HtsResult<()> {
            // Only the first overlapping record can contribute, including
            // when an earlier indel spans a biallelic SNP at this locus.
            let mut vcs = context.getValues(env).map_err(|error| {
                if error.0 != 2 || error.2.is_some() {
                    return error;
                }
                let mut frames = vec![
                    Site::new(
                        "org.broadinstitute.hellbender.engine.FeatureDataSource",
                        "queryAndPrefetch",
                        "FeatureDataSource.java",
                        580,
                    ),
                    Site::new(
                        "org.broadinstitute.hellbender.engine.FeatureManager",
                        "getFeatures",
                        "FeatureManager.java",
                        363,
                    ),
                    Site::new(
                        "org.broadinstitute.hellbender.engine.FeatureContext",
                        "getValues",
                        "FeatureContext.java",
                        173,
                    ),
                    Site::new(
                        "org.broadinstitute.hellbender.engine.FeatureContext",
                        "getValues",
                        "FeatureContext.java",
                        125,
                    ),
                    site("apply", 209),
                ];
                frames.extend(CallerScope::frames());
                error.with_java_trace(user_exception::CLASS, &frames)
            })?;
            let Some(vc) = vcs.next() else {
                return Ok(());
            };
            if env
                .call_method(vc.as_obj(), "isBiallelic", "()Z", &[])?
                .z()?
                && env.call_method(vc.as_obj(), "isSNP", "()Z", &[])?.z()?
                && self.alleleFrequencyInRange(env, vc.as_obj())?
            {
                let record = PileupSummary::fromVariantContext(env, vc.as_obj(), pileup)?;
                let written = self
                    .writer
                    .as_mut()
                    .expect("opened table")
                    .writeRecord(env, &record);
                if written.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
                    return Err(userError(
                        format!(
                            "Encountered an IO exception while writing to {}",
                            self.outputTable.unwrap_or_default()
                        ),
                        user_exception::CLASS,
                        site("apply", 219),
                    ));
                }
                written?;
            }
            Ok(())
        }

        fn onTraversalSuccess(&self) -> HtsResult<()> {
            if !super::onTraversalSuccess(
                self.sawVariantsWithoutAlleleFrequency,
                self.sawVariantsWithAlleleFrequency,
            ) {
                return Err(userError(
                    "Bad input: No variants in population vcf had an allele frequency (AF) field."
                        .into(),
                    user_exception::BAD_INPUT,
                    site("onTraversalSuccess", 228),
                ));
            }
            Ok(())
        }
        fn closeTool(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
            if let Some(mut writer) = self.writer.take() {
                let result = writer.close(env);
                if result.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
                    return Err(userError(
                        format!(
                            "Encountered an IO exception while closing {}",
                            self.outputTable.unwrap_or_default()
                        ),
                        user_exception::CLASS,
                        site("closeTool", 241),
                    ));
                }
                result?;
            }
            Ok(())
        }
        pub(crate) fn doWork(
            &mut self,
            env: &mut JNIEnv<'j>,
            walker: &mut LocusWalker<'_, 'j>,
            source: &mut IndexedFeatureSource,
        ) -> HtsResult<()> {
            let result = (|| -> HtsResult<()> {
                let header = walker.engine.getHeaderForReads(env)?;
                {
                    let _start = CallerScope::enter(&[work(1124)]);
                    self.onTraversalStart(env, source, &header)?;
                }
                walker.meter.start(env)?;
                {
                    let _traverse = CallerScope::enter(&[work(1126)]);
                    walker.traverse::<false>(env, &header, |env, pileup, reference| {
                        let context =
                            FeatureContext::new(Some(&mut *source), reference.getInterval());
                        self.apply(env, pileup, context)
                    })?;
                }
                if !walker.meter.stopped() {
                    walker.meter.stop(env)?;
                }
                let _success = CallerScope::enter(&[work(1130)]);
                self.onTraversalSuccess()
            })()
            .map_err(|e| pending(env, e));
            let _close = CallerScope::enter(&[work(1131)]);
            result.and(self.closeTool(env))
        }
    }
}
