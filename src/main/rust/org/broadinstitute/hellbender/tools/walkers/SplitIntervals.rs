//! SplitIntervals from GATK 4.7.0.0.
use std::process::ExitCode;

#[cfg(feature = "jvm-free")]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    crate::main_program::run_named("SplitIntervals", args, crate::split_intervals_native::run_os)
}

#[cfg(not(feature = "jvm-free"))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg("SplitIntervals")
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
        gatk_tool,
        java_stack_trace::{self as trace, AtJavaSite, Site},
        logging_utils, reference_types::{text,Failure,HtsResult},
    };
    use jni::{
        objects::{GlobalRef, JObject, JObjectArray},
        JNIEnv,
    };
    use std::collections::BTreeMap;
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.SplitIntervals";
    const MODE: &str = "picard/util/IntervalList/IntervalListScatterMode";
    const LIST: &str = "htsjdk/samtools/util/IntervalList";
    const DEFAULT_EXTENSION: &str = "-scattered.interval_list";
    const MISSING_DICTIONARY: &str = concat!(
        "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
        "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
        "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
        "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
    );
    fn here(method: &'static str, line: i32) -> Site {
        Site::new(OWNER, method, "SplitIntervals.java", line)
    }
    #[derive(Default)]
    struct SplitIntervals {
        scatterCount: i32,
        minContigSize: i32,
        subdivisionMode: Option<GlobalRef>,
        prefix: Option<String>,
        extension: Option<String>,
        numDigits: i32,
        dontMixContigs: bool,
    }
    pub(crate) fn mode<'j>(env: &mut JNIEnv<'j>, name: &str) -> HtsResult<JObject<'j>> {
        let input = env.new_string(name)?;
        match env.call_static_method(
            MODE,
            "valueOf",
            "(Ljava/lang/String;)Lpicard/util/IntervalList/IntervalListScatterMode;",
            &[(&input).into()],
        ) {
            Ok(v) => Ok(v.l()?),
            Err(error) => {
                if crate::reference_types::exception_if(env, "java/lang/IllegalArgumentException")?
                    .is_none()
                {
                    return Err(error.into());
                }
                let values = JObjectArray::from(
                    env.call_static_method(
                        MODE,
                        "values",
                        "()[Lpicard/util/IntervalList/IntervalListScatterMode;",
                        &[],
                    )?
                    .l()?,
                );
                let mut entries = Vec::new();
                for idx in 0..env.get_array_length(&values)? {
                    let v = env.get_object_array_element(&values, idx)?;
                    entries.push(format!(
                        "{} ({})",
                        text(env, &v, "name")?,
                        text(env, &v, "getHelpDoc")?
                    ));
                }
                Err(Failure(1,format!("Argument subdivision-mode has a bad value: {name}. '{name}' is not a valid value for IntervalListScatterMode. Allowed values are {}",entries.join("\n"))))
            }
        }
    }
    fn list<'j>(env: &mut JNIEnv<'j>, dict: &JObject) -> HtsResult<JObject<'j>> {
        Ok(env.new_object(
            LIST,
            "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
            &[dict.into()],
        )?)
    }
    fn splitByContig(
        env: &mut JNIEnv,
        scattered: &JObject,
        dict: &JObject,
    ) -> HtsResult<Vec<GlobalRef>> {
        let mut output = Vec::new();
        let size = env.call_method(scattered, "size", "()I", &[])?.i()?;
        for i in 0..size {
            let bucket = env
                .call_method(scattered, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let positions = env
                .call_method(&bucket, "getIntervals", "()Ljava/util/List;", &[])?
                .l()?;
            let count = env.call_method(&positions, "size", "()I", &[])?.i()?;
            let mut groups = BTreeMap::new();
            for j in 0..count {
                env.with_local_frame(8, |env| -> HtsResult<()> {
                    let il = env
                        .call_method(&positions, "get", "(I)Ljava/lang/Object;", &[j.into()])?
                        .l()?;
                    let chrom = env
                        .call_method(&il, "getContig", "()Ljava/lang/String;", &[])?
                        .l()?;
                    let key = env
                        .call_method(
                            dict,
                            "getSequenceIndex",
                            "(Ljava/lang/String;)I",
                            &[(&chrom).into()],
                        )?
                        .i()?;
                    if let std::collections::btree_map::Entry::Vacant(entry) = groups.entry(key) {
                        let group = list(env, dict)?;
                        entry.insert(env.new_global_ref(group)?);
                    }
                    env.call_method(
                        groups[&key].as_obj(),
                        "add",
                        "(Lhtsjdk/samtools/util/Interval;)V",
                        &[(&il).into()],
                    )?;
                    Ok(())
                })?;
            }
            output.extend(groups.into_values());
            env.delete_local_ref(positions)?;
            env.delete_local_ref(bucket)?;
        }
        Ok(output)
    }
    impl SplitIntervals {
        fn traverse(&self) {}
        fn onTraversalStart(
            &self,
            env: &mut JNIEnv,
            outputDir: Option<&str>,
            dict: &JObject,
            userIntervals: Option<&[crate::genome_loc::GenomeLoc]>,
        ) -> HtsResult<()> {
            if self.scatterCount <= 0 {
                return Err(crate::numt_diagnostics::native_error(
                    env,
                    "java.lang.IllegalArgumentException",
                    "java/lang/IllegalArgumentException",
                    "scatter-count must be > 0.",
                    &[
                        Site::new("org.broadinstitute.hellbender.utils.Utils","validateArg","Utils.java",798),
                        Site::new(
                            "org.broadinstitute.hellbender.utils.param.ParamUtils",
                            "isPositive",
                            "ParamUtils.java",
                            152,
                        ),
                        here("onTraversalStart", 128),
                    ],
                )?);
            }
            let Some(raw) = outputDir else {
                return Err(crate::numt_diagnostics::native_error(
                    env,
                    "java.lang.NullPointerException",
                    "java/lang/NullPointerException",
                    r#"Cannot invoke "java.io.File.exists()" because "this.outputDir" is null"#,
                    &[here("onTraversalStart", 130)],
                )?);
            };
            let path = env.new_string(raw)?;
            let directory =
                env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&path).into()])?;
            if !env.call_method(&directory, "exists", "()Z", &[])?.z()?
                && !env.call_method(&directory, "mkdir", "()Z", &[])?.z()?
            {
                let abs = text(env, &directory, "getAbsolutePath")?;
                return Err(crate::numt_diagnostics::native_error(
                    env,
                    "htsjdk.samtools.util.RuntimeIOException",
                    "htsjdk/samtools/util/RuntimeIOException",
                    &format!("Unable to create directory: {abs}"),
                    &[here("onTraversalStart", 131)],
                )?);
            }
            if dict.is_null() {
                return Err(Failure(1, "Failed to load reference dictionary".into()));
            }
            let all: Vec<_>;
            let intervals = if let Some(intervals) = userIntervals {
                intervals
            } else {
                all = crate::genome_loc_sorted_set::createSetFromSequenceDictionary(env, dict)?
                    .into_iter()
                    .filter(|x| x.length >= self.minContigSize)
                    .collect();
                &all
            };
            let input = list(env, dict)?;
            for x in intervals {
                env.with_local_frame(8, |env| -> HtsResult<()> {
                    let seq = env
                        .call_method(
                            dict,
                            "getSequence",
                            "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                            &[x.index.into()],
                        )?
                        .l()?;
                    let contig = env
                        .call_method(seq, "getSequenceName", "()Ljava/lang/String;", &[])?
                        .l()?;
                    let obj = env.new_object(
                        "htsjdk/samtools/util/Interval",
                        "(Ljava/lang/String;II)V",
                        &[(&contig).into(), x.start.into(), x.stop.into()],
                    )?;
                    env.call_method(
                        &input,
                        "add",
                        "(Lhtsjdk/samtools/util/Interval;)V",
                        &[(&obj).into()],
                    )?;
                    Ok(())
                })?;
            }
            let Some(mode) = &self.subdivisionMode else {
                return Err(crate::numt_diagnostics::native_error(
                    env,
                    "java.lang.NullPointerException",
                    "java/lang/NullPointerException",
                    r#"Cannot invoke "picard.util.IntervalList.IntervalListScatterMode.make()" because "this.subdivisionMode" is null"#,
                    &[here("onTraversalStart", 145)],
                )?);
            };
            let scatterer = env
                .call_method(
                    mode,
                    "make",
                    "()Lpicard/util/IntervalList/IntervalListScatterer;",
                    &[],
                )?
                .l()?;
            let scattered = env
                .call_method(
                    scatterer,
                    "scatter",
                    "(Lhtsjdk/samtools/util/IntervalList;I)Ljava/util/List;",
                    &[(&input).into(), self.scatterCount.into()],
                )
                .at(env, here("onTraversalStart", 146))?
                .l()?;
            let final_groups = if self.dontMixContigs {
                Some(splitByContig(env, &scattered, dict)?)
            } else {
                None
            };
            let digits = env
                .call_static_method(
                    "java/lang/Math",
                    "log10",
                    "(D)D",
                    &[f64::from(self.scatterCount - 1).into()],
                )?
                .d()?
                .floor() as i32;
            let width = self.numDigits.max(digits.wrapping_add(1));
            let pattern = format!("%0{width}d");
            let size = env.call_method(&scattered, "size", "()I", &[])?.i()?;
            let count = final_groups.as_ref().map_or(size as usize, Vec::len);
            for n in 0..count {
                env.with_local_frame(14, |env| -> HtsResult<()> {
                    let row = if let Some(groups) = &final_groups {
                        env.new_local_ref(groups[n].as_obj())?
                    } else {
                        env.call_method(
                            &scattered,
                            "get",
                            "(I)Ljava/lang/Object;",
                            &[(n as i32).into()],
                        )?
                        .l()?
                    };
                    let b = env
                        .call_static_method(
                            "java/lang/Integer",
                            "valueOf",
                            "(I)Ljava/lang/Integer;",
                            &[(n as i32).into()],
                        )?
                        .l()?;
                    let number = logging_utils::format(env, &pattern, &[&b])?;
                    let filename = env.new_string(format!(
                        "{}{number}{}",
                        self.prefix.as_deref().unwrap_or("null"),
                        self.extension.as_deref().unwrap_or("null")
                    ))?;
                    let file = env.new_object(
                        "java/io/File",
                        "(Ljava/io/File;Ljava/lang/String;)V",
                        &[(&directory).into(), (&filename).into()],
                    )?;
                    env.call_method(row, "write", "(Ljava/io/File;)V", &[(&file).into()])
                        .map_err(|error| [
                                here("lambda$onTraversalStart$6", 163),
                                Site::java_base(
                                    "java.util.stream.Streams$RangeIntSpliterator",
                                    "forEachRemaining",
                                    "Streams.java",
                                    104,
                                ),
                                Site::java_base(
                                    "java.util.stream.IntPipeline$Head",
                                    "forEach",
                                    "IntPipeline.java",
                                    617,
                                ),
                                here("onTraversalStart", 163),
                        ].iter().fold(Failure::from(error), |e,site| site.propagates(env,e)))?;
                    Ok(())
                })?;
            }
            Ok(())
        }
    }
    pub(crate) fn validate_mode(env:&mut JNIEnv,name:&str)->HtsResult<()> {
        mode(env,name).map(|_| ())
    }
    fn execute(env:&mut JNIEnv,args:&[impl AsRef<std::ffi::OsStr>],conditional:&mut bool)->HtsResult<()> {
        use crate::variant_walker_base::writer_arguments::{self,field,required_field};
        let fields=&[
            field("scatter-count","scatter","Integer",false,Some("1"),None),
            field("min-contig-size","","Integer",false,Some("0"),None),
            field("subdivision-mode","mode","IntervalListScatterMode",false,Some("INTERVAL_SUBDIVISION"),None),
            required_field("output","O","File"),
            field("interval-file-prefix","","String",false,Some(""),None),
            field("extension","","String",false,Some(DEFAULT_EXTENSION),None),
            field("interval-file-num-digits","","Integer",false,Some("4"),None),
            field("dont-mix-contigs","","Boolean",false,Some("false"),None),
        ];
        writer_arguments::run_non_driving(env,args,conditional,"SplitIntervals",OWNER,fields,|env,ctx| {
            let opts=ctx.options;
            let selected=mode(env,ctx.parsed.one("subdivision-mode").unwrap_or("INTERVAL_SUBDIVISION"))?;
            let tool=SplitIntervals {
                scatterCount:ctx.parsed.integer(env,"scatter-count")?.unwrap_or(1),
                minContigSize:ctx.parsed.integer(env,"min-contig-size")?.unwrap_or(0),
                subdivisionMode:Some(env.new_global_ref(selected)?),
                prefix:Some(ctx.parsed.one("interval-file-prefix").unwrap_or("").to_owned()),
                extension:Some(ctx.parsed.one("extension").unwrap_or(DEFAULT_EXTENSION).to_owned()),
                numDigits:ctx.parsed.integer(env,"interval-file-num-digits")?.unwrap_or(4),
                dontMixContigs:ctx.parsed.boolean("dont-mix-contigs",false),
            };
            let master=ctx.master.as_ref().map(GlobalRef::as_obj);
            let reference=(!ctx.reference_dictionary.is_null()).then_some(ctx.reference_dictionary);
            let reads=ctx.reads.as_ref().map(|(d,_)|d.as_obj());
            let has_cram=ctx.reads.as_ref().is_some_and(|(_,cram)|*cram);
            let null=JObject::null();
            let dict=master.or(reference).or(reads).unwrap_or(&null);
                let user_intervals = if opts.intervals.intervalsSpecified() {
                    if dict.is_null() {
                        return Err(Failure(2, MISSING_DICTIONARY.into()));
                    }
                    Some(
                        opts.intervals
                            .getTraversalParameters(env, dict)?
                            .0
                            .as_slice(),
                    )
                } else {
                    None
                };

                if !opts.disable_validation {
                    if let Some(master) = master {
                        for (name, other) in [("reads", reads), ("reference", reference)] {
                            if let Some(other) = other {
                                gatk_tool::validateDictionaryObjects(
                                    env,
                                    "master sequence dictionary",
                                    master,
                                    name,
                                    other,
                                    has_cram,
                                )?;
                            }
                        }
                    }
                    if let (Some(reference), Some(reads)) = (reference, reads) {
                        gatk_tool::validateDictionaryObjects(
                            env,
                            "reference",
                            reference,
                            "reads",
                            reads,
                            has_cram,
                        )?;
                    }
                }

            logging_utils::log(env,OWNER,"info","Done initializing engine")?;
            tool.onTraversalStart(env,ctx.parsed.one("output"),dict,user_intervals)
                .map_err(|failure| if env.exception_check().unwrap_or(false) {trace::diagnostic(env, failure, &gatk_tool::variantWalkerCallers(false))} else {failure})?;
            let mut meter=ctx.progress;
            meter.start(env)?;
            tool.traverse();
            meter.stop(env)?;
            Ok(())
        })
    }
    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
        let mut conditional = true;
        match execute(env, args, &mut conditional) {
            Ok(()) => std::process::ExitCode::SUCCESS,
            Err(err) => {
                let mut failure = crate::reference_types::pending(env, err);
                let code = failure.0;
                let message = std::mem::take(&mut failure.1);
                let message = if code == 3 {
                    message
                        .strip_prefix("Java exception was thrown: ")
                        .map(str::to_owned)
                        .unwrap_or(message)
                } else {
                    message
                };
                failure.1 = message;
                crate::command_line_program::report(env, "SplitIntervals", failure, conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker_os;

#[cfg(feature = "htsjdk-jni")]
pub(crate) use native::validate_mode;
