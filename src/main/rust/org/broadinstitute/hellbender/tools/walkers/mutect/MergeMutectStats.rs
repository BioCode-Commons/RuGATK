//! Merge statistics from scattered Mutect2 calls.
#![allow(non_snake_case)]
use crate::mutect_stats::MutectStats;
use crate::{
    command_line_program::{
        self as program,
        file_collection::{file, FileCollectionProgram, Options},
        Argument, Cardinality,
    },
    java_stack_trace::Site,
    reference_types::{text, Failure, HtsResult},
};
use jni::JNIEnv;
use std::process::ExitCode;
const TOOL: &str = "MergeMutectStats";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.mutect.MergeMutectStats";
const FIELDS: &[Argument] = &[
    Argument {
        name: "stats",
        short: "",
        kind: "File",
        cardinality: Cardinality::ReadFilter(program::ReadFilterField {
            owner: None,
            member: "stats",
            default_value: "[]",
            collection: true,
            primitive: false,
            optional: false,
            expand: true,
            advanced: false,
            mutex: &[],
            allowed: &[],
        }),
        doc: "Stats from Mutect2 scatters of a single tumor or tumor-normal pair",
    },
    Argument {
        name: "output",
        short: "O",
        kind: "File",
        cardinality: Cardinality::Required,
        doc: "Output stats",
    },
    program::GATK_CONFIG_FILE,
    program::VERBOSITY,
    program::NIO_PROJECT_FOR_REQUESTER_PAYS,
    program::NIO_MAX_REOPENS,
    program::QUIET,
    program::tmpDir,
    program::useJdkDeflater,
    program::useJdkInflater,
];
const PROGRAM: FileCollectionProgram = FileCollectionProgram {
    tool: TOOL,
    owner: OWNER,
    fields: FIELDS,
    doWork,
};

pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    PROGRAM.run_os(args)
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> ExitCode {
    PROGRAM.run_worker_os(env, args)
}

fn doWork(env: &mut JNIEnv, options: &Options) -> HtsResult<&'static str> {
    let stats = env.new_object("java/util/LinkedHashSet", "(I)V", &[0.into()])?;
    for path in &options.input {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let input = file(env, path)?;
            env.call_method(&stats, "add", "(Ljava/lang/Object;)Z", &[(&input).into()])?;
            Ok(())
        })?;
    }
    // Keep the original JDK HashMap's key iteration order, including the first unknown statistic on error.
    let scatteredStats = env.new_object("java/util/HashMap", "()V", &[])?;
    let mut values = std::collections::HashMap::<String, Vec<f64>>::new();
    let input = env
        .call_method(&stats, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&input, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let input = env
                .call_method(&input, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            for record in MutectStats::readFromFile(env, &input).map_err(scatteredReadFailure)? {
                let name = record
                    .getStatistic()
                    .expect("TableReader returns a column string");
                let values = match values.entry(name.to_owned()) {
                    std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        env.with_local_frame(8, |env| -> HtsResult<()> {
                            let key = env.new_string(name)?;
                            env.call_method(
                                &scatteredStats,
                                "put",
                                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&key).into(), (&key).into()],
                            )?;
                            Ok(())
                        })?;
                        entry.insert(Vec::new())
                    }
                };
                values.push(record.getValue());
            }
            Ok(())
        })?;
    }
    let keys = env
        .call_method(&scatteredStats, "keySet", "()Ljava/util/Set;", &[])?
        .l()?;
    let it = env
        .call_method(keys, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let mut aggregated = Vec::new();
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        aggregated.push(env.with_local_frame(12, |env| -> HtsResult<MutectStats> {
            let key = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let name = text(env, &key, "toString")?;
            if name != "callable" {
                return Err(unsupportedStatistic(&name));
            }
            let fields = &values[&name];
            let array = env.new_double_array(fields.len() as i32)?;
            env.set_double_array_region(&array, 0, fields)?;
            let stream = env
                .call_static_method(
                    "java/util/Arrays",
                    "stream",
                    "([D)Ljava/util/stream/DoubleStream;",
                    &[(&array).into()],
                )?
                .l()?;
            let sum = env.call_method(stream, "sum", "()D", &[])?.d()?;
            Ok(MutectStats::new(Some(name), sum))
        })?);
    }
    let output = file(env, options.output.as_deref().expect("required output"))?;
    MutectStats::writeToFile(env, &aggregated, &output)
        .map_err(|e| crate::record_table::at(e, &[site("doWork", 55)]))?;
    Ok("SUCCESS")
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "MergeMutectStats.java", line)
}

fn scatteredReadFailure(error: Failure) -> Failure {
    crate::record_table::at(
        error,
        &[
            site("lambda$doWork$2", 36),
            Site::java_base(
                "java.util.stream.ReferencePipeline$7$1",
                "accept",
                "ReferencePipeline.java",
                273,
            ),
            Site::java_base(
                "java.util.Iterator",
                "forEachRemaining",
                "Iterator.java",
                133,
            ),
            Site::java_base(
                "java.util.Spliterators$IteratorSpliterator",
                "forEachRemaining",
                "Spliterators.java",
                1845,
            ),
            Site::java_base(
                "java.util.stream.AbstractPipeline",
                "copyInto",
                "AbstractPipeline.java",
                509,
            ),
            Site::java_base(
                "java.util.stream.AbstractPipeline",
                "wrapAndCopyInto",
                "AbstractPipeline.java",
                499,
            ),
            Site::java_base(
                "java.util.stream.ForEachOps$ForEachOp",
                "evaluateSequential",
                "ForEachOps.java",
                150,
            ),
            Site::java_base(
                "java.util.stream.ForEachOps$ForEachOp$OfRef",
                "evaluateSequential",
                "ForEachOps.java",
                173,
            ),
            Site::java_base(
                "java.util.stream.AbstractPipeline",
                "evaluate",
                "AbstractPipeline.java",
                234,
            ),
            Site::java_base(
                "java.util.stream.ReferencePipeline",
                "forEach",
                "ReferencePipeline.java",
                596,
            ),
            site("doWork", 36),
        ],
    )
}

fn unsupportedStatistic(name: &str) -> Failure {
    let err = Failure(
        3,
        format!("java.lang.IllegalStateException: aggregations list missing key {name}"),
    );
    err.at_runtime(&[
        Site::new(
            "org.broadinstitute.hellbender.utils.Utils",
            "validate",
            "Utils.java",
            823,
        ),
        site("lambda$doWork$5", 50),
        Site::java_base(
            "java.util.stream.ReferencePipeline$3$1",
            "accept",
            "ReferencePipeline.java",
            197,
        ),
        Site::java_base(
            "java.util.HashMap$EntrySpliterator",
            "forEachRemaining",
            "HashMap.java",
            1850,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "copyInto",
            "AbstractPipeline.java",
            509,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "wrapAndCopyInto",
            "AbstractPipeline.java",
            499,
        ),
        Site::java_base(
            "java.util.stream.ReduceOps$ReduceOp",
            "evaluateSequential",
            "ReduceOps.java",
            921,
        ),
        Site::java_base(
            "java.util.stream.AbstractPipeline",
            "evaluate",
            "AbstractPipeline.java",
            234,
        ),
        Site::java_base(
            "java.util.stream.ReferencePipeline",
            "collect",
            "ReferencePipeline.java",
            682,
        ),
        site("doWork", 53),
    ])
}
