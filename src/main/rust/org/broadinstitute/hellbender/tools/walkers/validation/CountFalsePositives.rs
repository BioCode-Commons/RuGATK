//! Count PASS variants and report false-positive rates per megabase of target territory.
use std::process::ExitCode;

pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "CountFalsePositives/native.rs"]
mod jvm_free;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
pub use jvm_free::run_cli_os;

#[cfg(any(feature = "htsjdk-jni", not(feature = "native-genotypes")))]
pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut cmd| {
        cmd.arg("CountFalsePositives")
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(status.code().and_then(|n| n.try_into().ok()).unwrap_or(1)),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "native-genotypes")]
#[path = "FalsePositiveRecord.rs"]
mod false_positive_record;

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod native {
    use super::false_positive_record::FalsePositiveRecord;
    use crate::{
        data_line::DataLine,
        feature_data_source,
        genome_loc_sorted_set::coveredSize,
        interval_argument_collection::IntervalArgumentCollection,
        reference_file_source::with_reference,
        reference_types::{dictionary, hts_path, nio, pending, text, Failure, HtsResult},
        simple_interval::SimpleInterval,
        table_writer::TableWriter,
        variant_walker::VariantWalker,
    };
    use jni::{objects::JObject, JNIEnv};
    use std::process::ExitCode;

    const COLUMNS: [&str; 6] = [
        "id",
        "snp",
        "indel",
        "snp_FPR",
        "indel_FPR",
        "target_territory",
    ];

    struct CountFalsePositives<'a> {
        reference: Option<&'a str>,
        driving_variant_file: &'a str,
        id: String,
        snp_false_positive_count: i64,
        indel_false_positive_count: i64,
    }

    impl VariantWalker for CountFalsePositives<'_> {
        fn genomicsDBOptions(&self) -> Option<feature_data_source::GenomicsDBOptions<'_>> {
            Some(feature_data_source::GenomicsDBOptions {
                reference: self.reference,
                ..Default::default()
            })
        }

        fn onTraversalStart(&mut self, env: &mut JNIEnv, _header: &JObject) -> HtsResult<()> {
            // getBaseName uses the URI itself and does not require a local file system.
            let raw = env.new_string(self.driving_variant_file)?;
            let path = env.new_object("htsjdk/io/HtsPath", "(Ljava/lang/String;)V", &[(&raw).into()])?;
            let base = env
                .call_method(path, "getBaseName", "()Ljava/util/Optional;", &[])?
                .l()?;
            let id = env
                .call_method(base, "get", "()Ljava/lang/Object;", &[])?
                .l()?;
            self.id = text(env, &id, "toString")?;
            Ok(())
        }

        fn apply(
            &mut self,
            env: &mut JNIEnv,
            variant: &JObject,
            _location: &SimpleInterval,
        ) -> HtsResult<()> {
            if !env.call_method(variant, "isFiltered", "()Z", &[])?.z()? {
                if env.call_method(variant, "isIndel", "()Z", &[])?.z()? {
                    self.indel_false_positive_count =
                        self.indel_false_positive_count.wrapping_add(1);
                } else {
                    self.snp_false_positive_count = self.snp_false_positive_count.wrapping_add(1);
                }
            }
            Ok(())
        }
    }

    fn composeLine(
        env: &mut JNIEnv,
        line: &mut DataLine,
        row: &FalsePositiveRecord,
    ) -> HtsResult<()> {
        line.set("id", row.getId().to_owned())?;
        line.set_long("snp", row.getSnpFalsePositives())?;
        line.set_long("indel", row.getIndelFalsePositives())?;
        line.set_double(env, "snp_FPR", row.getSnpFalsePositiveRate())?;
        line.set_double(env, "indel_FPR", row.getIndelFalsePositiveRate())?;
        line.set_long("target_territory", row.getTargetTerritory())
    }

    // GATK translates only IOExceptions thrown by opening, writing or closing the table.
    fn table_error(env: &mut JNIEnv, error: Failure, output: &str) -> Failure {
        if env.exception_check().unwrap_or(false) {
            if let Ok(thrown) = env.exception_occurred() {
                if env.exception_clear().is_ok() {
                    if env
                        .is_instance_of(&thrown, "java/io/IOException")
                        .unwrap_or(false)
                    {
                        return Failure(
                            2,
                            format!("Encountered an IO exception while opening {output}"),
                        );
                    }
                    let _ = env.throw(thrown);
                }
            }
        }
        pending(env, error)
    }

    impl CountFalsePositives<'_> {
        fn onTraversalSuccess(
            self,
            env: &mut JNIEnv,
            intervals: &IntervalArgumentCollection,
            reference_dict: &JObject,
            output: &str,
        ) -> HtsResult<()> {
            // The interval collection caches the parsed traversal parameters just as in GATK.
            let target = coveredSize(&intervals.getTraversalParameters(env, reference_dict)?.0);
            let row = FalsePositiveRecord::new(
                self.id,
                self.snp_false_positive_count,
                self.indel_false_positive_count,
                target,
            );
            let hts = hts_path(env, output)?;
            let path = nio(env, &hts)?;
            let mut writer =
                TableWriter::new(env, &path).map_err(|e| table_error(env, e, output))?;
            let written = writer
                .writeRecord(env, &COLUMNS, |env, line| composeLine(env, line, &row))
                .map_err(|e| table_error(env, e, output));
            let closed = writer
                .close(env, &COLUMNS)
                .map_err(|e| table_error(env, e, output));
            written.and(closed)?;
            println!("Tool returned:\nSUCCESS");
            Ok(())
        }
    }

    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        include_conditional: &mut bool,
    ) -> HtsResult<()> {
        let Some(options) = crate::variant_walker::arguments::parse(
            env,
            "CountFalsePositives",
            args,
            true,
            include_conditional,
        )?
        else {
            return Ok(());
        };
        crate::command_line_program::warnOnToolStatus(
            env,
            "org.broadinstitute.hellbender.tools.walkers.validation.CountFalsePositives",
            "CountFalsePositives",
            crate::command_line_program::ToolStatus::Beta,
        )?;
        let run = |env: &mut JNIEnv, dict: &JObject| {
            let input = options.input()?;
            let mut tool = CountFalsePositives {
                reference: options.reference.as_deref(),
                driving_variant_file: input.getFeaturePath(),
                id: String::new(),
                snp_false_positive_count: 0,
                indel_false_positive_count: 0,
            };
            feature_data_source::iterator_with_reference(
                env,
                input,
                &options.intervals,
                &mut tool,
                dict,
                options.disable_validation,
            )?;
            let output = options.output.as_deref().ok_or_else(|| Failure(3, r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.outputFile" is null"#.into()))?;
            tool.onTraversalSuccess(env, &options.intervals, dict, output)
        };
        if let Some(reference) = options.reference.as_deref() {
            with_reference(env, reference, |env, reader| {
                let dict = dictionary(env, reader)?;
                run(env, &dict)
            })
        } else {
            run(env, &JObject::null())
        }
    }
    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        run_worker_os(env, args)
    }

    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut include_conditional = true;
        match execute(env, args, &mut include_conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => crate::command_line_program::report(
                env,
                "CountFalsePositives",
                err,
                include_conditional,
            ),
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::{run_worker, run_worker_os};
