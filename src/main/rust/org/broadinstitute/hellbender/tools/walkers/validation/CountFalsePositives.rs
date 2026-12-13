//! Count PASS variants and report false-positive rates per megabase of target territory.
use std::process::ExitCode;

pub fn run_cli(args: &[String]) -> ExitCode {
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

#[cfg(feature = "htsjdk-jni")]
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
        driving_variant_file: &'a str,
        id: String,
        snp_false_positive_count: i64,
        indel_false_positive_count: i64,
    }

    impl VariantWalker for CountFalsePositives<'_> {
        fn onTraversalStart(&mut self, env: &mut JNIEnv, _header: &JObject) -> HtsResult<()> {
            let path = hts_path(env, self.driving_variant_file)?;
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

    fn required(name: &str) -> Failure {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    }

    fn execute(env: &mut JNIEnv, args: &[String]) -> HtsResult<()> {
        let mut input = None;
        let mut output = None;
        let mut reference = None;
        let mut disable_validation = None;
        let mut intervals = IntervalArgumentCollection::default();
        let mut tokens = args.iter().map(String::as_str).peekable();
        while let Some(arg) = tokens.next() {
            let key = arg;
            if key.starts_with('-') && key.contains('=') {
                let name = key
                    .strip_prefix("--")
                    .or_else(|| key.strip_prefix('-'))
                    .unwrap_or(key);
                return Err(Failure(
                    1,
                    format!("Can't parse option name containing an embedded '=' ({name})"),
                ));
            }
            if key == "--disable-sequence-dictionary-validation" && disable_validation.is_none() {
                let word = tokens
                    .next_if(|v| v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("false"));
                disable_validation = Some(match word {
                    None => true,
                    Some(word) if word.eq_ignore_ascii_case("true") => true,
                    Some(word) if word.eq_ignore_ascii_case("false") => false,
                    Some(word) => return Err(Failure(1, format!("Invalid {key} value: {word}"))),
                });
                continue;
            }
            let val = tokens
                .next()
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Failure(1, format!("{key} requires a value")))?;
            let bad = || Failure(1, format!("Invalid {key} value: {val}"));
            match key {
                "-V" | "--variant" if input.is_none() => input = Some(val),
                "-O" | "--output" if output.is_none() => output = Some(val),
                "-R" | "--reference" if reference.is_none() => reference = Some(val),
                "-L" | "--intervals" => intervals.intervalStrings.push(val.to_owned()),
                "-XL" | "--exclude-intervals" => {
                    intervals.excludeIntervalStrings.push(val.to_owned())
                }
                "-ip" | "--interval-padding" if intervals.intervalPadding.is_none() => {
                    intervals.intervalPadding = Some(val.parse().map_err(|_| bad())?)
                }
                "-ixp" | "--interval-exclusion-padding"
                    if intervals.intervalExclusionPadding.is_none() =>
                {
                    intervals.intervalExclusionPadding = Some(val.parse().map_err(|_| bad())?)
                }
                "-isr" | "--interval-set-rule" if intervals.intervalSetRule.is_none() => {
                    intervals.intervalSetRule = Some(val.parse().map_err(|_| bad())?)
                }
                "-imr" | "--interval-merging-rule" if intervals.intervalMergingRule.is_none() => {
                    intervals.intervalMergingRule = Some(val.parse().map_err(|_| bad())?)
                }
                _ => {
                    return Err(Failure(
                        1,
                        format!("Unsupported or duplicate argument {key}"),
                    ))
                }
            }
        }
        let output = output.ok_or_else(|| required("output"))?;
        let input = input.ok_or_else(|| required("variant"))?;
        if intervals.intervalStrings.is_empty() {
            return Err(required("intervals"));
        }
        let run = |env: &mut JNIEnv, dict: &JObject| {
            let mut tool = CountFalsePositives {
                driving_variant_file: input,
                id: String::new(),
                snp_false_positive_count: 0,
                indel_false_positive_count: 0,
            };
            feature_data_source::iterator_with_reference(
                env,
                input,
                &intervals,
                &mut tool,
                dict,
                disable_validation.unwrap_or(false),
            )?;
            tool.onTraversalSuccess(env, &intervals, dict, output)
        };
        if let Some(reference) = reference {
            with_reference(env, reference, |env, reader| {
                let dict = dictionary(env, reader)?;
                run(env, &dict)
            })
        } else {
            run(env, &JObject::null())
        }
    }

    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        match execute(env, args).map_err(|e| pending(env, e)) {
            Ok(()) => ExitCode::SUCCESS,
            Err(Failure(code, message)) => {
                if code == 1 || code == 2 {
                    eprintln!("A USER ERROR has occurred: {message}");
                } else {
                    eprintln!("{message}");
                }
                ExitCode::from(code)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker;
