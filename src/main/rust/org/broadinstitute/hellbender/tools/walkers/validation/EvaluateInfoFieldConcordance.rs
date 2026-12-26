//! GATK 4.7.0.0 EvaluateInfoFieldConcordance.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::{AbstractConcordanceWalker, TruthVersusEval},
    concordance_state::ConcordanceState::TRUE_POSITIVE,
    failure::{Failure, HtsResult},
    info_concordance_record::InfoConcordanceRecord,
    variant_walker::native::{
        arguments, cursor, intervals, open, overlaps_previous, report, set_once, user,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        VariantAttribute as Value, VariantContext, VariantContextComparator, VariantType,
    },
    vcf::{
        VCFHeader,
        VCFStreamRecord::{self, Parsed},
    },
};
use rupicard_jdk::java::lang::{double, j_str::JStr, math};
use std::{ffi::OsStr, path::Path, process::ExitCode};

#[derive(Default)]
struct Differences {
    count: i32,
    sumDelta: f64,
    sumDeltaSquared: f64,
}

impl Differences {
    fn accumulate(&mut self, deltaSquared: f64) {
        self.sumDelta += math::sqrt(deltaSquared);
        self.sumDeltaSquared += deltaSquared;
    }

    fn summary(&self) -> (f64, f64) {
        let count = f64::from(self.count);
        // Preserve Java order, including 0/0 and cancellation for nearly
        // constant deltas. An absent attribute still counts in the divisor.
        let mean = self.sumDelta / count;
        let variance = (self.sumDeltaSquared - self.sumDelta * self.sumDelta / count) / count;
        (mean, math::sqrt(variance))
    }
}

struct EvaluateInfoFieldConcordance<'a> {
    evalVariantsFile: &'a str,
    truthVariantsFile: &'a str,
    evalInfoKey: &'a str,
    truthInfoKey: &'a str,
    epsilon: f64,
    warnBigDifferences: bool,
    info: bool,
    snp: Differences,
    indel: Differences,
}

impl AbstractConcordanceWalker for EvaluateInfoFieldConcordance<'_> {
    fn onTraversalStart(
        &mut self,
        truthHeader: &VCFHeader,
        evalHeader: &VCFHeader,
    ) -> HtsResult<()> {
        if evalHeader.getInfoHeaderLine(self.evalInfoKey).is_none() {
            return Err(user(format!(
                "Missing key:{} in Eval VCF:{}",
                self.evalInfoKey, self.evalVariantsFile
            )));
        }
        if truthHeader.getInfoHeaderLine(self.truthInfoKey).is_none() {
            return Err(user(format!(
                "Missing key:{} in Truth VCF:{}",
                self.truthInfoKey, self.truthVariantsFile
            )));
        }
        Ok(())
    }

    fn makeTruthVariantFilter(record: &VCFStreamRecord) -> bool {
        matches!(record, Parsed(vc) if !vc.isFiltered() && !vc.isSymbolicOrSV())
    }

    fn makeEvalVariantFilter(record: &VCFStreamRecord) -> bool {
        Self::makeTruthVariantFilter(record)
    }

    fn areVariantsAtSameLocusConcordant(
        truth: &VCFStreamRecord,
        eval: &VCFStreamRecord,
    ) -> HtsResult<bool> {
        let (Parsed(truth), Parsed(eval)) = (truth, eval) else {
            return Ok(false);
        };
        // Unlike Concordance, this walker reads ALT[0] unconditionally.
        let alt = truth
            .getAlternateAllele(0)
            .map_err(|e| internal(format!("{}: {e}", e.className())))?;
        Ok(truth.getReference() == eval.getReference() && eval.getAlternateAlleles().contains(alt))
    }

    fn apply(&mut self, event: TruthVersusEval<'_>) -> HtsResult<()> {
        if event.state == TRUE_POSITIVE {
            let (Some(Parsed(eval)), Some(Parsed(truth))) = (event.eval, event.truth) else {
                return Err(Failure(3, "Missing true-positive variant".to_owned()));
            };
            if eval.isSNP() {
                self.snp.count = self.snp.count.wrapping_add(1);
            } else if eval.isIndel() {
                self.indel.count = self.indel.count.wrapping_add(1);
            }
            self.infoDifference(eval, truth)?;
        }
        Ok(())
    }
}

impl EvaluateInfoFieldConcordance<'_> {
    // For the documented comparison of two keys in one file, both input
    // iterators have the same filter and see the same records in the same
    // order. Every accepted ALT is therefore paired with itself, including
    // duplicate positions. Avoid opening and decoding a second copy.
    fn compareKeysInOneFile(&mut self, specs: &[&str]) -> HtsResult<()> {
        let mut reader = open(self.evalVariantsFile, !specs.is_empty())?;
        let header = reader.getHeader();
        let dictionary = header
            .getSequenceDictionary()
            .map_err(user)?
            .ok_or_else(|| user("Truth variants have no sequence dictionary"))?;
        VariantContextComparator::fromDictionary(&dictionary).map_err(user)?;
        let ranges = intervals(header, specs)?;
        self.onTraversalStart(header, header)?;
        let mut previous = None;
        for i in 0..ranges.len().max(1) {
            for row in cursor(&mut reader, ranges.get(i))? {
                let record = row.map_err(user)?;
                if overlaps_previous(previous, &record) || !Self::makeTruthVariantFilter(&record) {
                    continue;
                }
                if let Parsed(vc) = &record {
                    // Java's same-locus predicate accesses alternate allele
                    // zero even for a monomorphic input record.
                    vc.getAlternateAllele(0)
                        .map_err(|e| internal(format!("{}: {e}", e.className())))?;
                }
                self.apply(TruthVersusEval {
                    truth: Some(&record),
                    eval: Some(&record),
                    state: TRUE_POSITIVE,
                })?;
            }
            previous = ranges.get(i);
        }
        reader.close().map_err(user)
    }

    fn infoDifference(&mut self, eval: &VariantContext, truth: &VariantContext) -> HtsResult<()> {
        let (Some(x), Some(y)) = (
            eval.getAttribute(self.evalInfoKey),
            truth.getAttribute(self.truthInfoKey),
        ) else {
            return Ok(());
        };
        let evalVal = asDouble(x)?;
        let truthVal = asDouble(y)?;
        let delta = evalVal - truthVal;
        let deltaSquared = delta * delta;
        if eval.isSNP() {
            self.snp.accumulate(deltaSquared);
        } else if eval.isIndel() {
            self.indel.accumulate(deltaSquared);
        }
        if self.warnBigDifferences && delta.abs() > self.epsilon {
            let alleles = eval
                .getAlleles()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ");
            const WARN: &str = "WARN  EvaluateInfoFieldConcordance - ";
            eprintln!(
                "{WARN}Difference ({}) greater than epsilon ({}) at {}:{} [{alleles}]:",
                fixed(delta),
                fixed(self.epsilon),
                eval.getContig(),
                eval.getStart()
            );
            eprintln!("{WARN}\t\tTruth info: {}", attributes(truth));
            eprintln!("{WARN}\t\tEval info: {}", attributes(eval));
        }
        Ok(())
    }

    fn onTraversalSuccess(&self, summary: &str) -> HtsResult<&'static str> {
        let mut writer = InfoConcordanceRecord::getWriter(Path::new(summary))?;
        for (kind, values) in [
            (VariantType::SNP, &self.snp),
            (VariantType::INDEL, &self.indel),
        ] {
            let (mean, std) = values.summary();
            if self.info {
                eprintln!("INFO  EvaluateInfoFieldConcordance - {kind} average delta {} and standard deviation: {}",
                    fixed(mean), fixed(std));
            }
            let row =
                InfoConcordanceRecord::new(kind, self.evalInfoKey, self.truthInfoKey, mean, std);
            writer.writeRecord(&row).map_err(|_| {
                user("Encountered an IO exception writing the concordance summary table")
            })?;
        }
        Ok("SUCCESS")
    }
}

#[track_caller]
fn internal(error: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("{error}\nRust source: {}", std::panic::Location::caller()),
    )
}

// The original casts to String before calling Double.valueOf, so a BCF
// numeric attribute or a multi-valued INFO must not silently coerce.
fn asDouble(value: &Value) -> HtsResult<f64> {
    let class = match value {
        Value::String(text) => return double::valueOf(&JStr::from(text.as_str())).map_err(|e| internal(e)),
        Value::Missing => return double::valueOf(&JStr::from(".")).map_err(|e| internal(e)),
        Value::Integer(_) => "java.lang.Integer",
        Value::Long(_) => "java.lang.Long",
        Value::Double(_) => "java.lang.Double",
        Value::Float(_) => "java.lang.Float",
        Value::Boolean(_) => "java.lang.Boolean",
        Value::Character(_) => "java.lang.Character",
        Value::Null => return Err(internal("java.lang.NullPointerException: Cannot invoke \"String.trim()\" because \"in\" is null")),
        _ => "java.util.ArrayList",
    };
    Err(internal(format!("java.lang.ClassCastException: class {class} cannot be cast to class java.lang.String ({class} and java.lang.String are in module java.base of loader 'bootstrap')")))
}

fn attributes(vc: &VariantContext) -> String {
    let fields = vc
        .attributeKeysInIterationOrder()
        .iter()
        .filter_map(|key| vc.getAttribute(key).map(|value| format!("{key}={value}")))
        .collect::<Vec<_>>();
    format!("{{{}}}", fields.join(", "))
}

// Only diagnostic messages use Java Formatter's %f. TSV data always uses
// the full Double.toString representation with no decimal rounding.
fn fixed(number: f64) -> String {
    let text = double::toString(number);
    if !number.is_finite() {
        return text;
    }
    let value = text.trim_start_matches('-');
    let (mantissa, exponent) = value
        .split_once('E')
        .map(|(m, e)| (m, e.parse::<i32>().unwrap_or(0)))
        .unwrap_or((value, 0));
    let decimal = mantissa.find('.').unwrap_or(mantissa.len()) as i32 + exponent;
    let mut digits: Vec<_> = mantissa.bytes().filter(|b| *b != b'.').collect();
    if decimal < 1 {
        digits.splice(..0, std::iter::repeat_n(b'0', (1 - decimal) as usize));
    }
    let precision = decimal.max(1) as usize + 6;
    let round = digits.get(precision).is_some_and(|b| *b >= b'5');
    digits.resize(precision, b'0');
    if round {
        let mut i = digits.len();
        while i > 0 && digits[i - 1] == b'9' {
            digits[i - 1] = b'0';
            i -= 1;
        }
        if i == 0 {
            digits.insert(0, b'1');
        } else {
            digits[i - 1] += 1;
        }
    }
    digits.insert(digits.len() - 6, b'.');
    if number.is_sign_negative() {
        digits.insert(0, b'-');
    }
    String::from_utf8(digits).expect("decimal digits")
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut truth, mut eval, mut summary) = (None, None, None);
    let (mut evalKey, mut truthKey, mut warn, mut epsilon) = (None, None, None, None);
    let mut verbosity = "INFO";
    let mut expanded = Vec::with_capacity(args.len());
    for (index, token) in args.iter().enumerate() {
        let arg = token.as_ref().to_str().ok_or("Invalid UTF-8 argument")?;
        let next = args.get(index + 1).and_then(|s| s.as_ref().to_str());
        if let Some(level) = arg.strip_prefix("--verbosity=") {
            verbosity = level;
        } else if arg.trim_start_matches('-') == "verbosity" {
            verbosity = next.unwrap_or("");
        }
        expanded.push(arg);
        if matches!(
            arg.trim_start_matches('-'),
            "warn-big-differences" | "QUIET"
        ) && arg.starts_with('-')
            && next.is_none_or(|v| v.starts_with('-'))
        {
            expanded.push("true");
        }
    }
    let once = |name: &str| {
        Failure(1, format!("Illegal argument value: Argument '{name}/{name}' cannot be specified more than once."))
    };
    let intervals = arguments(&expanded, |name, value| match name {
        "truth" => set_once(&mut truth, name, value),
        "eval" | "evaluation" => set_once(&mut eval, name, value),
        "S" | "summary" => set_once(&mut summary, name, value),
        "eval-info-key" => set_once(&mut evalKey, name, value).map_err(|_| once(name)),
        "truth-info-key" => set_once(&mut truthKey, name, value).map_err(|_| once(name)),
        "warn-big-differences" => set_once(&mut warn, name, value).map_err(|_| once(name)),
        "epsilon" => set_once(&mut epsilon, name, value).map_err(|_| once(name)),
        _ => Err(Failure(1, format!("{name} is not a recognized option"))),
    })?;
    let required = |name: &str| {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    };
    let summary = summary.ok_or_else(|| required("summary"))?;
    let evalKey = evalKey.ok_or_else(|| required("eval-info-key"))?;
    let truthKey = truthKey.ok_or_else(|| required("truth-info-key"))?;
    let truth = truth.ok_or_else(|| required("truth"))?;
    let eval = eval.ok_or_else(|| required("evaluation"))?;
    let epsilon = match epsilon {
        Some(x) => double::valueOf(&JStr::from(x)).map_err(|_| Failure(1,
            format!("Argument epsilon has a bad value: {x}. Failure constructing 'Double' from the string '{x}'.")))?,
        None => 0.1,
    };
    let raw_warn = warn.unwrap_or("false");
    let warn = raw_warn.to_ascii_lowercase().parse::<bool>()
        .map_err(|_| Failure(1, format!("Illegal argument value: Positional arguments were provided ',{raw_warn}}}' but no positional argument is defined for this tool.")))?;
    let mut tool = EvaluateInfoFieldConcordance {
        evalVariantsFile: eval,
        truthVariantsFile: truth,
        evalInfoKey: evalKey,
        truthInfoKey: truthKey,
        epsilon,
        warnBigDifferences: warn && verbosity != "ERROR",
        info: matches!(verbosity, "DEBUG" | "INFO"),
        snp: Differences::default(),
        indel: Differences::default(),
    };
    if truth == eval && Path::new(truth).is_file() {
        tool.compareKeysInOneFile(&intervals)?;
    } else {
        tool.traverse(truth, eval, &intervals)?;
    }
    let result = tool.onTraversalSuccess(summary)?;
    println!("Tool returned:\n{result}");
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
