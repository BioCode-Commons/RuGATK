//! Read and gather scattered VQSLOD tranches in the GATK 4.7.0.0 iteration order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    tranche::{doubleCompare, Tranche},
    truth_sensitivity_tranche::TruthSensitivityTranche,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};
#[cfg(feature = "jvm-free")]
#[path = "VQSLODTranche/native.rs"]
pub(crate) mod native;
use std::{cmp::Ordering, collections::BTreeMap};
#[derive(Clone, Copy, Debug)]
pub(crate) struct Lod(pub(crate) f64);
impl PartialEq for Lod {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}
impl Eq for Lod {}
impl Ord for Lod {
    fn cmp(&self, o: &Self) -> Ordering {
        doubleCompare(self.0, o.0)
    }
}
impl PartialOrd for Lod {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
pub(crate) fn mergeAndConvertTrancheGroup(rows: &[Tranche]) -> HtsResult<Tranche> {
    let mut merged = Tranche {
        minVQSLod: rows[0].minVQSLod,
        ..Default::default()
    };
    let (mut kt, mut kv, mut nt, mut nv) = (0.0, 0.0, 0.0, 0.0);
    for t in rows {
        if t.minVQSLod != merged.minVQSLod {
            return Err(Failure(3,"java.lang.IllegalStateException: Scattered tranches do not contain the same VQSLODs".into()));
        }
        merged.numKnown = merged.numKnown.wrapping_add(t.numKnown);
        let k = t.knownTiTv * t.numKnown as f64 / (1.0 + t.knownTiTv);
        kt += k;
        kv += t.numKnown as f64 - k;
        merged.numNovel = merged.numNovel.wrapping_add(t.numNovel);
        let n = t.novelTiTv * t.numNovel as f64 / (1.0 + t.novelTiTv);
        nt += n;
        nv += t.numNovel as f64 - n;
        merged.accessibleTruthSites = merged
            .accessibleTruthSites
            .wrapping_add(t.accessibleTruthSites);
        merged.callsAtTruthSites = merged.callsAtTruthSites.wrapping_add(t.callsAtTruthSites);
    }
    merged.knownTiTv = kt / kv;
    merged.novelTiTv = nt / nv;
    if merged.numKnown < 0 || merged.numNovel < 0 {
        merged.validate(Some(&format!("gathered{}", merged.minVQSLod)))?;
    }
    Ok(merged)
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn mergeAndConvertTranches(
    env: &mut JNIEnv,
    groups: &BTreeMap<Lod, Vec<Tranche>>,
    levels: &mut [f64],
) -> HtsResult<Vec<TruthSensitivityTranche>> {
    let no_element = |line| {
        Failure(3, "java.util.NoSuchElementException".into()).at_runtime(&[
            crate::java_stack_trace::Site::java_base(
                "java.util.ArrayList$Itr",
                "next",
                "ArrayList.java",
                970,
            ),
            mergeSite(line),
        ])
    };
    mergeAndConvertTranchesWith(groups, levels, no_element, |ts, row, line| {
        TruthSensitivityTranche::new(env, ts, row)
            .map_err(|e| e.at_runtime(&[mergeSite(line)]))
    })
}
fn mergeAndConvertTranchesWith(
    groups: &BTreeMap<Lod, Vec<Tranche>>,
    levels: &mut [f64],
    no_element: impl Fn(i32) -> Failure,
    mut make: impl FnMut(f64, &Tranche, i32) -> HtsResult<TruthSensitivityTranche>,
) -> HtsResult<Vec<TruthSensitivityTranche>> {
    let merged = groups
        .values()
        .rev()
        .map(|g| mergeAndConvertTrancheGroup(g))
        .collect::<HtsResult<Vec<_>>>()?;
    levels.sort_by(|a, b| doubleCompare(*a, *b));
    let mut levels = levels.iter();
    let mut target = *levels.next().ok_or_else(|| no_element(148))?;
    let mut rows = merged.iter().peekable();
    let mut current = rows.next().ok_or_else(|| no_element(152))?;
    let mut delta = 100.0;
    let mut result = Vec::new();
    while let Some(next) = rows.next() {
        let prev = current;
        current = next;
        let prev_delta = delta;
        delta = (target - current.getTruthSensitivity() * 100.0).abs();
        if delta > prev_delta {
            result.push(make(target, prev, 162)?);
            let Some(new_target) = levels.next() else {
                break;
            };
            target = *new_target;
            delta = (target - current.getTruthSensitivity() * 100.0).abs();
        }
        if rows.peek().is_none() {
            result.push(make(target, current, 172)?);
        }
    }
    Ok(result)
}
#[cfg(feature = "htsjdk-jni")]
fn mergeSite(line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.tools.walkers.vqsr.VQSLODTranche",
        "mergeAndConvertTranches",
        "VQSLODTranche.java",
        line,
    )
}
#[cfg(feature = "htsjdk-jni")]
fn readSite(line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.tools.walkers.vqsr.VQSLODTranche",
        "readTranches",
        "VQSLODTranche.java",
        line,
    )
}
#[cfg(feature = "htsjdk-jni")]
fn inputFailure(error: Failure, kind: &str, line: i32) -> Failure {
    inputFailureWithFrames(error, kind, line, &[])
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn inputFailureWithFrames(
    error: Failure,
    kind: &str,
    line: i32,
    src: &[crate::java_stack_trace::Site],
) -> Failure {
    use crate::java_stack_trace::Site;
    let cli = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
    let main = "org.broadinstitute.hellbender.Main";
    let mut sites = src.to_vec();
    sites.extend([
        readSite(line),
        Site::new(
            "org.broadinstitute.hellbender.tools.walkers.vqsr.GatherTranches",
            "doWork",
            "GatherTranches.java",
            67,
        ),
        Site::new(cli, "runTool", "CommandLineProgram.java", 150),
        Site::new(
            cli,
            "instanceMainPostParseArgs",
            "CommandLineProgram.java",
            203,
        ),
        Site::new(cli, "instanceMain", "CommandLineProgram.java", 222),
        Site::new(main, "runCommandLineProgram", "Main.java", 166),
        Site::new(main, "mainEntry", "Main.java", 209),
        Site::new(main, "main", "Main.java", 306),
    ]);
    error.with_java_trace(kind, &sites)
}
// The file's model is parsed by Mode.valueOf, independently of Barclay's --mode.
#[cfg(feature = "htsjdk-jni")]
fn validateModel(model: Option<&str>) -> HtsResult<()> {
    use crate::java_stack_trace::Site;
    use crate::variant_recalibrator_argument_collection::Mode;
    let (message, line) = match model {
        Some(name) if Mode::valueOf(name).is_some() => return Ok(()),
        None => ("java.lang.NullPointerException: Name is null".into(), 271),
        Some(name) => (
            format!("java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.tools.walkers.vqsr.VariantRecalibratorArgumentCollection.Mode.{name}"),
            273,
        ),
    };
    Err(Failure(3, message).at_runtime(&[
        Site::java_base("java.lang.Enum", "valueOf", "Enum.java", line),
        Site::new(
            "org.broadinstitute.hellbender.tools.walkers.vqsr.VariantRecalibratorArgumentCollection$Mode",
            "valueOf",
            "VariantRecalibratorArgumentCollection.java",
            13,
        ),
        readSite(123),
    ]))
}
#[cfg(feature = "htsjdk-jni")]
fn parseTranche(env: &mut JNIEnv, bindings: &crate::tranche::Bindings) -> HtsResult<Tranche> {
    use crate::tranche::{
        getOptionalDouble, getOptionalInteger, getOptionalLong, getRequiredDouble, getRequiredLong,
    };
    let row = Tranche {
        minVQSLod: getRequiredDouble(env, bindings, "minVQSLod", 116)?,
        numKnown: getOptionalLong(env, bindings, "numKnown", "-1", 117)?,
        knownTiTv: getOptionalDouble(env, bindings, "knownTiTv", "-1.0", 118)?,
        numNovel: getRequiredLong(env, bindings, "numNovel", 119)?,
        novelTiTv: getRequiredDouble(env, bindings, "novelTiTv", 120)?,
        accessibleTruthSites: getOptionalInteger(env, bindings, "accessibleTruthSites", "-1", 121)?,
        callsAtTruthSites: getOptionalInteger(env, bindings, "callsAtTruthSites", "-1", 122)?,
    };
    validateModel(bindings.get("model").copied())?;
    row.validate(bindings.get("filterName").copied())?;
    Ok(row)
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn readTranches(
    env: &mut JNIEnv,
    reader: &JObject,
    raw: &str,
) -> HtsResult<Vec<Tranche>> {
    let mut header: Option<Vec<String>> = None;
    let mut rows = Vec::new();
    let mut it = crate::x_read_lines::XReadLines::new(env, reader)
        .map_err(|e| readSite(87).propagates(env, e))?;
    while let Some(line) = it.next(env).map_err(|e| readSite(88).propagates(env, e))? {
        if line.starts_with('#') {
            if line.contains("Version") {
                // Java's default \\s includes vertical tab as well as ASCII whitespace.
                let words: Vec<_> = line
                    .split(|c: char| c.is_ascii_whitespace() || c == '\x0b')
                    .filter(|word| !word.is_empty())
                    .take(4)
                    .collect();
                let version = words.get(3).ok_or_else(|| {
                    readSite(94).native(Failure(3, format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index 3 out of bounds for length {}",
                        words.len()
                    )))
                })?;
                let txt = env.new_string(version)?;
                let v = env
                    .call_static_method(
                        "java/lang/Integer",
                        "parseInt",
                        "(Ljava/lang/String;)I",
                        &[(&txt).into()],
                    )
                    .map_err(|e| {
                        crate::java_stack_trace::diagnostic(env, e.into(), &[readSite(94)])
                    })?
                    .i()?;
                env.delete_local_ref(txt)?;
                if v != 6 {
                    return Err(inputFailure(Failure(2,format!("Bad input: The file  contains version {version} tranches, but VQSLOD tranche parsing requires version 6")),"org.broadinstitute.hellbender.exceptions.UserException$BadInput",95));
                }
            }
            continue;
        }
        let mut values: Vec<&str> = line.split(',').collect();
        while values.last() == Some(&"") {
            values.pop();
        }
        if let Some(h) = &header {
            if values.len() != h.len() {
                return Err(inputFailure(Failure(2,format!("File {raw} is malformed: Line had too few/many fields.  Header = {} vals {}. The line was: {line}",h.len(),values.len())),"org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",108));
            }
            let map = h.iter().map(String::as_str).zip(values).collect();
            rows.push(env.with_local_frame(16, |e| parseTranche(e, &map))?);
        } else {
            if values.len() != 11 {
                return Err(inputFailure(
                    Failure(
                        2,
                        format!(
                            "File {raw} is malformed: Expected 11 elements in header line {line}"
                        ),
                    ),
                    "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
                    104,
                ));
            }
            header = Some(values.into_iter().map(str::to_owned).collect());
        }
    }
    rows.sort_by_key(|t| t.callsAtTruthSites);
    Ok(rows)
}
