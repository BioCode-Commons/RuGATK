//! Allele-biased removal of informative reads for contamination filtering.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, math_utils, reference_types::HtsResult};
use jni::{objects::GlobalRef, JNIEnv};

fn scoreAlleleCounts(counts: &[i32]) -> i32 {
    if counts.len() < 2 {
        return 0;
    }
    let mut sorted = counts.to_vec();
    sorted.sort_unstable();
    let max = sorted[sorted.len() - 1];
    let next = sorted[sorted.len() - 2];
    let rest = (math_utils::sum_ints(&sorted) as i32)
        .wrapping_sub(max)
        .wrapping_sub(next);
    max.wrapping_sub(next)
        .wrapping_add(rest)
        .min(next.wrapping_add(rest).wrapping_abs())
}

/// Enumerate pairs in allele order. Only a strictly lower score replaces the
/// best target, and an odd budget loses one read when split across two bins.
pub fn targetAlleleCounts(alleleCounts: &[i32], numReadsToRemove: i32) -> Vec<i32> {
    let mut bestScore = scoreAlleleCounts(alleleCounts);
    let mut best = alleleCounts.to_vec();
    let half = numReadsToRemove / 2;
    let mut candidate = best.clone();
    for i in 0..alleleCounts.len() {
        for j in i..alleleCounts.len() {
            candidate.copy_from_slice(alleleCounts);
            if i == j {
                candidate[i] = candidate[i].wrapping_sub(numReadsToRemove).max(0);
            } else {
                candidate[i] = candidate[i].wrapping_sub(half).max(0);
                candidate[j] = candidate[j].wrapping_sub(half).max(0);
            }
            let score = scoreAlleleCounts(&candidate);
            if score < bestScore {
                bestScore = score;
                best.copy_from_slice(&candidate);
            }
        }
    }
    best
}

/// Parallel slices represent the LinkedHashMap in allele-list order.
pub(crate) fn selectAlleleBiasedEvidence(
    env: &mut JNIEnv,
    alleles: &[GlobalRef],
    groups: &[Vec<usize>],
    contaminationFraction: f64,
) -> HtsResult<Vec<usize>> {
    let total = groups
        .iter()
        .fold(0i32, |n, g| n.wrapping_add(g.len() as i32));
    let budget = (f64::from(total) * contaminationFraction) as i32;
    // NO_CALL contributes to the budget but is removed before scoring.
    let noCall = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "NO_CALL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let noCall = env.auto_local(noCall);
    let mut included = Vec::with_capacity(groups.len());
    for (allele, group) in alleles.iter().zip(groups) {
        if !invoke!(
            env,
            &*noCall,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[allele.as_obj().into()]
        )?
        .z()?
        {
            included.push(group);
        }
    }
    let counts: Vec<_> = included.iter().map(|g| g.len() as i32).collect();
    let targets = targetAlleleCounts(&counts, budget);
    let mut removed = Vec::new();
    for (group, target) in included.into_iter().zip(targets) {
        let count = group.len() as i32 - target;
        if count > 0 {
            downsampleElements(env, group, count, &mut removed)?;
        }
    }
    Ok(removed)
}

fn downsampleElements(
    env: &mut JNIEnv,
    group: &[usize],
    remove: i32,
    out: &mut Vec<usize>,
) -> HtsResult<()> {
    if remove >= group.len() as i32 {
        out.extend_from_slice(group);
    } else if remove > 0 {
        // Only partial removals consume the shared Commons Math WELL stream.
        for index in math_utils::sampleIndicesWithoutReplacement(env, group.len() as i32, remove)? {
            out.push(group[index as usize]);
        }
    }
    Ok(())
}

use crate::{
    command_line_program::toolInfo,
    java_stack_trace::{with_close, Site},
    reference_types::{exception_if, text, Failure},
    x_read_lines::{self, XReadLines},
};
use jni::objects::{JObject, JObjectArray, JString};

fn site(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.downsampling.AlleleBiasedDownsamplingUtils",
        "loadContaminationFile",
        "AlleleBiasedDownsamplingUtils.java",
        line,
    )
}

fn malformed(line: i32, msg: String) -> Failure {
    Failure(2, format!("Unknown file is malformed: {msg}")).with_java_trace(
        "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
        &[site(line)],
    )
}

fn boxed<'j>(env: &mut JNIEnv<'j>, value: f64) -> HtsResult<JObject<'j>> {
    let object = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[value.into()],
        )?
        .l()?;
    Ok(object)
}

fn parseRow(
    env: &mut JNIEnv,
    line: &str,
    tab: &JString,
    sampleIDs: Option<&JObject>,
    sampleContamination: &JObject,
    nonSamplesInContaminationFile: &JObject,
) -> HtsResult<()> {
    let row = env.new_string(line)?;
    let fields = JObjectArray::from(
        invoke!(
            env,
            &row,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[tab.into()]
        )?
        .l()?,
    );
    if env.get_array_length(&fields)? != 2 {
        return Err(malformed(149, format!("Contamination file must have exactly two, tab-delimited columns. Offending line:\n{line}")));
    }
    let sampleName = env.get_object_array_element(&fields, 0)?;
    let value = env.get_object_array_element(&fields, 1)?;
    if invoke!(env, &sampleName, "isEmpty", "()Z", &[])?.z()?
        || invoke!(env, &value, "isEmpty", "()Z", &[])?.z()?
    {
        return Err(malformed(152, format!("Contamination file can not have empty strings in either column. Offending line:\n{line}")));
    }
    let contamination = match env.call_static_method(
        "java/lang/Double",
        "parseDouble",
        "(Ljava/lang/String;)D",
        &[(&value).into()],
    ) {
        Ok(result) => result.d()?,
        Err(error) => {
            if exception_if(env, "java/lang/NumberFormatException")?.is_none() {
                return Err(error.into());
            }
            return Err(malformed(159, format!("Contamination file contains unparsable double in the second field. Offending line: {line}")));
        }
    };
    if invoke!(
        env,
        sampleContamination,
        "containsKey",
        "(Ljava/lang/Object;)Z",
        &[(&sampleName).into()]
    )?
    .z()?
    {
        let name = text(env, &sampleName, "toString")?;
        return Err(malformed(
            163,
            format!("Contamination file contains duplicate entries for input name {name}"),
        ));
    }
    // Double.NaN passes both comparisons in the pinned Java implementation.
    #[allow(clippy::manual_range_contains)]
    if contamination < 0.0 || contamination > 1.0 {
        return Err(malformed(166, format!("Contamination file contains unacceptable contamination value (must be 0<=x<=1): {line}")));
    }
    if let Some(samples) = sampleIDs {
        if !invoke!(
            env,
            samples,
            "contains",
            "(Ljava/lang/Object;)Z",
            &[(&sampleName).into()]
        )?
        .z()?
        {
            invoke!(
                env,
                nonSamplesInContaminationFile,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&sampleName).into()]
            )?;
            return Ok(());
        }
    }
    let number = boxed(env, contamination)?;
    invoke!(
        env,
        sampleContamination,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&sampleName).into(), (&number).into()]
    )?;
    Ok(())
}

fn reportSamples(
    env: &mut JNIEnv,
    logger: &str,
    sampleIDs: Option<&JObject>,
    sampleContamination: &JObject,
    nonSamplesInContaminationFile: &JObject,
) -> HtsResult<()> {
    if !invoke!(env, sampleContamination, "isEmpty", "()Z", &[])?.z()? {
        let keys = invoke!(env, sampleContamination, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let found = text(env, &keys, "toString")?;
        toolInfo(env, logger, &format!("The following samples were found in the Contamination file and will be processed at the contamination level therein: {found}"))?;
        if let Some(samples) = sampleIDs {
            let missing = env.call_static_method(
                "org/broadinstitute/hellbender/relocated/com/google/common/collect/Sets",
                "difference",
                "(Ljava/util/Set;Ljava/util/Set;)Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/Sets$SetView;",
                &[samples.into(), (&keys).into()],
            )?.l()?;
            if !invoke!(env, &missing, "isEmpty", "()Z", &[])?.z()? {
                let names = text(env, &missing, "toString")?;
                toolInfo(env, logger, &format!("The following samples were NOT found in the Contamination file and will be processed at the default contamination level: {names}"))?;
            }
        }
    }
    if !invoke!(env, nonSamplesInContaminationFile, "isEmpty", "()Z", &[])?.z()? {
        let names = text(env, nonSamplesInContaminationFile, "toString")?;
        toolInfo(env, logger, &format!("The following entries were found in the Contamination file but were not SAMPLEIDs. They will be ignored: {names}"))?;
    }
    Ok(())
}

/// Read the headerless sample-to-fraction map. None disables sample filtering.
pub fn loadContaminationFile<'j>(
    env: &mut JNIEnv<'j>,
    file: &JObject,
    defaultContaminationFraction: f64,
    sampleIDs: Option<&JObject>,
    logger: &str,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(48, |env| -> HtsResult<_> {
        let default = boxed(env, defaultContaminationFraction)?;
        let map = env.new_object(
            "org/apache/commons/collections4/map/DefaultedMap",
            "(Ljava/lang/Object;)V",
            &[(&default).into()],
        )?;
        let keys = invoke!(env, &map, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let ignored = env.new_object(
            "java/util/LinkedHashSet",
            "(Ljava/util/Collection;)V",
            &[(&keys).into()],
        )?;
        crate::utils::nonNull(file)?;
        let path = invoke!(env, file, "toPath", "()Ljava/nio/file/Path;", &[])?.l()?;
        let result = (|| -> HtsResult<()> {
            let input = x_read_lines::open(env, &path)?;
            let mut reader = XReadLines::fromPath(env, &input, false)
                .map_err(|e| site(141).propagates(env, e))?;
            with_close(env, &input, (site(195), site(141)), |env| {
                let tab = env.new_string("\t")?;
                while let Some(line) = reader.next(env).map_err(|e| site(142).propagates(env, e))? {
                    env.with_local_frame(20, |env| {
                        parseRow(env, &line, &tab, sampleIDs, &map, &ignored)
                    })?;
                }
                reportSamples(env, logger, sampleIDs, &map, &ignored)
            })
        })();
        if let Err(error) = result {
            if let Some(exception) = exception_if(env, "java/io/IOException")? {
                let path = text(env, file, "getAbsolutePath")?;
                let message = text(env, &exception, "getMessage")?;
                return Err(Failure(
                    2,
                    format!("I/O Error while reading sample-contamination file {path}: {message}"),
                )
                .with_java_trace(
                    "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
                    &[site(196)],
                ));
            }
            return Err(error);
        }
        Ok(map)
    })
}
