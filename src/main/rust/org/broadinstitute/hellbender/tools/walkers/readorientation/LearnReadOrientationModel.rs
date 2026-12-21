//! Input preparation for the read-orientation EM engine.
#![allow(non_snake_case)]
use crate::{
    alt_site_record::AltSiteRecord,
    artifact_prior::reverseComplement,
    f1r2_filter_constants::{isCanonical, NUM_KMERS},
    f1r2_filter_utils::{
        bin, createAltHistogram, createRefHistogram, getMiddleBase, labelToTriplet, tripletToLabel,
    },
    instance_method::invoke,
    nucleotide::Nucleotide,
    read_orientation::ReadOrientation,
    reference_types::{text, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
pub const DEFAULT_CONVERGENCE_THRESHOLD: f64 = 1e-4;
pub const DEFAULT_MAX_ITERATIONS: i32 = 20;
pub const ARTIFACT_PRIOR_EXTENSION: &str = ".orientation_priors";
fn invalid(message: impl AsRef<str>) -> Failure {
    Failure(
        3,
        format!("java.lang.IllegalArgumentException: {}", message.as_ref()),
    )
}
fn state(message: impl AsRef<str>) -> Failure {
    Failure(
        3,
        format!("java.lang.IllegalStateException: {}", message.as_ref()),
    )
}
fn label(env: &mut JNIEnv, h: &JObject) -> HtsResult<String> {
    env.with_local_frame(4, |env| text(env, h, "getValueLabel"))
}
pub fn readMetricsFile<'j>(env: &mut JNIEnv<'j>, file: &JObject) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(10, |env| {
        let metrics = env.new_object("htsjdk/samtools/metrics/MetricsFile", "()V", &[])?;
        let input = env
            .call_static_method(
                "htsjdk/samtools/util/IOUtil",
                "openFileForBufferedReading",
                "(Ljava/io/File;)Ljava/io/BufferedReader;",
                &[file.into()],
            )?
            .l()?;
        env.call_method(&metrics, "read", "(Ljava/io/Reader;)V", &[(&input).into()])?;
        env.call_static_method(
            "htsjdk/samtools/util/CloserUtil",
            "close",
            "(Ljava/lang/Object;)V",
            &[(&input).into()],
        )?;
        Ok(metrics)
    })
}
fn histograms<'j>(env: &mut JNIEnv<'j>, file: &JObject) -> HtsResult<Vec<JObject<'j>>> {
    let list = env
        .call_method(file, "getAllHistograms", "()Ljava/util/List;", &[])?
        .l()?;
    let list = env.auto_local(list);
    let n = env.call_method(&*list, "size", "()I", &[])?.i()?;
    env.ensure_local_capacity(n)?;
    (0..n)
        .map(|i| {
            Ok(env
                .call_method(&*list, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?)
        })
        .collect()
}
pub fn sumHistogramsFromFiles<'j>(
    env: &mut JNIEnv<'j>,
    metricsFiles: &[JObject],
    reference: bool,
) -> HtsResult<Vec<JObject<'j>>> {
    let Some((first, rest)) = metricsFiles.split_first() else {
        return Ok(Vec::new());
    };
    let result = histograms(env, first)?;
    if reference {
        if result.len() != NUM_KMERS {
            return Err(state("The list of ref histograms need to include all kmers as enforced by CollectF1R2Counts"));
        }
        let valid = crate::f1r2_filter_constants::allKmers(env)?;
        for h in &result {
            if !valid.contains(&label(env, h)?) {
                return Err(state(
                    "a histogram contains an unsupported, non-kmer header",
                ));
            }
        }
    } else if result.len()
        != NUM_KMERS * (Nucleotide::STANDARD_BASES.len() - 1) * ReadOrientation::SIZE
    {
        return Err(state(
            "The list of alt histograms missing some (kmer, alt allele, f1r2) triple",
        ));
    }
    if !rest.is_empty() {
        // Reuse the first label match, preserving file and histogram addition order.
        // HTSJDK addHistogram changes bin values only. Keep String keys in the JDK.
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let by_label = env.new_object("java/util/HashMap", "()V", &[])?;
            for first in &result {
                let name = env
                    .call_method(first, "getValueLabel", "()Ljava/lang/String;", &[])?
                    .l()?;
                let name = env.auto_local(name);
                let previous = env
                    .call_method(
                        &by_label,
                        "putIfAbsent",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[(&*name).into(), first.into()],
                    )?
                    .l()?;
                env.delete_local_ref(previous)?;
            }
            for file in rest {
                env.with_local_frame(16, |env| -> HtsResult<()> {
                    for h in histograms(env, file)? {
                        let name = env
                            .call_method(&h, "getValueLabel", "()Ljava/lang/String;", &[])?
                            .l()?;
                        let name = env.auto_local(name);
                        let original = env
                            .call_method(
                                &by_label,
                                "get",
                                "(Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&*name).into()],
                            )?
                            .l()?;
                        if original.is_null() {
                            let missing = label(env, &h)?;
                            return Err(state(format!("Missing histogram header for: {missing}")));
                        }
                        let original = env.auto_local(original);
                        env.call_method(
                            &*original,
                            "addHistogram",
                            "(Lhtsjdk/samtools/util/Histogram;)V",
                            &[(&h).into()],
                        )?;
                    }
                    Ok(())
                })?;
            }
            Ok(())
        })?;
    }
    Ok(result)
}
fn find<'a, 'j>(
    env: &mut JNIEnv,
    items: &'a [JObject<'j>],
    name: &str,
) -> HtsResult<Option<&'a JObject<'j>>> {
    for h in items {
        if label(env, h)? == name {
            return Ok(Some(h));
        }
    }
    Ok(None)
}
fn combine(env: &mut JNIEnv, left: &JObject, right: &JObject, output: &JObject) -> HtsResult<()> {
    let keys = invoke!(env, left, "keySet", "()Ljava/util/Set;", &[])?.l()?;
    let it = invoke!(env, keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        let key = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let key = env.auto_local(key);
        let count = bin(env, left, &key)? + bin(env, right, &key)?;
        invoke!(
            env,
            output,
            "increment",
            "(Ljava/lang/Comparable;D)V",
            &[(&*key).into(), count.into()]
        )?;
    }
    Ok(())
}
pub fn combineRefHistogramWithRC<'j>(
    env: &mut JNIEnv<'j>,
    ctx: &str,
    h: &JObject,
    other: &JObject,
    maxDepth: i32,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(24, |env| {
        let a = label(env, h)?;
        let b = label(env, other)?;
        if a != reverseComplement(env, &b)? {
            return Err(invalid(format!("ref context = {a}, rev comp = {b}")));
        }
        if a != ctx {
            return Err(invalid("this better match"));
        }
        let out = createRefHistogram(env, ctx, maxDepth)?;
        combine(env, h, other, &out)?;
        Ok(out)
    })
}
pub fn combineAltDepthOneHistogramWithRC<'j>(
    env: &mut JNIEnv<'j>,
    hist: &[JObject],
    rev: &[JObject],
    maxDepth: i32,
) -> HtsResult<Vec<JObject<'j>>> {
    let ctx = if let Some(h) = hist.first() {
        let name = label(env, h)?;
        labelToTriplet(env, &name)?.0
    } else if let Some(h) = rev.first() {
        let name = label(env, h)?;
        let key = labelToTriplet(env, &name)?.0;
        reverseComplement(env, &key)?
    } else {
        return Ok(Vec::new());
    };
    if !isCanonical(env, &ctx)? {
        return Err(invalid(format!(
            "refContext must be the canonical representation but got {ctx}"
        )));
    }
    let mut output = Vec::new();
    for alt in Nucleotide::STANDARD_BASES {
        if alt == getMiddleBase(env, &ctx)? {
            continue;
        }
        let rc = reverseComplement(env, &ctx)?;
        let complement = alt.complement();
        for orientation in ReadOrientation::values() {
            let other = orientation.getOtherOrientation();
            output.push(env.with_local_frame_returning_local(32, |env| {
                let wanted = tripletToLabel(env, &ctx, alt, orientation)?;
                let left = match find(env, hist, &wanted)? {
                    Some(h) => env.new_local_ref(h)?,
                    None => createAltHistogram(env, &ctx, alt, orientation, maxDepth)?,
                };
                let wanted = tripletToLabel(env, &rc, complement, other)?;
                let right = match find(env, rev, &wanted)? {
                    Some(h) => env.new_local_ref(h)?,
                    None => createAltHistogram(env, &rc, complement, other, maxDepth)?,
                };
                let result = createAltHistogram(env, &ctx, alt, orientation, maxDepth)?;
                combine(env, &left, &right, &result)?;
                Ok::<_, Failure>(result)
            })?);
        }
    }
    Ok(output)
}
pub fn mergeDesignMatrices(
    env: &mut JNIEnv,
    alt: &mut Vec<AltSiteRecord>,
    rc: &[AltSiteRecord],
) -> HtsResult<()> {
    if let Some(first) = alt.first() {
        let context = first.getReferenceContext();
        if !isCanonical(env, context)? {
            return Err(invalid(
                "altDesignMatrix must have the canonical representation",
            ));
        }
        if let Some(other) = rc.first() {
            if context != reverseComplement(env, other.getReferenceContext())? {
                return Err(invalid("ref context and its rev comp don't match"));
            }
        }
    }
    let additional = rc
        .iter()
        .map(|r| env.with_local_frame(8, |env| r.getReverseComplementOfRecord(env)))
        .collect::<HtsResult<Vec<_>>>()?;
    alt.extend(additional);
    Ok(())
}
#[path = "F1R2CountsCollector.rs"]
pub mod f1r2_counts_collector;

use crate::{
    artifact_prior_collection::ArtifactPriorCollection,
    cluster_math::ClusterMath,
    io_utils,
    java_stack_trace::{self, Site},
    learn_read_orientation_model_engine::LearnReadOrientationModelEngine,
};
use std::collections::HashMap;
const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.readorientation.LearnReadOrientationModel";
use crate::{
    java_stack_trace::CallerScope, user_exception::COULD_NOT_CREATE_OUTPUT_FILE as OUTPUT_ERROR,
};

fn callers(sites: &[Site]) -> Vec<Site> {
    let mut frames = sites.to_vec();
    frames.extend(CallerScope::frames());
    frames
}
fn site(line: i32) -> Site {
    Site::new(OWNER, "doWork", "LearnReadOrientationModel.java", line)
}

// Preserve the running JDK's key iteration. groupingBy inserts via computeIfAbsent,
// whereas the prior collections and gatherAltSiteRecords use ordinary put.
pub(crate) fn hash_order(
    env: &mut JNIEnv,
    keys: &[String],
    capacity: Option<i32>,
    grouping: bool,
) -> HtsResult<Vec<String>> {
    let ordered = hash_order_nullable(
        env,
        keys.iter().map(|s| Some(s.as_str())),
        capacity,
        grouping,
    )?;
    ordered
        .into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
}

// An alt table without SAMPLE metadata supplies a null HashMap key. Finish
// reading every input before attempting the reference histogram lookup.
fn hash_order_nullable<'a>(
    env: &mut JNIEnv,
    keys: impl ExactSizeIterator<Item = Option<&'a str>>,
    capacity: Option<i32>,
    grouping: bool,
) -> HtsResult<Vec<Option<String>>> {
    let n = keys.len();
    env.with_local_frame(16, |env| {
        let map = match capacity {
            Some(n) => env.new_object("java/util/HashMap", "(I)V", &[n.into()])?,
            None => env.new_object("java/util/HashMap", "()V", &[])?,
        };
        let identity = if grouping {
            env.call_static_method(
                "java/util/function/Function",
                "identity",
                "()Ljava/util/function/Function;",
                &[],
            )?
            .l()?
        } else {
            JObject::null()
        };
        for key in keys {
            let string = match key {
                Some(value) => JObject::from(env.new_string(value)?),
                None => JObject::null(),
            };
            let key = env.auto_local(string);
            let previous = if grouping {
                env.call_method(
                    &map,
                    "computeIfAbsent",
                    "(Ljava/lang/Object;Ljava/util/function/Function;)Ljava/lang/Object;",
                    &[(&*key).into(), (&identity).into()],
                )?
            } else {
                env.call_method(
                    &map,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&*key).into(), (&*key).into()],
                )?
            };
            env.delete_local_ref(previous.l()?)?;
        }
        let set = env
            .call_method(&map, "keySet", "()Ljava/util/Set;", &[])?
            .l()?;
        let iter = env
            .call_method(&set, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;
        let mut order = Vec::with_capacity(n);
        while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
            let key = env
                .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            if key.is_null() {
                order.push(None);
            } else {
                let key = env.auto_local(jni::objects::JString::from(key));
                order.push(Some(env.get_string(&key)?.into()));
            }
        }
        Ok(order)
    })
}
type BySample<T> = HashMap<String, Vec<T>>;
fn groupedMetrics<'j>(
    env: &mut JNIEnv<'j>,
    files: &[JObject],
) -> HtsResult<(Vec<String>, BySample<JObject<'j>>)> {
    let mut groups = HashMap::new();
    let mut keys = Vec::new();
    for file in files {
        let metrics = readMetricsFile(env, file)?;
        let sample = env.with_local_frame(6, |env| {
            let headers = env
                .call_method(&metrics, "getHeaders", "()Ljava/util/List;", &[])?
                .l()?;
            let first = env
                .call_method(headers, "get", "(I)Ljava/lang/Object;", &[0.into()])?
                .l()?;
            text(env, &first, "toString")
        })?;
        keys.push(sample.clone());
        groups.entry(sample).or_insert_with(Vec::new).push(metrics);
    }
    Ok((hash_order(env, &keys, None, true)?, groups))
}

type AltTables = (
    Vec<Option<String>>,
    HashMap<Option<String>, Vec<AltSiteRecord>>,
);
fn gatherAltSiteRecords(env: &mut JNIEnv, tables: &[JObject]) -> HtsResult<AltTables> {
    let mut result = HashMap::new();
    let mut keys = Vec::new();
    for table in tables {
        let (sample, records) = env.with_local_frame(16, |env| {
            let path = crate::record_table::file_to_path(env, table)?;
            AltSiteRecord::readAltSiteRecords(env, &path)
        })?;
        if !result.contains_key(&sample) {
            keys.push(sample.clone())
        }
        result
            .entry(sample)
            .or_insert_with(Vec::new)
            .extend(records);
    }
    Ok((
        hash_order_nullable(env, keys.iter().map(Option::as_deref), None, false)?,
        result,
    ))
}
fn refFor<'j>(
    env: &mut JNIEnv<'j>,
    histograms: &[JObject],
    ctx: &str,
    depth: i32,
) -> HtsResult<JObject<'j>> {
    if let Some(h) = find(env, histograms, ctx)? {
        Ok(env.new_local_ref(h)?)
    } else {
        createRefHistogram(env, ctx, depth)
    }
}

pub fn doWork(
    env: &mut JNIEnv,
    inputTarGzs: &[JObject],
    outputTarGz: &JObject,
    convergenceThreshold: f64,
    maxEMIterations: i32,
    maxDepth: i32,
    mut info: impl FnMut(&mut JNIEnv, &str, &str) -> HtsResult<()>,
) -> HtsResult<()> {
    env.with_local_frame(128, |env| {
        train(
            env,
            inputTarGzs,
            outputTarGz,
            convergenceThreshold,
            maxEMIterations,
            maxDepth,
            &mut info,
        )
    })
}

fn invalidGroups(line: i32, message: &str) -> Failure {
    let validate = Site::new(
        "org.broadinstitute.hellbender.utils.Utils",
        "validate",
        "Utils.java",
        814,
    );
    site(line).native(validate.native(state(message)))
}

fn skipMessage(env: &mut JNIEnv, ctx: &str) -> HtsResult<String> {
    let context = env.new_string(ctx)?;
    crate::logging_utils::format(env, "Skipping the reference context %s as we didn't find either the ref or alt table for the context", &[&context])
}

fn train(
    env: &mut JNIEnv,
    inputTarGzs: &[JObject],
    outputTarGz: &JObject,
    convergenceThreshold: f64,
    maxEMIterations: i32,
    maxDepth: i32,
    info: &mut impl FnMut(&mut JNIEnv, &str, &str) -> HtsResult<()>,
) -> HtsResult<()> {
    if !f1r2_counts_collector::pathEndsWith(env, outputTarGz, ".tar.gz")? {
        let absolute = text(env, outputTarGz, "getAbsolutePath")?;
        let message =
            format!("Couldn't write file {absolute} because Output file must end in .tar.gz");
        return Err(Failure(2, message).with_java_trace(OUTPUT_ERROR, &callers(&[site(79)])));
    }
    let mut hook = io_utils::DeleteRecursivelyOnExitPathHook::default();
    let mut dirs = Vec::with_capacity(inputTarGzs.len());
    for i in 0..inputTarGzs.len() {
        let index: String = env.with_local_frame(4, |env| -> HtsResult<String> {
            let s = jni::objects::JString::from(
                env.call_static_method(
                    "java/lang/Integer",
                    "toString",
                    "(I)Ljava/lang/String;",
                    &[(i as i32).into()],
                )?
                .l()?,
            );
            let value: String = env.get_string(&s)?.into();
            Ok(value)
        })?;
        dirs.push(io_utils::createTempDir(env, &index, &mut hook)?);
    }
    let extraction = callers(&[
        Site::new(
            OWNER,
            "lambda$doWork$1",
            "LearnReadOrientationModel.java",
            86,
        ),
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
        site(86),
    ]);
    for (file, dir) in inputTarGzs.iter().zip(&dirs) {
        env.with_local_frame(32, |env| {
            let archive = crate::record_table::file_to_path(env, file)?;
            let dest = crate::record_table::file_to_path(env, dir)?;
            const IO: &str = "org.broadinstitute.hellbender.utils.io.IOUtils";
            io_utils::extractTarGzWithInfo(
                env,
                &archive,
                &dest,
                &mut |env, s| info(env, IO, s),
                &extraction,
            )
        })?;
    }
    use f1r2_counts_collector::*;
    let mut refFiles = Vec::new();
    let mut altFiles = Vec::new();
    let mut tables = Vec::new();
    for dir in &dirs {
        refFiles.extend(getRefHistogramsFromExtractedTar(env, dir)?);
    }
    for dir in &dirs {
        altFiles.extend(getAltHistogramsFromExtractedTar(env, dir)?);
    }
    for dir in &dirs {
        tables.extend(getAltTablesFromExtractedTar(env, dir)?);
    }
    let (refSamples, mut refs) = groupedMetrics(env, &refFiles)?;
    for file in refFiles {
        env.delete_local_ref(file)?;
    }
    let (altSamples, mut alts) = groupedMetrics(env, &altFiles)?;
    for file in altFiles {
        env.delete_local_ref(file)?;
    }
    if !alts.is_empty() {
        if refs.len() != alts.len() || refSamples.iter().any(|s| !alts.contains_key(s)) {
            return Err(invalidGroups(
                103,
                "ref and alt histograms must have same samples",
            ));
        }
        if refSamples.iter().any(|s| refs[s].len() != alts[s].len()) {
            return Err(invalidGroups(
                104,
                "Each sample must have the same number of alt and ref histograms",
            ));
        }
    }
    let mut refHistograms = HashMap::new();
    let mut altHistograms = HashMap::new();
    for sample in refSamples {
        let h = sumHistogramsFromFiles(env, &refs[&sample], true)?;
        // Histogram handles have their own local references. Release the
        // MetricsFile handles so merged shards no longer pin their bins.
        for file in refs.remove(&sample).unwrap_or_default() {
            env.delete_local_ref(file)?;
        }
        refHistograms.insert(sample, h);
    }
    for sample in altSamples {
        let h = sumHistogramsFromFiles(env, &alts[&sample], false)?;
        // Histogram handles have their own local references. Release the
        // MetricsFile handles so merged shards no longer pin their bins.
        for file in alts.remove(&sample).unwrap_or_default() {
            env.delete_local_ref(file)?;
        }
        altHistograms.insert(sample, h);
    }
    let (keys, mut bySample) = gatherAltSiteRecords(env, &tables)?;
    let mut samples = Vec::with_capacity(keys.len());
    let mut priors = HashMap::new();
    for key in keys {
        let mut byContext = HashMap::new();
        for record in bySample.remove(&key).unwrap_or_default() {
            byContext
                .entry(record.getReferenceContext().to_owned())
                .or_insert_with(Vec::new)
                .push(record);
        }
        let mut collection = ArtifactPriorCollection::new(env, key.clone())?;
        const NO_REF: &str = concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"java.util.List.stream()\" ",
            "because the return value of \"java.util.Map.get(Object)\" is null"
        );
        let missing_ref = || site(131).native(Failure(3, NO_REF.into()));
        let sample = key.as_ref().ok_or_else(missing_ref)?;
        let reference = refHistograms.get(sample).ok_or_else(missing_ref)?;
        let mut altByContext = HashMap::new();
        if let Some(hs) = altHistograms.remove(sample) {
            for h in hs {
                let prefix = env.with_local_frame(6, |env| -> HtsResult<Option<String>> {
                    let name = env
                        .call_method(&h, "getValueLabel", "()Ljava/lang/String;", &[])?
                        .l()?;
                    let len = crate::f1r2_filter_constants::REFERENCE_CONTEXT_SIZE as i32;
                    if env.call_method(&name, "length", "()I", &[])?.i()? < len {
                        return Ok(None);
                    }
                    let key = jni::objects::JString::from(
                        env.call_method(
                            &name,
                            "substring",
                            "(II)Ljava/lang/String;",
                            &[0.into(), len.into()],
                        )?
                        .l()?,
                    );
                    let s: String = env.get_string(&key)?.into();
                    Ok(Some(s))
                })?;
                if let Some(prefix) = prefix {
                    altByContext.entry(prefix).or_insert_with(Vec::new).push(h);
                }
            }
        }
        for ctx in crate::f1r2_filter_constants::canonicalKmers(env)? {
            env.with_local_frame(96, |env| {
                let rc = reverseComplement(env, ctx)?;
                let a = refFor(env, reference, ctx, maxDepth)?;
                let b = refFor(env, reference, &rc, maxDepth)?;
                let combined = combineRefHistogramWithRC(env, ctx, &a, &b, maxDepth)?;
                let f = altByContext.get(ctx).map_or(&[][..], Vec::as_slice);
                let r = altByContext.get(&rc).map_or(&[][..], Vec::as_slice);
                let alt = combineAltDepthOneHistogramWithRC(env, f, r, maxDepth)?;
                let mut records = byContext.remove(ctx).unwrap_or_default();
                let reverse = byContext.remove(&rc).unwrap_or_default();
                mergeDesignMatrices(env, &mut records, &reverse)?;
                if env
                    .call_method(&combined, "getSumOfValues", "()D", &[])?
                    .d()?
                    == 0.
                    || records.is_empty()
                {
                    let msg = skipMessage(env, ctx)?;
                    return info(env, OWNER, &msg);
                }
                let engine = LearnReadOrientationModelEngine::new(
                    env,
                    &combined,
                    &alt,
                    &records,
                    convergenceThreshold,
                    maxEMIterations,
                    maxDepth,
                );
                let mut engine =
                    engine.map_err(|e| java_stack_trace::diagnostic(env, e, &[site(163)]))?;
                let mut message = String::new();
                let prior = {
                    let mut math = ClusterMath::new(env)?;
                    engine.learnPriorForArtifactStates(&mut math, |s| message.push_str(s))?
                };
                info(env, OWNER, &message)?;
                collection.set(env, prior)
            })?;
        }
        samples.push(sample.clone());
        priors.insert(sample.clone(), collection);
    }
    let dir = io_utils::createTempDir(env, "priors", &mut hook)?;
    for sample in hash_order(env, &samples, None, false)? {
        env.with_local_frame(32, |env| {
            let encoded = io_utils::urlEncode(env, &sample)?;
            let stem = env.new_string(encoded)?;
            let suffix = env.new_string(ARTIFACT_PRIOR_EXTENSION)?;
            let name = env
                .call_method(
                    &stem,
                    "concat",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&suffix).into()],
                )?
                .l()?;
            let destination = env.new_object(
                "java/io/File",
                "(Ljava/io/File;Ljava/lang/String;)V",
                &[(&dir).into(), (&name).into()],
            )?;
            priors[&sample].writeArtifactPriors(env, &destination)
        })?;
    }
    let files = env
        .call_method(&dir, "listFiles", "()[Ljava/io/File;", &[])?
        .l()?;
    use crate::java_stack_trace::AtJavaSite;
    let absolute = text(env, outputTarGz, "getAbsolutePath")?;
    let result = io_utils::writeTarGz(env, &absolute, &files.into()).at_pending(env, site(185));
    if result.is_err() {
        if let Some(cause) = crate::reference_types::exception_if(env, "java/io/IOException")? {
            let message = "Could not create output .tar.gz file.";
            let detail = env.new_string(message)?;
            let wrapper =
                java_stack_trace::wrap_native_cause(env, &cause, &detail, OUTPUT_ERROR, site(187))?;
            let trace = java_stack_trace::diagnostic(env, wrapper, &CallerScope::frames());
            return Err(crate::reference_types::DetailedFailure(
                2,
                message.into(),
                Some(trace.1),
            ));
        }
    }
    result
}
