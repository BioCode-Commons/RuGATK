//! Segments of allelic copy-number state from the original pinned changepoint library interface.
#![allow(non_snake_case)]
use crate::{
    contamination_math as api,
    instance_method::invoke,
    pileup_summary::PileupSummary,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{JIntArray, JObject, JObjectArray, JString},
    JNIEnv,
};
use std::collections::HashMap;

// groupingBy uses HashMap.computeIfAbsent. Rebuilding the map with put
// changes the ordering of colliding keys even in the same JDK.
fn keyOrder<'j>(env: &mut JNIEnv<'j>, sites: &[PileupSummary]) -> HtsResult<JObjectArray<'j>> {
    let keys = api::strings(env, sites.iter().map(PileupSummary::getContig))?;
    let stream = env
        .call_static_method(
            "java/util/Arrays",
            "stream",
            "([Ljava/lang/Object;)Ljava/util/stream/Stream;",
            &[(&keys).into()],
        )?
        .l()?;
    let identity = env
        .call_static_method(
            "java/util/function/Function",
            "identity",
            "()Ljava/util/function/Function;",
            &[],
        )?
        .l()?;
    let grouping = env
        .call_static_method(
            "java/util/stream/Collectors",
            "groupingBy",
            "(Ljava/util/function/Function;)Ljava/util/stream/Collector;",
            &[(&identity).into()],
        )?
        .l()?;
    let groups = invoke!(
        env,
        &stream,
        "collect",
        "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
        &[(&grouping).into()]
    )?
    .l()?;
    let names = invoke!(env, &groups, "keySet", "()Ljava/util/Set;", &[])?.l()?;
    Ok(
        invoke!(env, &names, "toArray", "()[Ljava/lang/Object;", &[])?
            .l()?
            .into(),
    )
}

fn interval<'j>(
    env: &mut JNIEnv<'j>,
    contig: &JString,
    start: i32,
    end: i32,
) -> HtsResult<JObject<'j>> {
    Ok(env.new_object(
        "htsjdk/samtools/util/Interval",
        "(Ljava/lang/String;II)V",
        &[contig.into(), start.into(), end.into()],
    )?)
}

fn detector<'j, 's>(
    env: &mut JNIEnv<'j>,
    sites: impl Iterator<Item = &'s PileupSummary>,
) -> HtsResult<JObject<'j>> {
    let od = env.new_object(
        "htsjdk/samtools/util/OverlapDetector",
        "(II)V",
        &[0.into(), 0.into()],
    )?;
    for (index, site) in sites.enumerate() {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let name = env.new_string(site.getContig())?;
            let locus = interval(env, &name, site.getStart(), site.getEnd())?;
            // Each pileup row has identity equality in Java. A distinct int[]
            // carries its index without Interval.equals merging duplicate loci
            // or Integer.hashCode replacing the identity hash with the index.
            let row = env.new_int_array(1)?;
            env.set_int_array_region(&row, 0, &[index as i32])?;
            invoke!(
                env,
                &od,
                "addLhs",
                "(Ljava/lang/Object;Lhtsjdk/samtools/util/Locatable;)V",
                &[(&row).into(), (&locus).into()]
            )?;
            Ok(())
        })?;
    }
    Ok(od)
}

fn overlapsAny(env: &mut JNIEnv, od: &JObject, site: &PileupSummary) -> HtsResult<bool> {
    env.with_local_frame(8, |env| {
        let name = env.new_string(site.getContig())?;
        let locus = interval(env, &name, site.getStart(), site.getEnd())?;
        Ok(invoke!(
            env,
            od,
            "overlapsAny",
            "(Lhtsjdk/samtools/util/Locatable;)Z",
            &[(&locus).into()]
        )?
        .z()?)
    })
}

fn overlaps(
    env: &mut JNIEnv,
    od: &JObject,
    contig: &JString,
    start: i32,
    end: i32,
) -> HtsResult<Vec<usize>> {
    env.with_local_frame(12, |env| {
        let range = interval(env, contig, start, end)?;
        let result = invoke!(
            env,
            od,
            "getOverlaps",
            "(Lhtsjdk/samtools/util/Locatable;)Ljava/util/Set;",
            &[(&range).into()]
        )?
        .l()?;
        let rows = invoke!(env, &result, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut found = Vec::new();
        while invoke!(env, &rows, "hasNext", "()Z", &[])?.z()? {
            let raw = invoke!(env, &rows, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let row = env.auto_local(JIntArray::from(raw));
            let mut index = [0];
            env.get_int_array_region(&row, 0, &mut index)?;
            found.push(index[0] as usize);
        }
        Ok(found)
    })
}

pub(crate) fn subsetSites(
    env: &mut JNIEnv,
    sites: &[PileupSummary],
    subsetLoci: &[&PileupSummary],
) -> HtsResult<Vec<usize>> {
    env.with_local_frame(16, |env| {
        let od = detector(env, subsetLoci.iter().copied())?;
        let mut found = Vec::new();
        for (i, site) in sites.iter().enumerate() {
            if overlapsAny(env, &od, site)? {
                found.push(i);
            }
        }
        Ok(found)
    })
}

pub(crate) fn findSegments(
    env: &mut JNIEnv,
    sites: &[PileupSummary],
) -> HtsResult<Vec<Vec<usize>>> {
    env.with_local_frame(32, |env| {
        let mut by_contig: HashMap<&str, Vec<usize>> = HashMap::new();
        for (i, site) in sites.iter().enumerate() {
            by_contig.entry(site.getContig()).or_default().push(i);
        }
        let order = keyOrder(env, sites)?;
        let od = detector(env, sites.iter())?;
        let mut segments = Vec::new();
        for i in 0..env.get_array_length(&order)? {
            env.with_local_frame(24, |env| -> HtsResult<()> {
                let name = JString::from(env.get_object_array_element(&order, i)?);
                let contig: String = env.get_string(&name)?.into();
                for (start, end) in findContigSegments(env, sites, &by_contig[contig.as_str()])? {
                    let mut values = overlaps(env, &od, &name, start, end)?;
                    values.sort_by_key(|i| sites[*i].getStart());
                    segments.push(values);
                }
                Ok(())
            })?;
        }
        Ok(segments)
    })
}

fn findContigSegments(
    env: &mut JNIEnv,
    sites: &[PileupSummary],
    contig: &[usize],
) -> HtsResult<Vec<(i32, i32)>> {
    let hets = contig
        .iter()
        .copied()
        .filter(|&i| (0.1..=0.9).contains(&sites[i].getAltFraction()))
        .collect::<Vec<_>>();
    if hets.is_empty() {
        return Ok(Vec::new());
    }
    let values = hets
        .iter()
        .map(|&i| {
            let a = sites[i].getAltFraction();
            a.min(1.0 - a)
        })
        .collect::<Vec<_>>();
    let changes = crate::kernel_segmenter::findChangepoints(
        env,
        &values,
        10,
        kernel,
        100,
        &[50],
        1.,
        1.,
        true,
    )?;
    let mut prev = 0;
    let mut spans = Vec::new();
    for last in changes.into_iter().chain(std::iter::once(hets.len() - 1)) {
        let first = &sites[hets[prev]];
        let end = &sites[hets[last]];
        let span = SimpleInterval::new(Some(first.getContig()), first.getStart(), end.getEnd())
            .map_err(|e| Failure(3, e.to_string()))?;
        spans.push((span.getStart(), span.getEnd()));
        prev = last + 1;
    }
    Ok(spans)
}

fn kernel(env: &mut JNIEnv, left: &[f64], right: &[f64]) -> HtsResult<Vec<f64>> {
    let exponents = left
        .iter()
        .flat_map(|a| {
            right.iter().map(move |b| {
                let diff = a - b;
                -(diff * diff) / (2. * 0.025)
            })
        })
        .collect::<Vec<_>>();
    api::transform(env, "exponentials", &exponents)
}
